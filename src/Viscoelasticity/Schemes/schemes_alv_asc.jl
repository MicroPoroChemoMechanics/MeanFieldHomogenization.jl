# =============================================================================
#  schemes_alv_asc.jl: the asymmetric self-consistent scheme in aging linear viscoelasticity.
#
#  It works on the discrete `(6n × 6n)` block matrices of
#  `trapezoidal_matrix`; the Volterra product is the matrix product, the
#  Volterra inverse [`volterra_inverse`](@ref). The iteration is anchored on
#  the matrix property `C_M` rather than on the running estimate: its fixed
#  point is that of `self_consistent_alv` only when every phase shares one
#  Hill tensor (see the derivation atop `Schemes/self_consistent.jl`).
# =============================================================================

# ── Asymmetric self-consistent (ASC) ───────────────────────────────────────

"""
    asymmetric_self_consistent_alv(rve::RVE, prop::Symbol; times, matrix = nothing,
                                    abstol = 1e-10, reltol = 1e-8,
                                    maxiters = 200, damping = 0.0,
                                    verbose = false, select_best = false) -> Matrix

Asymmetric self-consistent estimate in aging viscoelasticity, at order 4 (a stiffness,
``\\widetilde{\\mathbb{C}}``) or 2 (a conductivity, ``\\widetilde{\\boldsymbol{K}}``, the
products ``\\stackrel{\\circ}{:}`` becoming ``\\stackrel{\\circ}{\\cdot}``): the fixed point of

```math
\\widetilde{\\mathbb{C}} = \\widetilde{\\mathbb{C}}_{\\mathrm{M}}
  + \\sum_{i \\neq \\mathrm{M}} f_i\\,(\\widetilde{\\mathbb{C}}_i - \\widetilde{\\mathbb{C}}_{\\mathrm{M}})
    \\stackrel{\\circ}{:}\\widetilde{\\mathbb{A}}_i^{\\mathrm{dil}}(\\widetilde{\\mathbb{C}}),
```

every dilute concentration computed in the estimate itself and every contribution
measured against the matrix ``\\mathrm{M}`` (the phase `matrix`, or the one with
`fraction = :rest`). With crack families it is the compliance form of the elastic
scheme, the cracks adding their compliance against the estimate,

```math
\\widetilde{\\mathbb{S}} = \\widetilde{\\mathbb{S}}_{\\mathrm{M}}
  + \\bigl(\\langle\\widetilde{\\mathbb{A}}\\rangle
    - \\widetilde{\\mathbb{S}}_{\\mathrm{M}}\\stackrel{\\circ}{:}\\langle\\widetilde{\\mathbb{C}}\\stackrel{\\circ}{:}\\widetilde{\\mathbb{A}}\\rangle\\bigr)
    \\stackrel{\\circ}{:}\\widetilde{\\mathbb{S}}
  + \\sum_c \\Delta\\widetilde{\\mathbb{H}}_c(\\widetilde{\\mathbb{C}}),
\\qquad \\widetilde{\\mathbb{S}} = \\widetilde{\\mathbb{C}}^{-1^{\\circ}},
```

``\\langle\\cdot\\rangle`` the sums over the inclusion phases weighted by their fractions;
without cracks the two forms have the same fixed point. Solved by Picard iteration
from the matrix kernel, in the classes of the operators (on full matrices with layered
spheres). The estimate is kept in the class its phases allow, as in
[`self_consistent_alv`](@ref): isotropic, transversely isotropic about an axis every
phase and the matrix are invariant about, or dense, the Hill kernels against it being
the closed form or a quadrature over the directions; crack families (which need
`symmetrize = :iso`) and layered inclusions are computed against an isotropic estimate
only. `homogenize_alv(rve, AsymmetricSelfConsistent(algorithm = NewtonDefault()), prop; times)`
solves the same equation by a Newton march through the instants, on an isotropic
estimate.
"""
asymmetric_self_consistent_alv(rve::RVE, prop::Symbol; kw...) = Matrix(_asymmetric_self_consistent_alv(rve, prop; kw...))

# The same, returning a `VolterraOperator` when it iterates in the classes of the
# operators (what `homogenize_alv` keeps), a full matrix otherwise; at the order of the
# matrix kernel.
function _asymmetric_self_consistent_alv(
        rve::RVE, prop::Symbol; times::AbstractVector{<:Real}, matrix::Union{Nothing, Symbol} = nothing, kw...
    )
    m = host_phase_name(rve, matrix, _ASC_WHO)
    law = phase_property(rve, m, prop)
    law isa ALVProperty ||
        throw(ArgumentError("$(_ASC_WHO): matrix property is neither a viscoelastic law, a relaxation operator nor an elastic tensor"))
    return _asc_alv(_alv_order(law, times), rve, prop; times, matrix = m, kw...)
end

const _ASC_WHO = "asymmetric_self_consistent_alv"

function _asc_alv(
        ::Val{4}, rve::RVE, prop::Symbol;
        times::AbstractVector{<:Real}, matrix::Symbol,
        abstol::Real = 1.0e-10, reltol::Real = 1.0e-8, maxiters::Int = 200,
        damping::Real = 0.0, verbose::Bool = false, select_best::Bool = false
    )
    d = _sc_alv_phases(rve, prop, times, matrix, _ASC_WHO, Val(:asc))
    opts = (; abstol, reltol, maxiters, damping, verbose, select_best)
    if isempty(d.layered_data)
        Tp = _alv_promoted_eltype(d.C_phases, d.fractions, Matrix{Float64}[], d.crack_data)
        Tp = mapreduce(g -> eltype(tens_UA(g)), promote_type, d.geometries; init = Tp)
        return _fixed_point_in_classes(C_n -> _asc_alv_step_in_classes(C_n, d), d.C_0, d.class, Tp, "ASC-ALV"; opts...)
    end
    dense = _sc_alv_dense_data(d)
    return _fixed_point_dense(C_n -> _asc_alv_dense_step(C_n, dense, times), _sc_alv_dense_eltype(dense, times).(dense.C_0), "ASC-ALV"; opts...)
end

function _asc_alv(
        ::Val{2}, rve::RVE, prop::Symbol;
        times::AbstractVector{<:Real}, matrix::Symbol,
        abstol::Real = 1.0e-10, reltol::Real = 1.0e-8, maxiters::Int = 200,
        damping::Real = 0.0, verbose::Bool = false, select_best::Bool = false
    )
    K_M, data, cracks, class = _sc2_phases(rve, prop, times, matrix, _ASC_WHO)
    opts = (; abstol, reltol, maxiters, damping, verbose, select_best)
    if !any(d -> d.geom isa _LayeredALV, data)
        phases = _sc2_class_phases(data, times)
        K_M_op = first(phases).K_r
        return _fixed_point_in_classes(
            K -> _asc2_step_in_classes(K, class, K_M_op, phases, cracks), K_M_op, class, _sc2_eltype(K_M, data, cracks, times),
            "ASC-ALV order 2"; opts...
        )
    end
    return _fixed_point_dense(K -> _asc2_dense_step(K, K_M, data, cracks, times), _sc2_eltype(K_M, data, cracks, times).(K_M), "ASC-ALV order 2"; opts...)
end

# The ASC update from the sums ⟨A⟩ and ⟨X ∘ A⟩ of the inclusion phases against the
# running estimate X_n and the compliance ΔH of the crack families against it: the
# stiffness form X_M + ⟨X ∘ A⟩ − X_M ∘ ⟨A⟩ without cracks, the compliance form of the
# elastic scheme with them (the same fixed point without cracks). `vinv` is the Volterra
# inverse of the representation: `inv` for an operator, the block inverse of the order
# for a full matrix.
_asc_update(X_M, X_n, A_sum, B_sum, ::Nothing, vinv) = X_M + B_sum - X_M * A_sum
function _asc_update(X_M, X_n, A_sum, B_sum, ΔH, vinv)
    S_M = vinv(X_M)
    return vinv(S_M + (A_sum - S_M * B_sum) * vinv(X_n) + ΔH)
end

# The sums over the inclusion phases (`terms`, pairs (f A, f X ∘ A)), zero without any.
_asc_sums(terms, X) = isempty(terms) ? (zero(X), zero(X)) : (reduce(+, first.(terms)), reduce(+, last.(terms)))

# One ASC step in the classes of the operators, order 4: the concentrations of the
# inclusion phases (the matrix, first in `d`, excluded) against the estimate.
function _asc_alv_step_in_classes(C_n, d)
    ref = _hill_reference(C_n)
    terms = map(Iterators.drop(zip(d.C_phases, d.geometries, d.fractions, d.symmetrizes), 1)) do (C, g, f, sym)
        A = _dilute_in_classes(C, g, C_n, ref)
        f * _maybe_symmetrize_alv(A, sym), f * _maybe_symmetrize_alv(C * A, sym)
    end
    ΔH = isempty(d.crack_data) ? nothing : _crack_compliance_in_classes(C_n, d.crack_data)
    return _as_estimate(_asc_update(d.C_0, C_n, _asc_sums(terms, C_n)..., ΔH, inv), d.class)
end

# The same on full matrices, the layered spheres through their recurrences.
function _asc_alv_dense_step(C_n, dense, times)
    J_long, J_shear = _alv_iso_inverses(C_n)
    terms = map(Iterators.drop(zip(dense.C_phases, dense.U_M_phases, dense.V_M_phases, dense.fractions, dense.symmetrizes), 1)) do (C, U, V, f, sym)
        A = _sc_alv_dilute_conc(C, U, V, J_long, J_shear, C_n)
        f * _maybe_symmetrize_alv(A, sym), f * _maybe_symmetrize_alv(_alv_prod(C, A), sym)
    end
    A_sum, B_sum = _asc_sums(terms, C_n)
    A_lay, B_lay = _sc_alv_layered_terms(dense.layered_data, C_n, times)
    A_lay === nothing || (A_sum = A_sum + A_lay; B_sum = B_sum + B_lay)
    ΔH = isempty(dense.crack_data) ? nothing : _build_sc_crack_extra_J(C_n, dense.crack_data)
    return _asc_update(dense.C_0, C_n, A_sum, B_sum, ΔH, X -> volterra_inverse(X; block_size = 6))
end

# Order 2, in the classes of the operators: `phases` the matrix first, then the
# inclusions; the insulating crack families add their resistivity.
function _asc2_step_in_classes(K, class, K_M, phases, cracks)
    terms = map(Iterators.drop(phases, 1)) do d
        A = _dilute2_in_classes(d.K_r, d.geom, K)
        d.f * _maybe_symmetrize_alv2(A, d.sym), d.f * _maybe_symmetrize_alv2(d.K_r * A, d.sym)
    end
    ΔR = isempty(cracks) ? nothing : _sc2_crack_resistivity(K, cracks)
    return _as_estimate(_asc_update(K_M, K, _asc_sums(terms, K)..., ΔR, inv), class)
end

# The same on full matrices, the layered spheres through their recurrences.
function _asc2_dense_step(K, K_M, data, cracks, times)
    terms = map(Iterators.drop(data, 1)) do d
        A, B = _sc2_phase_AB(d.geom, d.K_r, K, d.sym, times)
        d.f * A, d.f * B
    end
    ΔR = isempty(cracks) ? nothing : Matrix(_sc2_crack_resistivity(K, cracks))
    return _asc_update(K_M, K, _asc_sums(terms, K)..., ΔR, X -> volterra_inverse(X; block_size = 3))
end

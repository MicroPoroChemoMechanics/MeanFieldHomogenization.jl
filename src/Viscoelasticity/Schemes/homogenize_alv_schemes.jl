# =============================================================================
#  homogenize_alv_schemes.jl: one method of `_homogenize_alv_dispatch` per scheme.
#
#  Each takes the operators of the phases prepared by `homogenize_alv.jl` and
#  calls the algebra of the scheme (`schemes_alv.jl` and its neighbors), the
#  cracks included.
# =============================================================================

# ── Iso-symmetry detection for the scheme fast path ─────────────────────────
#
# When every (6n × 6n) block matrix supplied to the scheme step is in
# iso form, the scheme algebra reduces to two independent scalar n × n
# Volterra problems on (α, β).  This is ~108× cheaper for matrix-matrix
# products and ~18× for inversion compared to the generic block-LU
# `(6n × 6n)` path.

# ── Dispatch table on scheme types ──────────────────────────────────────────
#
# Crack handling.  Every dispatcher honors the optional kwargs
#    crack_data    :: Vector{Tuple{geom, density, sym}}
#    ΔC_cracks_M   :: pre-aggregated stiffness contribution against C̃_M
#    ΔJ_cracks_M   :: pre-aggregated compliance contribution against C̃_M
# computed once in `homogenize_alv` (see the matrix-reference cracks
# loop above).  When `isempty(crack_data)`, the iso/TI fast paths are
# attempted; otherwise the crack-aware generic path is used.

@inline _has_cracks(kw) = haskey(kw, :crack_data) && !isempty(kw[:crack_data])

function _homogenize_alv_dispatch(
        ::RVE, ::Voigt, ::Symbol, ::AbstractVector,
        C_0, C_phases, A_duts, contribs,
        H_phases, fractions, f_M, matrix::Symbol; phase_syms, kw...
    )
    # Voigt ignores cracks (zero-volume convention, mirroring elastic
    # `Schemes/voigt.jl`).  Result depends only on solid volume fractions,
    # each phase stiffness averaged over its orientation distribution.
    fs = [f_M; fractions]
    Cs = map(_maybe_symmetrize_alv, C_phases, phase_syms)
    return _in_cheapest_algebra((), (Cs,)) do a, Cs
        _alg_voigt(a, Cs, fs)
    end
end

function _homogenize_alv_dispatch(
        ::RVE, ::Reuss, ::Symbol, ::AbstractVector,
        C_0, C_phases, A_duts, contribs,
        H_phases, fractions, f_M, matrix::Symbol; phase_syms, kw...
    )
    # Reuss ignores cracks (same convention as elastic `Schemes/reuss.jl`).
    fs = [f_M; fractions]
    all(s -> s isa NoSymmetrize, phase_syms) && return _in_cheapest_algebra((), (C_phases,)) do a, Cs
        _alg_reuss(a, Cs, fs)
    end
    # The compliance of each phase is averaged over its orientation
    # distribution, not its stiffness: the bound averages compliances.
    Ss = map((C, sym) -> _maybe_symmetrize_alv(_alv_inv(C), sym), C_phases, phase_syms)
    return _in_cheapest_algebra((), (Ss,)) do a, Ss
        _alg_inv(a, _alg_voigt(a, Ss, fs))
    end
end

function _homogenize_alv_dispatch(
        ::RVE, ::Dilute, ::Symbol, ::AbstractVector,
        C_0, C_phases, A_duts, contribs,
        H_phases, fractions, f_M, matrix::Symbol; kw...
    )
    _has_cracks(kw) || return _in_class_algebra((_reference(C_0, kw),), (contribs,)) do a, C₀, Ns
        _alg_dilute(a, C₀, Ns, fractions)
    end
    # Cracks: additive — `C̃_dilute + ΔC̃_cracks_M`.
    return _in_class_algebra((_reference(C_0, kw), kw[:ΔC_cracks_M]), (contribs,)) do a, C₀, ΔC, Ns
        _alg_add(a, _alg_dilute(a, C₀, Ns, fractions), ΔC)
    end
end

function _homogenize_alv_dispatch(
        ::RVE, ::DiluteDual, ::Symbol, ::AbstractVector,
        C_0, C_phases, A_duts, contribs,
        H_phases, fractions, f_M, matrix::Symbol; kw...
    )
    # The dual scheme accumulates in COMPLIANCE space, but the per-phase
    # data collected upstream are the STIFFNESS contributions Ñ.  Map them
    # first, with the same exact identity the crack branch uses:
    #     H̃_r = −J̃_M ∘ Ñ_r ∘ J̃_M ,   J̃_M = C̃_M^{-vol} .
    # For a homogeneous inclusion this is algebraically the compliance
    # contribution `(J_r − J_M) ∘ B̃^dil` of the elastic `dilute_dual.jl`
    # (expand `B̃^dil = C̃_r ∘ Ã^dil ∘ J̃_M` and use `J̃_M ∘ C̃_M = 𝟙`); for a
    # heterogeneous one it is the definition the elastic pipeline uses.
    # Feeding the raw Ñ to the compliance sum would add a stiffness to a
    # compliance — see the `glassy limit` / `elastic limit` tests.
    _has_cracks(kw) || return _in_class_algebra((_reference(C_0, kw),), (contribs,)) do a, C₀, Ns
        J_M = _alg_inv(a, C₀)
        _alg_dilute_dual(a, C₀, [-_alg_prod(a, J_M, _alg_prod(a, N, J_M)) for N in Ns], fractions)
    end
    # Cracks: solid compliance contributions and the crack ΔJ̃, inverted back.
    return _in_class_algebra((_reference(C_0, kw), kw[:ΔJ_cracks_M]), (contribs,)) do a, C₀, ΔJ, Ns
        J_M = _alg_inv(a, C₀)
        Hs = [-_alg_prod(a, J_M, _alg_prod(a, N, J_M)) for N in Ns]
        _alg_inv(a, _alg_add(a, _alg_dilute(a, J_M, Hs, fractions), ΔJ))
    end
end

function _homogenize_alv_dispatch(
        ::RVE, ::MoriTanaka, ::Symbol, ::AbstractVector,
        C_0, C_phases, A_duts, contribs,
        H_phases, fractions, f_M, matrix::Symbol; kw...
    )
    if !_has_cracks(kw)
        return _in_class_algebra((_reference(C_0, kw),), (A_duts, contribs)) do a, C₀, As, Ns
            _alg_mori_tanaka(a, C₀, As, Ns, fractions, f_M)
        end
    end
    # Crack-aware MT — ECHOES B·A^{-vol} form.
    #
    # The ECHOES MT body for a phase α reads
    #   strain_Strain_α = sym(A_α(C_M))·C_M     (solid)
    #   stress_Strain_α = sym(C_α·A_α(C_M))·C_M (solid)
    #   strain_Strain_c = ε·sym(H_c(C_M))·C_M   (crack — traction-free → no
    #                                            stress contribution)
    # accumulated as
    #   A_E = f_M·I·C_M + Σ_α f_α·strain_Strain_α + Σ_c strain_Strain_c
    #   B_E = f_M·C_M    + Σ_α f_α·stress_Strain_α
    # and `C_eff = B_E · A_E^{-vol}`.  Factoring `C_M` out on the right
    # (allowed when symmetrize is iso/TI/ortho-compatible with C_M)
    # reduces to the MFH additive form **plus** a non-zero crack
    # `Ã_crack = ε·sym(H_c)·C_M` term in the denominator accumulator.
    # That is the ECHOES-equivalent MT formula at finite density.
    # `H_full = ε·sym(H_c)` already includes the Budiansky factor and the
    # iso/TI projection.  Right-multiplied by `C_0` (Volterra product) it is
    # `ε·sym(H_c)·C_M` — the ECHOES `strain_Strain` term; summed, not
    # accumulated into a buffer of `C_0`'s type, so that a dual crack density
    # carries.
    C₀ = _reference(C_0, kw)
    A_crack_total = sum(H_full * C₀ for (_, _, _, H_full) in kw[:crack_data])
    fractions_aug = vcat(fractions, [one(eltype(C_0))])
    return _in_class_algebra((C₀,), (vcat(A_duts, [A_crack_total]), vcat(contribs, [kw[:ΔC_cracks_M]]))) do a, C₀, As, Ns
        _alg_mori_tanaka(a, C₀, As, Ns, fractions_aug, f_M)
    end
end

function _homogenize_alv_dispatch(
        rve::RVE, scheme::Maxwell, prop::Symbol,
        times::AbstractVector,
        C_0, C_phases, A_duts, contribs,
        H_phases, fractions, f_M, matrix::Symbol; kw...
    )
    # The Hill kernel is built on the RVE's *distribution shape*, as in the
    # elastic `Schemes.maxwell` — not on a hard-coded sphere, which would make
    # the same scheme answer differently on the elastic and the ALV path.
    #
    # `homogenize_alv` does not go through `validate_cell`, so the requirement
    # is resolved here as well; otherwise an undeclared shape would surface as
    # a `nothing` field access rather than as the explanatory error.
    C_M_law = phase_property(rve, matrix, prop)
    H_0 = _reference_hill_kernel(Schemes.distribution_shape(rve, scheme).shape, C_M_law, _reference(C_0, kw), times)
    return _alv_maxwell_form(C_0, contribs, fractions, H_0, kw)
end

# The Hill kernel of a shape against the matrix of the cell: that of its law, on
# full matrices, in space; in the classes of the operators in the plane, whose
# full matrices the dense kernel does not read.
_reference_hill_kernel(shape, C_M_law, C_0, times) = hill_kernel(shape, C_M_law, times)
_reference_hill_kernel(shape, C_M_law, C_0::VolterraOperator{<:_PlaneClass}, times) = _hill_kernel_op(shape, C_0)

# The Maxwell form `C̃₀ + Ñ ∘ (𝟙 - H̃ ∘ Ñ)⁻¹`, shared by Maxwell and PCW; cracks
# enter the sum of the contributions.
function _alv_maxwell_form(C_0, contribs, fractions, H, kw)
    # Cracks enter as one more contribution, of weight one (the density is in it).
    Ns, fs = _has_cracks(kw) ? (vcat(contribs, [kw[:ΔC_cracks_M]]), vcat(fractions, [one(eltype(C_0))])) : (contribs, fractions)
    return _in_class_algebra((_reference(C_0, kw), H), (Ns,)) do a, C₀, H₀, Ns
        _alg_maxwell(a, C₀, Ns, fs, H₀)
    end
end

# Self-Consistent ALV: re-routes to `self_consistent_alv` (different
# computation flow, since each iteration recomputes the per-phase Hill
# kernels against the running estimate).
function _homogenize_alv_dispatch(
        rve::RVE, sc::SelfConsistent, prop::Symbol,
        times::AbstractVector,
        C_0, C_phases, A_duts, contribs,
        H_phases, fractions, f_M, matrix::Symbol; kw...
    )
    # SC reads cracks directly from the RVE; strip the pre-aggregated
    # crack kwargs, and the phase averages, meant for the simpler scheme
    # dispatchers.
    kw_filt = Iterators.filter(
        p -> !(
            p[1] in
                (:crack_data, :ΔC_cracks_M, :ΔJ_cracks_M, :phase_syms, :C_0_op)
        ),
        kw
    )
    return _alv_sc_solve(sc, Val(4), rve, prop; times, matrix, sc.options..., kw_filt...)
end

# The solver of the ALV self-consistent equations that `SelfConsistent(algorithm = …)`
# and `AsymmetricSelfConsistent(algorithm = …)` select, at order 4 (`Val(4)`) or 2: the
# Picard iteration (`AndersonDefault`, the default) or the row-by-row Newton solver
# (`NewtonDefault`, its `maxiters` per row). The iteration starts from the matrix
# kernel, or from the Picard estimate for Newton: a seed is refused rather than ignored.
function _alv_sc_solve(scheme::Union{SelfConsistent, AsymmetricSelfConsistent}, order::Val, rve, prop; kw...)
    _alv_refuse_seed(string(nameof(typeof(scheme))), scheme.init)
    return _alv_sc_solve(scheme.algorithm, _alv_sc_kind(scheme), order, rve, prop; kw...)
end
_alv_refuse_seed(::AbstractString, ::Nothing) = nothing
_alv_refuse_seed(scheme::AbstractString, init) = throw(
    ArgumentError(
        "homogenize_alv: $scheme(init = $(repr(init))) is not supported for a viscoelastic (ALV) cell, " *
            "whose iteration starts from the matrix kernel; leave `init` unset"
    )
)
# The equation of each scheme: symmetric (every phase in the estimate) or asymmetric
# (the contributions measured against the matrix).
_alv_sc_kind(::SelfConsistent) = Val(:sc)
_alv_sc_kind(::AsymmetricSelfConsistent) = Val(:asc)
_alv_sc_solve(::AndersonDefault, kind::Val, order::Val, rve, prop; kw...) = _alv_picard(kind, order, rve, prop; kw...)
_alv_sc_solve(::NewtonDefault, kind::Val, order::Val, rve, prop; maxiters::Int = 30, kw...) =
    _alv_newton(kind, order, rve, prop; maxiters_per_row = maxiters, kw...)
_alv_sc_solve(algorithm, kind::Val, ::Val, rve, prop; kw...) = throw(
    ArgumentError(
        "homogenize_alv: $(_alv_sc_scheme_name(kind))(algorithm = $(algorithm)) is not available for a viscoelastic (ALV) cell; " *
            "use AndersonDefault() (Picard iteration, the default) or NewtonDefault() (row-by-row Newton)"
    )
)
_alv_sc_scheme_name(::Val{:sc}) = "SelfConsistent"
_alv_sc_scheme_name(::Val{:asc}) = "AsymmetricSelfConsistent"

# The Picard iteration of each equation and order.
_alv_picard(::Val{:sc}, ::Val{4}, rve, prop; kw...) = _self_consistent_alv(rve, prop; kw...)
_alv_picard(::Val{:sc}, ::Val{2}, rve, prop; kw...) = _self_consistent_alv_order2(rve, prop; kw...)
_alv_picard(::Val{:asc}, order::Val, rve, prop; kw...) = _asc_alv(order, rve, prop; kw...)

# Asymmetric Self-Consistent ALV.  Same ingredients as `SelfConsistent`
# but the iteration update is anchored on the matrix property C_M
# rather than the running estimate (cf. `schemes_alv_asc.jl`).
function _homogenize_alv_dispatch(
        rve::RVE, asc::AsymmetricSelfConsistent, prop::Symbol,
        times::AbstractVector,
        C_0, C_phases, A_duts, contribs,
        H_phases, fractions, f_M, matrix::Symbol; kw...
    )
    kw_filt = Iterators.filter(
        p -> !(
            p[1] in
                (:crack_data, :ΔC_cracks_M, :ΔJ_cracks_M, :phase_syms, :C_0_op)
        ),
        kw
    )
    return _alv_sc_solve(asc, Val(4), rve, prop; times, matrix, asc.options..., kw_filt...)
end

# Ponte-Castañeda & Willis ALV.  Algebraically identical to Maxwell in
# the single-shape case, but uses the `rve.distribution_shape` for the
# Hill kernel instead of a fixed sphere.
function _homogenize_alv_dispatch(
        rve::RVE, scheme::PonteCastanedaWillis, prop::Symbol,
        times::AbstractVector,
        C_0, C_phases, A_duts, contribs,
        H_phases, fractions, f_M, matrix::Symbol; kw...
    )
    C_M_law = phase_property(rve, matrix, prop)
    dist = Schemes.distribution_shape(rve, scheme)
    dist isa UniformDistribution ||
        throw(ArgumentError("PCW-ALV: only UniformDistribution is currently supported"))
    H_d = _reference_hill_kernel(dist.shape, C_M_law, _reference(C_0, kw), times)
    # PCW is Maxwell with the Hill kernel of the distribution shape.
    return _alv_maxwell_form(C_0, contribs, fractions, H_d, kw)
end

# Differential ALV — SciML ODE on the fictitious incorporation time τ.
function _homogenize_alv_dispatch(
        rve::RVE, sch::DifferentialScheme, prop::Symbol,
        times::AbstractVector,
        C_0, C_phases, A_duts, contribs,
        H_phases, fractions, f_M, matrix::Symbol; kw...
    )
    return differential_alv(
        rve, prop; times = times, matrix = matrix,
        _diff_alv_options(sch)...
    )
end

# Solver options shared by the order-4 and order-2 ALV differential
# drivers.  Mirrors the elastic `DifferentialScheme` contract: the
# recognized keywords are read out, everything else is forwarded to
# the SciML `solve`.
function _diff_alv_options(sch::DifferentialScheme)
    return (
        nsteps = get(sch.options, :nsteps, 100),
        trajectory = sch.trajectory,
        abstol = get(sch.options, :abstol, 1.0e-8),
        reltol = get(sch.options, :reltol, 1.0e-6),
        alg = get(sch.options, :alg, nothing),
        formulation = get(sch.options, :formulation, :stiffness),
        solver_kwargs = Base.structdiff(
            sch.options,
            NamedTuple{(:nsteps, :abstol, :reltol, :alg, :formulation)}
        ),
    )
end

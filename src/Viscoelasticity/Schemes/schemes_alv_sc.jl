# =============================================================================
#  schemes_alv_sc.jl — time-domain self-consistent (SC) homogenization.
#
#  Iterates the symmetric SC fixed point on the discrete `(6n × 6n)`
#  effective relaxation matrix:
#
#    C̃_{m+1} = (Σ_α f_α C̃_α ∘ Ã_α^dil(C̃_m)) ∘ (Σ_α f_α Ã_α^dil(C̃_m))^{-vol}
#
#  where the sum runs over **all** phases (the matrix included), and the
#  dilute concentration `Ã_α^dil(C̃_m)` is computed against the running
#  estimate `C̃_m` itself.  Picard iteration with optional damping;
#  convergence on the Frobenius norm of the residual `C̃_{m+1} − C̃_m`.
#
#  The estimate is kept in one symmetry class, decided once from the phases
#  (`_estimate_class`, shared with the asymmetric and differential schemes):
#  isotropic, where the Hill kernel against it is the closed form of
#  `hill_alv.jl`; transversely isotropic about an axis every phase is invariant
#  about, where it is the quadrature over the polar angle of `hill_alv_ti.jl`;
#  dense otherwise, the quadrature over the half sphere of `hill_alv_aniso.jl`.
#
#  Reference: sanahuja2013 §3.2 ; barthelemyIJES2019 §4 ;
#  ECHOES manual `viscoelasticity_time.qmd` § "SC ALV scheme".
# =============================================================================

# A crack family as the SC schemes consume it: its geometry, its density, its
# orientation projection and the Volterra matrices of its optional normal and
# tangential interface laws (`:Rn`, `:Rt`).
function _alv_crack_record(rve, name, a::CrackDensity, times, who)
    ph = rve.phases[name]
    ph.geometry isa MFH_Core.AbstractCrack ||
        throw(ArgumentError("$who: phase $name has CrackDensity but geometry is not a crack"))
    Rn_mat = _trapezoidal_relaxation_scalar(get(ph.properties, :Rn, nothing), times)
    Rt_mat = _trapezoidal_relaxation_scalar(get(ph.properties, :Rt, nothing), times)
    return (ph.geometry, a.value, phase_symmetrize(rve, name), Rn_mat, Rt_mat)
end

"""
    self_consistent_alv(rve, prop; times,
                        abstol = 1e-10, reltol = 1e-8, maxiters = 200,
                        damping = 0.0, verbose = false,
                        select_best = false) -> Matrix

Self-consistent ALV homogenization.  Iterates the symmetric Picard
fixed point on the ``6n\\times 6n`` block matrix until convergence.

The initial estimate is the discretized matrix kernel ``\\widetilde{\\mathbb{C}}_0``. Each
iteration rebuilds the per-phase Hill kernels against the current
estimate, computes the dilute concentration tensors,
and forms ``\\widetilde{\\mathbb{C}}^{(m+1)}``.

The estimate is kept in the class its phases allow: isotropic when every phase
keeps it so (spheres of isotropic behavior, layered spheres, phases averaged
with `symmetrize = :iso`), where its Hill kernels are the closed form;
transversely isotropic about an axis ``\\underline{n}`` when every phase and the
matrix are invariant about it (spheres, spheroids and circular cylinders of
axis ``\\underline{n}``, behaviors isotropic or transversely isotropic about
``\\underline{n}``), where they are a quadrature over the polar angle; of any
anisotropy otherwise, by a quadrature over the half sphere of the directions
([theory](@ref th-visco-hill-aniso)). Crack families and layered inclusions are
computed against an isotropic estimate only.

Returns the converged effective relaxation matrix.

# Keyword arguments

- `abstol`     — absolute Frobenius tolerance on ``\\|\\widetilde{\\mathbb{C}}^{(m+1)} - \\widetilde{\\mathbb{C}}^{(m)}\\|``.
- `reltol`     — additive relative tolerance (multiplied by ``\\|\\widetilde{\\mathbb{C}}^{(m)}\\|``).
- `maxiters`   — hard iteration cap.
- `damping`    — Picard relaxation ``0 \\le`` `damping` ``< 1`` (0 = no damping).
- `verbose`    — print residual norms each iteration.
- `select_best`— return the best iterate seen (rather than the last)
  when convergence stalls.
"""
self_consistent_alv(rve::RVE, prop::Symbol; kw...) = Matrix(_self_consistent_alv(rve, prop; kw...))

# The same, returning a `VolterraOperator` when it iterates in the classes of the
# operators (what `homogenize_alv` keeps), a full matrix otherwise.
function _self_consistent_alv(
        rve::RVE, prop::Symbol;
        times::AbstractVector{<:Real},
        matrix::Union{Nothing, Symbol} = nothing,
        abstol::Real = 1.0e-10,
        reltol::Real = 1.0e-8,
        maxiters::Int = 200,
        damping::Real = 0.0,
        verbose::Bool = false,
        select_best::Bool = false
    )
    d = _sc_alv_phases(rve, prop, times, matrix, "self_consistent_alv", Val(:sc))
    # Without layered spheres, the iteration runs in the classes of the operators;
    # otherwise on full matrices, the estimate being isotropic.
    if isempty(d.layered_data)
        Tp = _alv_promoted_eltype(d.C_phases, d.fractions, Matrix{Float64}[], d.crack_data)
        Tp = mapreduce(g -> eltype(tens_UA(g)), promote_type, d.geometries; init = Tp)
        return _sc_alv_in_classes(
            d.C_0, d.class, d.C_phases, d.geometries, d.fractions, d.symmetrizes, d.crack_data, Tp;
            abstol, reltol, maxiters, damping, verbose, select_best
        )
    end
    dense = _sc_alv_dense_data(d)
    # The running estimate carries the promoted eltype of every input (kernels,
    # fractions, geometry tensors, crack data, layers) so Dual parameters propagate
    # through the fixed point.
    return _fixed_point_dense(
        C_m -> _sc_alv_dense_step(C_m, dense, times), _sc_alv_dense_eltype(dense, times).(dense.C_0), "SC-ALV";
        abstol, reltol, maxiters, damping, verbose, select_best
    )
end

# The phases of an ALV self-consistent cell, read once for the Picard and the Newton
# solvers (`who` names the caller in the messages, `kind` the equation, `Val(:sc)` or
# `Val(:asc)`): the matrix kernel, then the phases with a Hill kernel, the crack
# families and the layered spheres, each in a list of its own, and the class of the
# running estimate. Containers are eltype-generic: volume fractions, crack densities
# and geometry-derived tensors may carry `ForwardDiff.Dual` (or any Number)
# coefficients.
function _sc_alv_phases(rve::RVE, prop::Symbol, times, matrix, who::AbstractString, kind::Val)
    m = host_phase_name(rve, matrix, who)
    C_M_law = phase_property(rve, m, prop)
    C_M_law isa ALVProperty ||
        throw(ArgumentError("$who: matrix property is neither a viscoelastic law, a relaxation operator nor an elastic tensor"))
    grid = TimeGrid(times)
    C_0 = _relaxation_operator(C_M_law, grid)
    # The host enters through the Hill kernel of its shape, which a layered one lacks.
    _alv_refuse_layered_host(who, m, rve.phases[m].geometry)
    C_phases = AbstractMatrix[C_0]
    geometries = MFH_Core.AbstractInclusion[rve.phases[m].geometry]
    fractions = [volume_fraction(rve, m)]
    symmetrizes = AbstractSymmetrize[NoSymmetrize()]
    # crack_data tuple: (geom, density, sym, Rn_mat::Union{Nothing, Matrix},
    #                    Rt_mat::Union{Nothing, Matrix}).  The interface
    # matrices are pre-discretized once on the times grid and reused by
    # every SC iteration when computing the crack stiffness contribution
    # against the running estimate C_m.
    crack_data = Tuple{
        Any, Any, AbstractSymmetrize,
        Union{Nothing, AbstractMatrix},
        Union{Nothing, AbstractMatrix},
    }[]
    # Layered inclusions have no Hill kernel: their concentration and stress come
    # from their radial problems, against the running estimate, at every iteration.
    layered_data = NamedTuple[]
    # The phases computed against an isotropic estimate only, with what they are.
    iso_only = Tuple{Symbol, String}[]
    for name in inclusion_phase_names(rve, m)
        ph = rve.phases[name]
        a = rve.amounts[name]
        sym = phase_symmetrize(rve, name)
        # The phases of a cell are of many types, known at run time: a branch.
        if ph.geometry isa _LayeredALV
            # A layered sphere is isotropic; a layered cylinder, transversely
            # isotropic, needs an isotropic orientation average.
            _alv_diff_keeps_iso(ph.geometry, sym, nothing) ||
                _alv_iso_error(who, name, "the transversely isotropic contribution")
            _alv_layered_estimate(who, C_0)
            push!(layered_data, (geom = ph.geometry, f = _amount_value(rve, name), sym = sym))
            push!(iso_only, (name, "the layered inclusion"))
            continue
        end
        # A crack family is transversely isotropic about its normal before an
        # isotropic orientation average, and its compliance is computed against an
        # isotropic estimate.
        if _is_crack_family(a)
            sym isa IsoSymmetrize ||
                _alv_iso_error(who, name, "the transversely isotropic crack contribution")
            push!(crack_data, _alv_crack_record(rve, name, a, times, who))
            push!(iso_only, (name, "the crack family"))
            continue
        end
        C_r_law = phase_property(rve, name, prop)
        C_r_law isa ALVProperty ||
            throw(ArgumentError("$who: phase $name property is neither a viscoelastic law, a relaxation operator nor an elastic tensor"))
        push!(C_phases, _relaxation_operator(C_r_law, grid))
        push!(geometries, ph.geometry)
        push!(fractions, _amount_value(rve, name))
        push!(symmetrizes, sym)
    end
    entries = Any[_sc_host_entries(kind, geometries[1], C_0)..., Iterators.drop(zip(geometries, symmetrizes, C_phases), 1)...]
    class = _estimate_class(C_0.class isa TensISO && all(e -> _alv_diff_keeps_iso(e...), entries), C_0, entries)
    _alv_refuse_iso_only(who, iso_only, class)
    return (; C_0, C_phases, geometries, fractions, symmetrizes, crack_data, layered_data, class)
end

# The host as a phase of the estimate: in the symmetric scheme, through the Hill
# kernel of its shape; in the asymmetric one, through its kernel alone, which
# `_estimate_class` reads in any case.
_sc_host_entries(::Val{:sc}, geom, C_0) = ((geom, NoSymmetrize(), C_0),)
_sc_host_entries(::Val{:asc}, geom, C_0) = ()

# The layered inclusions enter the iteration on full matrices, which are those of
# space.
_alv_layered_estimate(who, C_0) = nothing
_alv_layered_estimate(who, ::VolterraOperator{<:_PlaneClass}) = _alv_plane_error("$who with a LayeredCylinder")

# The phases on full matrices, for the step on full matrices: the kernels written
# out, and the Mandel forms of the geometry tensors U^A, V^A of each shape (eltype
# following the geometry parameters, Dual-safe).
function _sc_alv_dense_data(d)
    return (;
        C_0 = Matrix(d.C_0),
        C_phases = Matrix[Matrix(C) for C in d.C_phases],
        U_M_phases = Matrix[TensND.mandel(TensND.canonical_components(tens_UA(g)); symmetrize = true) for g in d.geometries],
        V_M_phases = Matrix[TensND.mandel(TensND.canonical_components(tens_VA(g)); symmetrize = true) for g in d.geometries],
        d.fractions, d.symmetrizes, d.crack_data, d.layered_data,
    )
end

# The promoted element type of every input of the step on full matrices.
_sc_alv_dense_eltype(dense, times) = _alv_layered_eltype(
    _alv_promoted_eltype(dense.C_phases, dense.fractions, dense.U_M_phases, dense.crack_data),
    dense.layered_data, dense.C_0, times
)

# One self-consistent step on full matrices, the running estimate `C_m` to the next:
# (Σ f·C·A) ∘ (Σ f·A)^{-1} without cracks, the Echoes form with the explicit J_m of
# the estimate with them (see `_sc_alv_step_echoes_form`), the layered spheres
# entering both sums through their recurrences.
function _sc_alv_dense_step(C_m, dense, times)
    extra_A, extra_CA = _sc_alv_layered_terms(dense.layered_data, C_m, times)
    isempty(dense.crack_data) && return _sc_alv_step(
        C_m, dense.C_phases, dense.U_M_phases, dense.V_M_phases,
        dense.fractions, dense.symmetrizes; extra_A, extra_CA
    )
    return _sc_alv_step_echoes_form(
        C_m, dense.C_phases, dense.U_M_phases, dense.V_M_phases,
        dense.fractions, dense.symmetrizes, dense.crack_data; extra_A, extra_CA
    )
end

# ── The class of the running estimate ──────────────────────────────────────
#
# The schemes whose reference is their running estimate (self-consistent,
# asymmetric self-consistent, differential, at orders 4 and 2) keep it in one
# class, decided once from the phases and stored in it at every step, so that the
# Hill kernels against it take their cheapest route: the closed form against an
# isotropic estimate, the quadrature over the polar angle against a transversely
# isotropic one and a shape of its axis, the quadrature over the half sphere
# against a dense one. The class is the TensND tensor standing for it.

"""
    _estimate_class(iso, R_0, entries) -> class

The class the running estimate is stored in: isotropic when `iso` (every phase
keeps the estimate isotropic); otherwise transversely isotropic about an axis
``\\underline{n}`` (`_ti_class`, whose values need not be major-symmetric), when
the matrix kernel `R_0` and every phase are invariant about ``\\underline{n}``;
dense otherwise.
`entries` are the phases `(geom, sym, R)`, `R` the relaxation operator of the
phase. ``\\underline{n}`` is the first axis met: that of the class of `R_0`, then,
phase after phase not averaged over all orientations, that of its class, of its
shape and of its orientation average. A phase is invariant about
``\\underline{n}`` when it is averaged over all orientations, or when its shape is
a sphere, a spheroid or a circular cylinder of axis ``\\underline{n}`` and its
values belong to the class (an average about ``\\underline{n}`` leaving it as
it is). In the plane, which has no axis, off the isotropic class is dense.
"""
_estimate_class(iso::Bool, R_0::VolterraOperator, entries) = iso ? _iso_class(R_0.class) : _estimate_class_off_iso(R_0, entries)

_estimate_class_off_iso(R_0::VolterraOperator{<:_PlaneClass}, entries) = _dense_class(R_0.class)
function _estimate_class_off_iso(R_0::VolterraOperator, entries)
    n = _first_axis(_class_axis(R_0.class), (_entry_axis(e...) for e in entries)...)
    n === nothing && return _dense_class(R_0.class)
    c = _ti_class(Val(_order(R_0.class)), n)
    return _invariant_about(c, R_0) && all(e -> _invariant_about(c, e...), entries) ? c : _dense_class(R_0.class)
end

# The first of the axes that is one.
_first_axis() = nothing
_first_axis(::Nothing, rest...) = _first_axis(rest...)
_first_axis(n, rest...) = n

# The axis a phase brings: none when it is averaged over all orientations.
_entry_axis(geom, ::IsoSymmetrize, R) = nothing
_entry_axis(geom, sym, R) = _first_axis(_class_axis(R.class), _shape_axis(geom), _symmetrize_axis(sym))
_class_axis(c::TensTI) = TensND.axis(c)
_class_axis(c) = nothing
_symmetrize_axis(s::TISymmetrize) = s.axis
_symmetrize_axis(s) = nothing

# An operator is invariant about the axis of `c` when its values belong to `c`; a
# phase, when its orientation average makes it so, or when its shape and its operator
# are invariant (an average about that axis then leaves its quantities as they are).
_invariant_about(c, R::VolterraOperator) = last(_converted(R, c, _CLASS_RTOL)) === nothing
_invariant_about(c, geom, ::IsoSymmetrize, R) = true
_invariant_about(c, geom, ::NoSymmetrize, R) = _shape_invariant_about(c, geom) && _invariant_about(c, R)
_invariant_about(c, geom, s::TISymmetrize, R) =
    TensND.isparallel(s.axis, TensND.axis(c)) && _invariant_about(c, geom, NoSymmetrize(), R)
_shape_invariant_about(c, geom::_AxialShape) = _shares_axis(c, geom)
_shape_invariant_about(c, geom) = false

# The running estimate in its class: kept as is when it is there, converted when its
# class is wider, refused when its values are off it.
_as_estimate(R, ::TensISO) = _as_iso_estimate(R)
_as_estimate(R, c) = convert_class(R, c; check = true)

# The running estimate in the isotropic class: kept as is when it is there,
# converted when its class is wider, refused when its values are off it.
_as_iso_estimate(R::VolterraOperator{<:Union{TensISO{4}, TensISO{2}}}) = R
_as_iso_estimate(R::VolterraOperator) = convert_class(R, _iso_class(R.class); check = true)

# What the Hill kernels of one step share: the two scalar inverses of an isotropic
# estimate, computed once; nothing otherwise, each kernel reading the estimate.
_hill_reference(C_m::VolterraOperator{<:TensISO{4}}) = _alv_iso_inverses(C_m)
_hill_reference(C_m::VolterraOperator) = nothing

# The Hill kernel of the shape `g` against the estimate `C_m`, in the class of the
# shape from the two inverses of an isotropic estimate, by `_hill_kernel_op` otherwise.
_estimate_hill_kernel(g, C_m, (J_long, J_shear)::Tuple) = _hill_kernel_op(g, J_long, J_shear, C_m.grid)
_estimate_hill_kernel(g, C_m, ::Nothing) = _hill_kernel_op(g, C_m)

# The dilute concentration of a phase of stiffness `C` and shape `g` against the
# estimate `C_m`, `ref` its `_hill_reference`.
_dilute_in_classes(C, g, C_m, ref) = inv(I + _estimate_hill_kernel(g, C_m, ref) * (C - C_m))

# ── The iteration in the classes of the operators ──────────────────────────
#
# The running estimate is stored by the blocks of its class: two n×n blocks when it
# is isotropic. Each phase's Hill kernel is built against it (from the two scalar
# inverses of an isotropic estimate, computed once per iteration); the
# concentrations are averaged and divided in the block algebra, so that no 6n×6n
# matrix is written out for an isotropic or transversely isotropic estimate.
function _sc_alv_in_classes(
        C_0, class, C_phases, geometries, fractions, symmetrizes, crack_data, ::Type{Tp};
        abstol, reltol, maxiters, damping, verbose, select_best
    ) where {Tp}
    step(C_m) = _sc_alv_step_in_classes(C_m, class, C_phases, geometries, fractions, symmetrizes, crack_data)
    return _fixed_point_in_classes(step, C_0, class, Tp, "SC-ALV"; abstol, reltol, maxiters, damping, verbose, select_best)
end

# The Picard iteration of the self-consistent schemes on an estimate stored by the
# blocks of `class`: `step` maps an estimate to the next; convergence on the Frobenius
# norm of the full matrices (read on the blocks), relaxation by `damping`.
function _fixed_point_in_classes(
        step::F, C_0, class, ::Type{Tp}, name;
        abstol, reltol, maxiters, damping, verbose, select_best
    ) where {F, Tp}
    C_m = _as_estimate(_with_eltype(Tp, C_0), class)
    best_resid = Inf
    C_best = C_m
    for iter in 1:maxiters
        C_new = step(C_m)
        Δ = norm(C_new - C_m)
        tol_eff = abstol + reltol * norm(C_m)
        verbose && @info "$name iter $iter : ‖Δ‖ = $(Δ)   tol = $tol_eff"
        if select_best && Δ < best_resid
            best_resid = Δ
            C_best = C_new
        end
        Δ ≤ tol_eff && return C_new
        C_m = (1 - damping) * C_new + damping * C_m
    end
    @debug "$name: maxiters=$(maxiters) reached without convergence" abstol reltol
    return select_best ? C_best : C_m
end

# The same on full matrices (with layered spheres, whose recurrences are written on
# them): `step` maps an estimate to the next, from `X_0`.
function _fixed_point_dense(step::F, X_0, name; abstol, reltol, maxiters, damping, verbose, select_best) where {F}
    X = X_0
    best_resid = Inf
    X_best = X
    for iter in 1:maxiters
        X_new = step(X)
        Δ = norm(X_new - X)
        tol_eff = abstol + reltol * norm(X)
        verbose && @info "$name iter $iter : ‖Δ‖ = $(Δ)   tol = $tol_eff"
        if select_best && Δ < best_resid
            best_resid = Δ
            X_best = X_new
        end
        Δ ≤ tol_eff && return X_new
        X = (1 - damping) .* X_new .+ damping .* X
    end
    @debug "$name: maxiters=$(maxiters) reached without convergence" abstol reltol
    return select_best ? X_best : X
end

function _sc_alv_step_in_classes(C_m, class, C_phases, geometries, fractions, symmetrizes, crack_data)
    ref = _hill_reference(C_m)
    terms = map(C_phases, geometries, fractions, symmetrizes) do C, g, f, sym
        A = _dilute_in_classes(C, g, C_m, ref)
        f * _maybe_symmetrize_alv(A, sym), f * _maybe_symmetrize_alv(C * A, sym)
    end
    A_avg = reduce(+, first.(terms))
    CA_avg = reduce(+, last.(terms))
    isempty(crack_data) && return _as_estimate(CA_avg * inv(A_avg), class)
    # The Echoes form B ∘ A⁻¹ with the J_m of the estimate explicit: the crack
    # compliances enter the denominator without it (see `_sc_alv_step_echoes_form`).
    J_m = inv(C_m)
    return _as_estimate((CA_avg * J_m) * inv(A_avg * J_m + _crack_compliance_in_classes(C_m, crack_data)), class)
end

# Σ_c sym(ε_c H̃_c(C_m)), the crack compliances against the isotropic estimate, each
# transversely isotropic about its normal before its orientation average.
function _crack_compliance_in_classes(C_m, crack_data)
    terms = map(crack_data) do (geom, ε, sym, Rn_mat, Rt_mat)
        H̃ = _crack_compliance_alv(geom, C_m, Rn_mat, Rt_mat, "self_consistent_alv")
        _maybe_symmetrize_alv(delta_inverse_property_alv(geom, H̃, ε), sym)
    end
    return reduce(+, terms)
end

# The concentration `A` and the average stress `B = Ñ + C ∘ A` of a layered
# sphere against the running estimate `C`, from its recurrences: what a phase
# with a Hill kernel gets from its dilute concentration.
function _alv_layered_AB(s::LayeredSphere, C::AbstractMatrix, times)
    A = gradient_gradient_concentration_alv(s, C, times)
    return A, property_contribution_alv(s, C, times) .+ C * A
end

# Their volume-weighted, symmetrized sums over the layered phases.
function _sc_alv_layered_terms(layered_data, C_m::AbstractMatrix, times)
    isempty(layered_data) && return nothing, nothing
    A_sum = zero(C_m)
    B_sum = zero(C_m)
    for d in layered_data
        A, B = _alv_layered_AB(d.geom, C_m, times)
        A_sum .+= d.f .* _maybe_symmetrize_alv(A, d.sym)
        B_sum .+= d.f .* _maybe_symmetrize_alv(B, d.sym)
    end
    return A_sum, B_sum
end

# The element type a layered phase brings to the running estimate (a dual
# number in one of its layers, for instance), probed once against `C_0`.
function _alv_layered_eltype(Tp, layered_data, C_0, times)
    for d in layered_data
        Tp = promote_type(Tp, eltype(gradient_gradient_concentration_alv(d.geom, C_0, times)), typeof(d.f))
    end
    return Tp
end

# ── Shared per-phase dilute concentration for the SC-ALV bodies ─────────────
#
# `Ã^dil = (𝟙 + P̃_α ∘ ΔC̃)^{-vol}` with the phase Hill kernel
# `P̃_α[i,j] = J_long[i,j]·U_M + J_shear[i,j]·D_M` (geometry tensors `U_M`,
# `D_M = V_M − U_M` against the iso-decoupled running estimate, whose scalar
# Volterra inverses are `J_long`, `J_shear`), evaluated in the cheapest algebra
# the operands share: two scalar n×n Volterra problems for a sphere in an iso
# estimate, the dense 6n×6n ones only for an operand that needs them.
_sc_alv_dilute_conc(C_phase, U_M, V_M, J_long, J_shear, C_m) =
    _alv_dilute_concentration(C_phase, C_m, _alv_hill_blocks(J_long, J_shear, U_M, V_M .- U_M))

# ── ECHOES SC body for ALV with cracks ─────────────────────────────────────
#
# Mirrors the elastic self-consistent SC body :
#   strain_Stress_α  = A_α(C_m) · J_m   (solid, J_m = volterra-inv(C_m))
#   strain_Stress_c  = sym(H_c(C_m))    (void crack — NO trailing J_m)
#   stress_Stress_α  = C_α · strain_Stress_α
#   stress_Stress_c  = 0                (traction-free)
# Accumulators :  A_E = Σ f_α·sym(strain_Stress_α)
#                 B_E = Σ f_α·sym(stress_Stress_α)
# Result   : C_eff = B_E · A_E^{-vol}.  The trailing `J_m` factor
# cancels for solid-only RVEs (recovering `(Σ f·CA)·(Σ f·A)^{-vol}`)
# but not for cracks, whose `strain_Stress` is the bare compliance
# contribution `H_c` without `J_m` factor.  This is the ECHOES SC
# fixed point.
function _sc_alv_step_echoes_form(
        C_m::AbstractMatrix,
        C_phases::AbstractVector{<:AbstractMatrix},
        U_M_phases::AbstractVector{<:AbstractMatrix},
        V_M_phases::AbstractVector{<:AbstractMatrix},
        fractions::AbstractVector{<:Real},
        symmetrizes::AbstractVector{<:AbstractSymmetrize},
        crack_data;
        extra_A::Union{Nothing, AbstractMatrix} = nothing,
        extra_CA::Union{Nothing, AbstractMatrix} = nothing
    )
    T = eltype(C_m)
    A_avg = zero(C_m)    # = Σ f·sym(A_α)            (no J_m yet)
    CA_avg = zero(C_m)   # = Σ f·sym(C_α·A_α)        (no J_m yet)
    extra_A === nothing || (A_avg .+= extra_A)
    extra_CA === nothing || (CA_avg .+= extra_CA)
    J_long, J_shear = _alv_iso_inverses(C_m)
    for α in eachindex(C_phases)
        A_dil = _sc_alv_dilute_conc(C_phases[α], U_M_phases[α], V_M_phases[α], J_long, J_shear, C_m)
        sym = symmetrizes[α]
        A_dil_sym = _maybe_symmetrize_alv(A_dil, sym)
        CA_sym = _maybe_symmetrize_alv(_alv_prod(C_phases[α], A_dil), sym)
        f = T(fractions[α])
        @. A_avg += f * A_dil_sym
        @. CA_avg += f * CA_sym
    end
    # Crack compliance contributions (without J_m factor — that's the
    # essential ECHOES form difference compared to solids).
    H_total = _build_sc_crack_extra_J(C_m, crack_data)
    # Apply the ECHOES `B · A^{-vol}` formula with explicit `J_m`.
    J_m = _alv_inv(C_m)
    A_E = _alv_prod(A_avg, J_m) .+ H_total
    B_E = _alv_prod(CA_avg, J_m)
    return _alv_right_divide(B_E, A_E)
end

# ── Crack compliance contribution against the running estimate ─────────────
#
# `Σ_c ε·sym(H̃_c(C_m))`, the (Sevostianov-corrected) crack compliances against
# the running estimate `C_m`, as a full matrix: the H̃ of the Echoes form of the
# step on full matrices, and, composed with `C_m`, the crack term of the
# concentration in the Newton solver (`schemes_alv_sc_newton.jl`).
function _build_sc_crack_extra_J(C_m::AbstractMatrix, crack_data)
    extra = zero(C_m)
    isempty(crack_data) && return extra
    α_c, β_c = _iso_blocks_alv(C_m, "self_consistent_alv with cracks")
    grid = _operator_grid((C_m,))
    for (geom, ε, sym, Rn_mat, Rt_mat) in crack_data
        H̃ = _crack_compliance_alv(geom, α_c, β_c, Rn_mat, Rt_mat, grid)
        extra += Matrix(_maybe_symmetrize_alv(delta_inverse_property_alv(geom, H̃, ε), sym))
    end
    return extra
end

# Single SC step (legacy MFH form, retained for external callers /
# internal sub-steps that still rely on the standard
# `(Σ f A) ↔ (Σ f C A)` accumulators).
function _sc_alv_step(
        C_m::AbstractMatrix,
        C_phases::AbstractVector{<:AbstractMatrix},
        U_M_phases::AbstractVector{<:AbstractMatrix},
        V_M_phases::AbstractVector{<:AbstractMatrix},
        fractions::AbstractVector{<:Real},
        symmetrizes::AbstractVector{<:AbstractSymmetrize};
        extra_A::Union{Nothing, AbstractMatrix} = nothing,
        extra_CA::Union{Nothing, AbstractMatrix} = nothing
    )
    A_avg = zero(C_m)
    CA_avg = zero(C_m)
    extra_A === nothing || (A_avg .+= extra_A)
    extra_CA === nothing || (CA_avg .+= extra_CA)
    # Iso parameters of the running estimate → scalar Volterra inverses
    # for the Hill-kernel time-space decoupling.
    J_long, J_shear = _alv_iso_inverses(C_m)
    for α in eachindex(C_phases)
        # Phase Hill kernel against the current estimate, dilute concentration
        # and its scaled contribution.
        A_dil = _sc_alv_dilute_conc(C_phases[α], U_M_phases[α], V_M_phases[α], J_long, J_shear, C_m)
        CA = _alv_prod(C_phases[α], A_dil)
        # Apply orientation-averaging projection (`symmetrize=[ISO]` for
        # ECHOES) to both the dilute concentration and its scaled
        # contribution.  This matters per SC iteration so that the
        # running C_m converges to the iso-symmetrized fixed point.
        sym = symmetrizes[α]
        A_dil = _maybe_symmetrize_alv(A_dil, sym)
        CA = _maybe_symmetrize_alv(CA, sym)
        f = fractions[α]
        @. A_avg += f * A_dil
        @. CA_avg += f * CA
    end
    return _alv_right_divide(CA_avg, A_avg)
end

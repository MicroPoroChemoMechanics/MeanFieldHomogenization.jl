# =============================================================================
#  Self-consistent ALV, order 2 (conduction, diffusion) — Picard on the running
#  estimate, the order-2 twin of `self_consistent_alv`:
#
#      K̃ ← (Σ_α f_α B̃_α(K̃)) ∘ (Σ_α f_α Ã_α(K̃))^{-∘},
#
#  over every phase, the matrix included, with Ã_α the dilute concentration of
#  phase α in the running medium and B̃_α = K̃_α ∘ Ã_α its flux. A layered
#  sphere gives Ã_α and B̃_α = Ñ_α + K̃ ∘ Ã_α through its recurrence. The
#  estimate is kept in the class of `_estimate_class` (schemes_alv_sc.jl).
# =============================================================================

# Whether a phase keeps the running estimate isotropic, where the order-2 Hill
# kernel against it is the closed form: a sphere of isotropic conductivity, a
# layered sphere, or an isotropic orientation average.
_alv2_keeps_iso(geom, sym::AbstractSymmetrize, K_r) =
    sym isa IsoSymmetrize || geom isa LayeredSphere ||
    (_alv_geom_is_spherical(geom) && _is_iso_order2_block(K_r))

# The concentration and the flux of one phase in the running medium `K`.
function _sc2_phase_AB(geom, K_r, K, sym, times)
    A = dilute_concentration_alv_order2(K_r, K, hill_kernel_order2_at(geom, K))
    return _maybe_symmetrize_alv2(A, sym), _maybe_symmetrize_alv2(K_r * A, sym)
end
function _sc2_phase_AB(s::_LayeredALV, K_r, K, sym, times)
    A, B = _alv_layered_AB(s, K, times)
    return _maybe_symmetrize_alv2(A, sym), _maybe_symmetrize_alv2(B, sym)
end

# The order-2 fixed point in the classes of the operators: each concentration
# against the estimate stored in `class`, its Hill kernel in the class of the shape
# against an isotropic estimate.
function _sc2_in_classes(K_M, data, cracks, class, times; abstol, reltol, maxiters, damping, verbose, select_best)
    phases = _sc2_class_phases(data, times)
    Tp = _sc2_eltype(K_M, data, cracks, times)
    step(K) = _sc2_step_in_classes(K, class, phases, cracks)
    return _fixed_point_in_classes(
        step, first(phases).K_r, class, Tp, "SC-ALV order 2";
        abstol, reltol, maxiters, damping, verbose, select_best
    )
end

# The phases with their kernels stored by the blocks of their classes, the matrix first.
function _sc2_class_phases(data, times)
    grid = TimeGrid(times)
    candidates = _algebra_candidates(())
    return map(d -> merge(d, (K_r = _as_class_operator(d.K_r, grid, candidates),)), data)
end

function _sc2_step_in_classes(K, class, phases, cracks)
    terms = map(phases) do d
        A = _dilute2_in_classes(d.K_r, d.geom, K)
        d.f * _maybe_symmetrize_alv2(A, d.sym), d.f * _maybe_symmetrize_alv2(d.K_r * A, d.sym)
    end
    return _as_estimate(reduce(+, last.(terms)) * inv(_sc2_with_cracks(reduce(+, first.(terms)), K, cracks)), class)
end

# The sum of the concentrations with the crack families against the running estimate
# `K`, Σ_c sym((4π/3) ε R̃_c(K)) ∘ K: the Echoes form (Σ f B̃ ∘ K̃⁻¹)(Σ f Ã ∘ K̃⁻¹ + ΔR̃)⁻¹
# of the step, written (Σ f B̃)(Σ f Ã + ΔR̃ ∘ K̃)⁻¹, as at order 4.
_sc2_with_cracks(A, K, cracks) = isempty(cracks) ? A : A + _sc2_crack_resistivity(K, cracks) * K
_sc2_crack_resistivity(K, cracks) =
    _sc2_crack_resistivity(_iso_order2_block_alv(K, "self_consistent_alv_order2"), _operator_grid((K,), 3), cracks)
_sc2_crack_resistivity(λ::AbstractMatrix, grid::TimeGrid, cracks) = reduce(
    +, (_maybe_symmetrize_alv2(delta_inverse_property_alv(c.geom, _crack_resistivity_alv(c.geom, λ, c.A_int, grid), c.ε), c.sym) for c in cracks)
)

# The matrix kernel, the phases of an order-2 ALV self-consistent cell and the class
# of its running estimate, read once for the Picard and the Newton solvers (`who`
# names the caller in the messages). Crack families and layered spheres are computed
# against an isotropic estimate only.
function _sc2_phases(rve::RVE, prop::Symbol, times, matrix, who::AbstractString)
    m = host_phase_name(rve, matrix, who)
    K_M_law = phase_property(rve, m, prop)
    K_M_law isa ALVProperty ||
        throw(ArgumentError("$who: matrix property is neither a viscoelastic law, a relaxation operator nor an elastic tensor"))
    K_M = _trapezoidal_relaxation(K_M_law, times, 3)
    crack_names = filter(name -> _is_crack_family(rve.amounts[name]), inclusion_phase_names(rve, m))
    # A crack family is transversely isotropic about its normal before an isotropic
    # orientation average, which the estimate needs.
    cracks = map(crack_names) do name
        ph = rve.phases[name]
        ph.geometry isa MFH_Core.AbstractCrack ||
            throw(ArgumentError("$who: phase $name has CrackDensity but geometry $(typeof(ph.geometry)) is not a crack"))
        sym = phase_symmetrize(rve, name)
        sym isa IsoSymmetrize ||
            _alv_iso_error(who, name, "the transversely isotropic crack contribution")
        A_int = _trapezoidal_relaxation_scalar(get(ph.properties, :α_interface, nothing), times)
        return (geom = ph.geometry, ε = rve.amounts[name].value, sym = sym, A_int = A_int)
    end
    data = map([m; setdiff(inclusion_phase_names(rve, m), crack_names)]) do name
        ph = rve.phases[name]
        sym = phase_symmetrize(rve, name)
        law = phase_property(rve, name, prop)
        law isa ALVProperty ||
            throw(ArgumentError("$who: phase $name property is neither a viscoelastic law, a relaxation operator nor an elastic tensor"))
        K_r = _alv2_phase_kernel(ph.geometry, law, K_M, times)
        ph.geometry isa _LayeredALV && !_alv2_keeps_iso(ph.geometry, sym, K_r) &&
            _alv_iso_error(who, name, "the transversely isotropic contribution")
        f = name === m ? volume_fraction(rve, m) : _amount_value(rve, name)
        return (geom = ph.geometry, K_r = K_r, f = f, sym = sym, name = name, law = law)
    end
    class = _sc2_estimate_class(all(d -> _alv2_keeps_iso(d.geom, d.sym, d.K_r), data), K_M_law, data, times)
    iso_only = vcat(
        [(d.name, "the layered inclusion") for d in data if d.geom isa _LayeredALV],
        [(name, "the crack family") for name in crack_names]
    )
    _alv_refuse_iso_only(who, iso_only, class)
    return K_M, data, cracks, class
end

# The class of the estimate: isotropic as the predicates read the kernels on full
# matrices; otherwise from the operators of the laws, whose classes carry their axes
# (built only then). The layered phases, isotropic only, are left to the refusal.
_sc2_estimate_class(iso::Bool, K_M_law, data, times) =
    iso ? _ISO2 : _estimate_class_off_iso(
        _relaxation_operator(K_M_law, TimeGrid(times)),
        Any[(d.geom, d.sym, _relaxation_operator(d.law, TimeGrid(times))) for d in data if !(d.geom isa _LayeredALV)]
    )

# The promoted element type of every input of the order-2 step: kernels, fractions,
# geometry tensors, and what a layered sphere brings (a dual number in one of its
# layers, for instance), probed once against the matrix kernel.
_sc2_eltype(K_M, data, cracks, times) = mapreduce(
    c -> promote_type(typeof(c.ε), _maybe_eltype(c.A_int)), promote_type, cracks;
    init = mapreduce(d -> _sc2_phase_eltype(d.geom, d, K_M, times), promote_type, data; init = eltype(K_M))
)
_maybe_eltype(::Nothing) = Union{}
_maybe_eltype(A::AbstractMatrix) = eltype(A)
_sc2_phase_eltype(geom, d, K_M, times) = promote_type(eltype(d.K_r), typeof(d.f), eltype(Elasticity.tens_IA(geom)))
_sc2_phase_eltype(s::_LayeredALV, d, K_M, times) =
    promote_type(typeof(d.f), eltype(gradient_gradient_concentration_alv(s, K_M, times)))

# One order-2 self-consistent step on full matrices, the running estimate `K` to the
# next: (Σ f·B) ∘ (Σ f·A + ΔR̃(K) ∘ K)^{-1}, the crack families in the second sum.
function _sc2_dense_step(K, data, cracks, times)
    AB = [_sc2_phase_AB(d.geom, d.K_r, K, d.sym, times) for d in data]
    A = sum(d.f * first(ab) for (d, ab) in zip(data, AB))
    B = sum(d.f * last(ab) for (d, ab) in zip(data, AB))
    return B * volterra_inverse(Matrix(_sc2_with_cracks(A, K, cracks)); block_size = 3)
end

"""
    self_consistent_alv_order2(rve, prop; times, matrix = nothing, abstol = 1e-10,
                               reltol = 1e-8, maxiters = 200, damping = 0.0,
                               verbose = false, select_best = false) -> Matrix

Order-2 (conduction, diffusion) self-consistent estimate in the aging linear
Volterra setting: the fixed point of
``\\widetilde{\\boldsymbol K} = \\bigl(\\sum_\\alpha f_\\alpha\\,\\widetilde{\\boldsymbol K}_\\alpha\\stackrel{\\circ}{\\cdot}\\widetilde{\\boldsymbol A}_\\alpha\\bigr)\\stackrel{\\circ}{\\cdot}\\bigl(\\sum_\\alpha f_\\alpha\\,\\widetilde{\\boldsymbol A}_\\alpha\\bigr)^{-1^{\\circ}}``,
every concentration ``\\widetilde{\\boldsymbol A}_\\alpha`` being taken in the running estimate
``\\widetilde{\\boldsymbol K}``, by Picard iteration from the matrix (the phase `matrix`, or
the one with `fraction = :rest`). A [`LayeredSphere`](@ref MeanFieldHomogenization.LayeredSpheres.LayeredSphere) phase enters
through its recurrence, and an insulating crack family through its resistivity
against the estimate, in the denominator (the form of Echoes, as at order 4).
The estimate is kept in the class its phases allow, as at order 4: isotropic (spheres
of isotropic conductivity, layered spheres, `symmetrize = :iso`), transversely
isotropic about an axis every phase is invariant about, or dense, the Hill kernel
against it being the closed form or a quadrature over the directions; crack families
(which need `symmetrize = :iso`) and layered spheres are computed against an isotropic
estimate only. Reached through
`homogenize_alv(rve, SelfConsistent(), :K; times)`;
`SelfConsistent(algorithm = NewtonDefault())` solves the same equation by a
Newton march through the instants, on an isotropic estimate.
"""
self_consistent_alv_order2(rve::RVE, prop::Symbol; kw...) = Matrix(_self_consistent_alv_order2(rve, prop; kw...))

# The estimate as `homogenize_alv` takes it: an operator stored by the blocks of its
# class without layered spheres, a full matrix with them.
function _self_consistent_alv_order2(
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
    K_M, data, cracks, class = _sc2_phases(rve, prop, times, matrix, "self_consistent_alv_order2")
    # Without layered spheres, whose recurrences are written on full matrices, the
    # iteration runs in the classes of the operators.
    any(d -> d.geom isa _LayeredALV, data) ||
        return _sc2_in_classes(K_M, data, cracks, class, times; abstol, reltol, maxiters, damping, verbose, select_best)
    return _fixed_point_dense(
        K -> _sc2_dense_step(K, data, cracks, times), K_M, "SC-ALV order 2";
        abstol, reltol, maxiters, damping, verbose, select_best
    )
end

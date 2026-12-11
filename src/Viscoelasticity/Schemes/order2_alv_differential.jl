# =============================================================================
#  Differential ALV, order 2 (viscous conduction / diffusion) — SciML ODE on
#  the fictitious incorporation time τ, mirror of the order-4
#  `differential_alv`:
#
#      dK̃/dτ = Σ_α dφ_α/dτ · (K̃_α − K̃) ∘ Ã_α^dil(K̃)
#
#  with the same Sherman-Morrison volume balance and the same
#  trajectories.  State: `vec(K̃)` of size `(3n)²`, the running medium rebuilt
#  in the class of the estimate (`_estimate_class`) at each evaluation.
# =============================================================================

"""
    differential_alv_order2(rve, prop::Symbol; times, nsteps = 100,
                            trajectory = nothing, abstol = 1e-8,
                            reltol = 1e-6, alg = nothing,
                            formulation = :stiffness) -> Matrix

Order-2 (conductivity / diffusion) counterpart of
[`differential_alv`](@ref): the same incorporation-sequence ODE on
``\\tau \\in [0, 1]``, integrated on the ``3n\\times 3n`` ALV conductivity block
matrix.

`formulation = :compliance` integrates the resistivity ``\\widetilde{\\boldsymbol{R}} = \\widetilde{\\boldsymbol{K}}^{-1^{\\circ}}``
instead, through ``\\widetilde{\\boldsymbol{H}}_i = -\\widetilde{\\boldsymbol{R}}\\stackrel{\\circ}{\\cdot}\\widetilde{\\boldsymbol{N}}_i\\stackrel{\\circ}{\\cdot}\\widetilde{\\boldsymbol{R}}``, and inverts the result.

As in the order-4 case the reference of the ODE is the running
effective medium, kept in the class its phases allow: isotropic (spheres of
isotropic conductivity, layered spheres, `symmetrize = :iso`), where the
order-2 Hill kernel is the closed form; transversely isotropic about an axis
every phase and the matrix are invariant about; dense otherwise, the kernel being
a quadrature over the directions. Layered spheres and crack families are
computed against an isotropic medium only.
"""
function differential_alv_order2(
        rve::RVE, prop::Symbol;
        times::AbstractVector{<:Real},
        matrix::Union{Nothing, Symbol} = nothing,
        nsteps::Int = 100,
        trajectory = nothing,
        abstol::Real = 1.0e-8,
        reltol::Real = 1.0e-6,
        alg = nothing,
        formulation::Symbol = :stiffness,
        solver_kwargs::NamedTuple = NamedTuple()
    )
    _diff_alv_check_formulation("differential_alv_order2", formulation)
    m = host_phase_name(rve, matrix, "differential_alv_order2")
    K_M_law = phase_property(rve, m, prop)
    K_M_law isa ALVProperty ||
        throw(ArgumentError("differential_alv_order2: matrix property is neither a viscoelastic law, a relaxation operator nor an elastic tensor"))
    K_0 = _trapezoidal_relaxation(K_M_law, times, 3)
    grid = TimeGrid(times)

    solid_data = NamedTuple[]
    crack_data = NamedTuple[]
    for name in inclusion_phase_names(rve, m)
        amt = rve.amounts[name]
        ph = rve.phases[name]
        sym = phase_symmetrize(rve, name)
        # A crack family: its resistivity against the running medium, computed against
        # an isotropic one, which only an isotropic orientation average keeps so.
        if _is_crack_family(amt)
            ph.geometry isa MFH_Core.AbstractCrack ||
                throw(ArgumentError("differential_alv_order2: phase $name has CrackDensity but geometry $(typeof(ph.geometry)) is not a crack"))
            sym isa IsoSymmetrize ||
                _alv_iso_error("differential_alv_order2", name, "the transversely isotropic crack contribution")
            A_int = _trapezoidal_relaxation_scalar(get(ph.properties, :α_interface, nothing), times)
            push!(crack_data, (name = name, geom = ph.geometry, target = amt.value, sym = sym, A_int = A_int))
            continue
        end
        _diff_alv_refuse_remainder("differential_alv_order2", name, amt)
        K_r_law = phase_property(rve, name, prop)
        K_r_law isa ALVProperty ||
            throw(ArgumentError("differential_alv_order2: phase $name property is neither a viscoelastic law, a relaxation operator nor an elastic tensor"))
        # Stored by the blocks of its class: the right-hand side computes each
        # contribution in the classes of its operators.
        K_r_blocks = _alv2_phase_kernel(ph.geometry, K_r_law, K_0, times)
        ph.geometry isa _LayeredALV && !_alv2_keeps_iso(ph.geometry, sym, K_r_blocks) &&
            _alv_iso_error("differential_alv_order2", name, "the transversely isotropic contribution")
        K_r = _as_class_operator(K_r_blocks, grid, _algebra_candidates(()))
        push!(
            solid_data, (
                name = name, geom = ph.geometry, K_r = K_r,
                target = _amount_value(rve, name), sym = sym,
                iso = _alv2_keeps_iso(ph.geometry, sym, K_r_blocks), law = K_r_law,
            )
        )
    end
    # The class of the running medium (`_sc2_estimate_class`); the layered spheres and
    # the crack families are computed against an isotropic one.
    class = _sc2_estimate_class(_is_iso_order2_block(K_0) && all(sd -> sd.iso, solid_data), K_M_law, solid_data, times)
    iso_only = vcat(
        [(sd.name, "the layered inclusion") for sd in solid_data if sd.geom isa _LayeredALV],
        [(cd.name, "the crack family") for cd in crack_data]
    )
    _alv_refuse_iso_only("differential_alv_order2", iso_only, class)

    paths = _resolve_paths_alv(something(trajectory, Schemes.Proportional()), rve, nsteps, m)

    # State eltype: the matrix law, the phase laws and the targets are not
    # the only inputs the RHS touches — it also rebuilds the order-2 ALV Hill
    # kernel against the running medium at every step
    # (`hill_kernel_order2_at(r.geom, K_curr)`), so an inclusion GEOMETRY
    # reaches the state through that kernel alone.  Probing it once per phase
    # (against hundreds of evaluations during the integration) reports the
    # eltype it actually produces, exactly as `T_contrib` does for the
    # elastic `DifferentialScheme`.
    Tp = eltype(K_0)
    K_0_op = _estimate_operator(K_0, grid, class)
    for sd in solid_data
        Tp = promote_type(
            Tp, eltype(sd.K_r), typeof(sd.target),
            eltype(_diff_alv2_contribution(sd.geom, sd.K_r, K_0_op, times))
        )
    end
    for cd in crack_data
        Tp = promote_type(Tp, typeof(cd.target), _maybe_eltype(cd.A_int))
    end
    sz = 3 * length(grid)
    dual = formulation === :compliance
    # A tuple of concrete records, each carrying its own trajectory: the
    # right-hand side runs over it without a dynamic dispatch per phase.
    ode_p = (
        sz = sz, dual = dual, times = times, grid = grid, class = class,
        solid_data = Tuple(merge(r, (path = paths[r.name],)) for r in solid_data),
        crack_data = Tuple(merge(r, (path = paths[r.name],)) for r in crack_data),
    )
    return _diff_alv_integrate(_diff_alv2_ode_rhs!, K_0, Tp, ode_p, 3; alg, abstol, reltol, solver_kwargs)
end

# The dilute contribution of one phase against the running medium `K_op`:
# in the classes of its operators for an ellipsoid, from the recurrence of a layered
# sphere, which has no Hill kernel, on full matrices.
_diff_alv2_contribution(geom, K_r, K_op, times) = (K_r - K_op) * _dilute2_in_classes(K_r, geom, K_op)
_diff_alv2_contribution(s::_LayeredALV, K_r, K_op, times) = property_contribution_alv(s, Matrix(K_op), times)

# Adds `weight` times a contribution to the right-hand side, mapped to its resistivity
# counterpart −R̃ ∘ Ñ ∘ R̃ in the dual form: on full matrices for a layered sphere,
# in the classes otherwise, as at order 4.
function _diff_alv2_add!(Δ, contrib::AbstractMatrix, weight, dual::Bool, P_curr, grid, class)
    term = dual ? -(P_curr * contrib * P_curr) : contrib
    @. Δ += weight * term
    return nothing
end
_diff_alv2_add!(Δ, contrib::VolterraOperator, weight, dual::Bool, P_curr, grid, class) =
    _diff_alv_add!(Δ, contrib, weight, dual, P_curr, grid, class)

function _diff_alv2_ode_rhs!(du, u, p, τ)
    T = eltype(u)
    P_curr = reshape(u, p.sz, p.sz)
    # The running medium in the class of the estimate, inverted in the class in the
    # dual form.
    P_op = _estimate_operator(P_curr, p.grid, p.class)
    K_op = p.dual ? inv(P_op) : P_op
    Δ = reshape(du, p.sz, p.sz)
    fill!(Δ, zero(T))

    dφ, f0, sum_df = _diff_alv_increments(p.solid_data, τ, T)

    map(p.solid_data, dφ) do r, dφᵢ
        iszero(dφᵢ) && return nothing
        # The order-2 projector: the order-4 one on (3n × 3n) blocks mixed two
        # consecutive time blocks and took the running medium out of its class.
        contrib = _maybe_symmetrize_alv2(_diff_alv2_contribution(r.geom, r.K_r, K_op, p.times), r.sym)
        _diff_alv2_add!(Δ, contrib, dφᵢ, p.dual, P_curr, p.grid, p.class)
        return nothing
    end

    # The crack families: dφ_c · (the conductivity contribution of a unit density
    # against the running medium), a family carrying no volume but diluted by the
    # solid increments, dφ_c = dε_c + (ε_c / f_0) Σ df, as at order 4.
    map(p.crack_data) do r
        εᶜ = r.path.f(τ) * r.target
        dφᶜ = r.path.df(τ) * r.target + (εᶜ / f0) * sum_df
        iszero(dφᶜ) && return nothing
        R̃ = _crack_resistivity_alv(r.geom, only(K_op.blocks), r.A_int, p.grid)
        Ñ = -(K_op * delta_inverse_property_alv(r.geom, R̃, one(T)) * K_op)
        _diff_alv2_add!(Δ, _maybe_symmetrize_alv2(Ñ, r.sym), dφᶜ, p.dual, P_curr, p.grid, p.class)
        return nothing
    end
    return nothing
end

"""
    homogenize_alv_order2(rve, scheme, prop; times)

Alias for [`homogenize_alv`](@ref) when the matrix
property is order-2; `homogenize_alv` can be called directly —
the dispatch on order-2 vs order-4 is automatic from the law sample.
"""
homogenize_alv_order2(
    rve::RVE, scheme::HomogenizationScheme,
    prop::Symbol; kw...
) =
    homogenize_alv(rve, scheme, prop; kw...)

# =============================================================================

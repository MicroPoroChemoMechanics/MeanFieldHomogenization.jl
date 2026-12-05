# =============================================================================
#  Differential ALV — SciML ODE on the fictitious incorporation time τ.
#
#  State : `vec(C̃::Matrix{Float64})` of length `(6n)²`.
#  RHS    : reshape `u → C̃`, build the per-phase Hill kernel against
#           `C̃`, assemble Norris terms via Sherman-Morrison and crack
#           density terms, return the flattened tensor derivative.
#  Solver : the SciML `solve` with `Tsit5` default.
# =============================================================================

"""
    _alv_diff_keeps_iso(geom, sym, C_r) -> Bool

Whether a solid phase leaves the **running** effective medium of the
differential ALV ODE inside the isotropic class.

This matters only for the differential scheme.  The ALV Hill kernel
[`hill_kernel`](@ref) exists for an isotropic reference **only**, and
where Mori-Tanaka or the dilute scheme evaluate it against the (fixed,
isotropic) matrix, the differential scheme evaluates it against the
running estimate ``\\widetilde{\\mathbb{C}}^{\\mathrm{hom}}(\\tau)`` — which an aligned, non-spherical inclusion
progressively takes out of the iso class.  Rather than silently reading
``(\\alpha, \\beta)`` off a matrix that is no longer isotropic, the ODE refuses to
start (see [`differential_alv`](@ref)).

An isotropic orientation average (`symmetrize = :iso`) restores the
property for any shape, which is what randomly oriented inclusions or
cracks mean physically.
"""
function _alv_diff_keeps_iso(geom, sym::AbstractSymmetrize, C_r)
    sym isa IsoSymmetrize && return true
    geom isa LayeredSphere && return true    # iso contribution by construction
    return _alv_geom_is_spherical(geom) && (C_r === nothing || _is_iso_block(C_r))
end

_alv_geom_is_spherical(geom) = false
_alv_geom_is_spherical(::Ellipsoid{3, Elasticity.Spherical}) = true
# The disk: a shape of the plane invariant by its rotations.
_alv_geom_is_spherical(::Ellipsoid{2, Elasticity.Circular}) = true

# Error message shared by the ALV schemes whose reference is the running estimate
# (differential and self-consistent, orders 4 and 2), naming the scheme, the
# offending phase and the two ways out.
function _alv_iso_error(who::AbstractString, name::Symbol, what::AbstractString)
    return throw(
        ArgumentError(
            "$who: $what of phase :$(name) would take the " *
                "running effective medium out of the isotropic class, for which " *
                "no ALV Hill kernel exists. Either give the phase an isotropic " *
                "orientation average (`symmetrize = :iso` in `add_phase!`), or " *
                "use a scheme whose reference medium stays the (isotropic) " *
                "matrix — Mori-Tanaka, dilute, Maxwell, PCW."
        )
    )
end

"""
    differential_alv(rve::RVE, prop::Symbol; times,
                      nsteps = 100, trajectory = nothing,
                      abstol = 1e-8, reltol = 1e-6, alg = nothing,
                      formulation = :stiffness) -> Matrix{T}

Differential homogenization in aging linear viscoelasticity, solved
as a SciML ODE on the fictitious incorporation time ``\\tau \\in [0, 1]``
[norris1985](@cite):

```math
\\frac{\\mathrm{d}\\widetilde{\\mathbb{C}}^{\\mathrm{hom}}}{\\mathrm{d}\\tau}
  = \\sum_i \\frac{\\mathrm{d}\\varphi_i}{\\mathrm{d}\\tau}
                  (\\widetilde{\\mathbb{C}}_i - \\widetilde{\\mathbb{C}}^{\\mathrm{hom}})
                  \\stackrel{\\circ}{:}\\widetilde{\\mathbb{A}}_i^{\\mathrm{dil}}(\\widetilde{\\mathbb{C}}^{\\mathrm{hom}})
   + \\sum_c \\frac{\\mathrm{d}\\varepsilon_c}{\\mathrm{d}\\tau}
              \\Delta\\widetilde{\\mathbb{C}}^{\\mathrm{crack}}_c(\\widetilde{\\mathbb{C}}^{\\mathrm{hom}})
```

with the volume balance ``[\\mathrm{d}f] = (\\mathbb 1 - [f]\\,\\mathbf{U}^{\\!T})\\,[\\mathrm{d}\\varphi]`` inverted by Sherman-
Morrison for solid phases (cracks contribute their density derivative
directly).  Only the end state is kept: `nsteps`, the density of save points
of the elastic [`DifferentialScheme`](@ref), has no effect here; the
integration step is controlled by `abstol` / `reltol`.

`formulation = :compliance` integrates the dual ODE on the creep
function ``\\widetilde{\\mathbb{L}}^{\\mathrm{hom}} = (\\widetilde{\\mathbb{C}}^{\\mathrm{hom}})^{-1^{\\circ}}`` instead, through
``\\widetilde{\\mathbb{H}}_i = -\\widetilde{\\mathbb{L}}^{\\mathrm{hom}}\\stackrel{\\circ}{:}\\widetilde{\\mathbb{N}}_i\\stackrel{\\circ}{:}\\widetilde{\\mathbb{L}}^{\\mathrm{hom}}``, and
inverts the result — the same choice as the elastic
[`DifferentialScheme`](@ref).

Supported inclusion geometries: ellipsoids / spheroids (through the ALV
Hill kernel), `LayeredSphere` (through the bulk + shear ALV
recurrences) and flat cracks (`CrackDensity`).  Because the reference of
the ODE is the *running* medium and the ALV Hill kernel is isotropic
only, every phase must keep that medium isotropic — see
[`_alv_diff_keeps_iso`](@ref); the ODE throws an explicit `ArgumentError`
otherwise instead of returning a wrong answer.
"""
function differential_alv(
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
    _diff_alv_check_formulation("differential_alv", formulation)
    m = host_phase_name(rve, matrix, "differential_alv")
    C_M_law = phase_property(rve, m, prop)
    C_M_law isa ALVProperty ||
        throw(ArgumentError("differential_alv: matrix property is neither a viscoelastic law, a relaxation operator nor an elastic tensor"))
    C_M_full = _trapezoidal_relaxation(C_M_law, times, 6)
    _is_iso_block(C_M_full) ||
        throw(
        ArgumentError(
            "differential_alv: the ALV matrix must be isotropic (the " *
                "differential ODE evaluates the ALV Hill kernel against its " *
                "running effective medium, and that kernel exists for an " *
                "isotropic reference only)."
        )
    )
    n = length(times)

    # Per-phase data : split solids vs cracks.
    solid_data = NamedTuple[]
    crack_data = NamedTuple[]
    for name in inclusion_phase_names(rve, m)
        ph = rve.phases[name]
        amt = rve.amounts[name]
        _diff_alv_refuse_remainder("differential_alv", name, amt)
        if !(amt isa Schemes.CrackDensity)   # volume: the remainder is refused above
            sym = phase_symmetrize(rve, name)
            push!(
                solid_data, (
                    name = name,
                    C_r = _diff_alv_solid_operator(ph.geometry, rve, name, prop, sym, times),
                    geom = ph.geometry,
                    target = amt.value,
                    sym = sym,
                )
            )
        else  # CrackDensity
            ph.geometry isa MFH_Core.AbstractCrack ||
                throw(ArgumentError("differential_alv: phase $name has CrackDensity but geometry $(typeof(ph.geometry)) is not a crack"))
            sym = phase_symmetrize(rve, name)
            # A crack contributes a TI tensor in its own frame; only an
            # isotropic orientation average keeps the running medium iso.
            sym isa IsoSymmetrize ||
                _alv_iso_error("differential_alv", name, "the transversely isotropic crack contribution")
            Rn_mat = _trapezoidal_relaxation_scalar(get(ph.properties, :Rn, nothing), times)
            Rt_mat = _trapezoidal_relaxation_scalar(get(ph.properties, :Rt, nothing), times)
            push!(
                crack_data, (
                    name = name,
                    geom = ph.geometry,
                    target = amt.value,
                    sym = sym,
                    Rn_mat = Rn_mat,
                    Rt_mat = Rt_mat,
                )
            )
        end
    end

    # Trajectory : default proportional path.
    paths = _resolve_paths_alv(something(trajectory, Schemes.Proportional()), rve, nsteps, m)

    # ODE state and parameters — the state carries the promoted eltype of
    # every input (Dual-safe, cf. `_alv_promoted_eltype`).
    Tp = eltype(C_M_full)
    for sd in solid_data
        Tp = promote_type(Tp, typeof(sd.target), _diff_alv_solid_eltype(sd.C_r, sd.geom, C_M_full, times))
    end
    for cd in crack_data
        Tp = promote_type(Tp, typeof(cd.target))
        cd.Rn_mat === nothing || (Tp = promote_type(Tp, eltype(cd.Rn_mat)))
        cd.Rt_mat === nothing || (Tp = promote_type(Tp, eltype(cd.Rt_mat)))
    end
    sz = 6 * n
    dual = formulation === :compliance
    # Tuples of concrete records, each carrying its own trajectory: the
    # right-hand side runs over them without a dynamic dispatch per phase.
    ode_p = (
        sz = sz,
        solid_data = Tuple(merge(r, (path = paths[r.name],)) for r in solid_data),
        crack_data = Tuple(merge(r, (path = paths[r.name],)) for r in crack_data),
        times = times,
        grid = TimeGrid(times),
        dual = dual,
    )
    return _diff_alv_integrate(_diff_alv_ode_rhs!, C_M_full, Tp, ode_p, 6; alg, abstol, reltol, solver_kwargs)
end

# The formulation of the differential drivers, a run-time keyword.
_diff_alv_check_formulation(who::AbstractString, formulation::Symbol) =
    formulation in (:stiffness, :compliance) || throw(
    ArgumentError("$who: formulation must be :stiffness or :compliance; got :$(formulation)")
)

# An inclusion phase is integrated up to its target, which the volume complement
# does not have.
_diff_alv_refuse_remainder(who::AbstractString, name::Symbol, ::Schemes.AbstractAmount) = nothing
_diff_alv_refuse_remainder(who::AbstractString, name::Symbol, ::Schemes.Remainder) = throw(
    ArgumentError(
        "$who: phase :$(name) carries the volume complement and so has no target to " *
            "integrate up to; name it as the matrix, or give it an explicit fraction."
    )
)

# The element type a solid phase brings to the state: its kernel and its shape, or,
# for a layered inclusion (no kernel of its own), its contribution against the matrix.
_diff_alv_solid_eltype(C_r, geom, C_M, times) = promote_type(eltype(C_r), eltype(tens_UA(geom)))
_diff_alv_solid_eltype(::Nothing, geom, C_M, times) = eltype(property_contribution_alv(geom, C_M, times))

# The differential ODE integrated over τ ∈ [0, 1] from the kernel `X_M` of the matrix
# (`block_size` rows per instant) in the element type `Tp`, and its end state as a
# relaxation matrix. With `p.dual` the state is the Volterra inverse of the kernel
# (the creep function, the resistivity), inverted back at the end.
function _diff_alv_integrate(rhs!::F, X_M::AbstractMatrix, ::Type{Tp}, p, block_size::Int; alg, abstol, reltol, solver_kwargs) where {F, Tp}
    x0 = vec(Tp.(p.dual ? volterra_inverse(X_M; block_size) : X_M))
    sol = solve(
        ODEProblem(rhs!, x0, (0.0, 1.0), p),
        something(alg, Tsit5());
        abstol, reltol,
        # Only the end state is returned: one copy of the dense state, not one per point.
        saveat = (1.0,),
        dense = false,
        solver_kwargs...
    )
    P_end = reshape(sol.u[end], size(X_M))
    return p.dual ? volterra_inverse(P_end; block_size) : P_end
end

# The increments dφ_α/dτ of the solid phases at τ, the fraction f_0 left to the
# matrix and Σ df/dτ: the volume balance [df] = (𝟙 − [f] Uᵀ) [dφ] inverted by
# Sherman–Morrison, dφ_α = df_α + (f_α / f_0) Σ df.
function _diff_alv_increments(solid_data, τ, ::Type{T}) where {T}
    f = map(r -> r.path.f(τ) * r.target, solid_data)
    df = map(r -> r.path.df(τ) * r.target, solid_data)
    f0 = one(T) - sum(f; init = zero(T))
    sum_df = sum(df; init = zero(T))
    return map((fᵢ, dfᵢ) -> dfᵢ + (fᵢ / f0) * sum_df, f, df), f0, sum_df
end

# A layered sphere: the moduli of its layers, carried by the geometry, are the
# material data; the declared phase property is a placeholder, as in the elastic
# pipeline.
_diff_alv_solid_operator(::LayeredSphere, rve, name, prop, sym, times) = nothing
# Any other inclusion: its relaxation operator, stored by the blocks of its class,
# in which the right-hand side computes its contribution.
function _diff_alv_solid_operator(geom, rve, name, prop, sym, times)
    C_r_law = phase_property(rve, name, prop)
    C_r_law isa ALVProperty ||
        throw(ArgumentError("differential_alv: phase $name property is neither a viscoelastic law, a relaxation operator nor an elastic tensor"))
    C_r = _relaxation_operator(C_r_law, TimeGrid(times))
    _alv_diff_keeps_iso(geom, sym, C_r) ||
        _alv_iso_error("differential_alv", name, "the shape or the anisotropy")
    return C_r
end

# ── ALV ODE RHS ─────────────────────────────────────────────────────────────

function _diff_alv_ode_rhs!(du, u, p, τ)
    T = eltype(u)
    # In the dual form the state carries J̃ and every phase kernel is still
    # evaluated against the running relaxation C̃ = J̃^{-vol}; each stiffness
    # contribution Ñ is mapped to its compliance counterpart by the exact
    # identity H̃ = − J̃ ∘ Ñ ∘ J̃ (same relation as
    # `property_contribution_alv(crack, …)`, read backwards).
    P_curr = reshape(u, p.sz, p.sz)
    C_curr = p.dual ? _alv_inv(P_curr) : P_curr
    Δ = reshape(du, p.sz, p.sz)
    fill!(Δ, zero(T))

    # Only solid phases enter the volume balance; the crack loop below reads f_0
    # and the sum as well.
    dφ, f0, sum_df = _diff_alv_increments(p.solid_data, τ, T)

    # The running medium is isotropic (the setup refuses what would take it out
    # of the class): its two blocks, and their Volterra inverses, shared across the
    # solid phases.
    C_op = _iso_operator(C_curr, p.grid, Val(4))
    J_long, J_shear = _alv_iso_inverses(C_op)
    map(p.solid_data, dφ) do r, dφᵢ
        iszero(dφᵢ) || _diff_alv_add!(
            Δ, _maybe_symmetrize_alv(_diff_alv_solid_contribution(r, r.geom, C_curr, C_op, J_long, J_shear, p.times), r.sym),
            dφᵢ, p.dual, P_curr, p.grid
        )
        return nothing
    end

    # Crack contributions : dε_α/dτ · ΔC̃^crack_α(C̃) where the
    # crack ΔC̃^crack is the dilute stiffness contribution evaluated
    # against the running medium (with optional Sevostianov
    # interface stiffness correction).
    # As in the elastic scheme, a crack family carries no volume but is
    # still diluted by the solid increments:
    #     dφ_c^ε = dε_c + (ε_c / f_0) Σ_{j solid} df_j .
    map(p.crack_data) do r
        εᶜ = r.path.f(τ) * r.target
        dφᶜ = r.path.df(τ) * r.target + (εᶜ / f0) * sum_df
        iszero(dφᶜ) && return nothing
        # In the classes of its operators, against the isotropic operator of the
        # running medium.
        Ñ = property_contribution_alv_at(r.geom, C_op; Rn_mat = r.Rn_mat, Rt_mat = r.Rt_mat)
        _diff_alv_add!(Δ, _maybe_symmetrize_alv(delta_property_alv(r.geom, Ñ, 1.0), r.sym), dφᶜ, p.dual, P_curr, p.grid)
        return nothing
    end
    return nothing
end

# The contribution of a solid phase against the running medium: from its
# Hill kernel for an ellipsoid, from the bulk and shear ALV recurrences of the
# whole composite sphere for a layered one, which has no Hill kernel.
_diff_alv_solid_contribution(r, ::LayeredSphere, C_curr, C_op, J_long, J_shear, times) =
    property_contribution_alv_at(r.geom, C_curr, times)
# An ellipsoid: its dilute contribution in the classes of its operators.
_diff_alv_solid_contribution(r, geom, C_curr, C_op, J_long, J_shear, times) =
    (r.C_r - C_op) * _dilute_in_classes(r.C_r, geom, C_op, J_long, J_shear)

# The isotropic operator of a full matrix the running medium is known to be.
_iso_operator(M::AbstractMatrix, grid, ::Val{4}) = VolterraOperator(_ISO4, iso_params_from_blocks(M), grid)
_iso_operator(M::AbstractMatrix, grid, ::Val{2}) = VolterraOperator(_ISO2, (iso_order2_params_from_blocks(M),), grid)

# Adds `weight` times a stiffness contribution to the right-hand side, mapped to
# its compliance counterpart −J̃ ∘ Ñ ∘ J̃ in the dual form.
function _diff_alv_add!(Δ, contrib::AbstractMatrix, weight, dual::Bool, J_curr, grid)
    term = dual ? -_alv_prod(J_curr, _alv_prod(contrib, J_curr)) : contrib
    @. Δ += weight * term
    return nothing
end
# Stored by blocks: computed in the classes, added into the full derivative in
# place. The setup keeps every term isotropic (`_alv_diff_keeps_iso`); the
# conversion checks it for an operator stored in a wider class.
function _diff_alv_add!(Δ, contrib::VolterraOperator, weight, dual::Bool, J_curr, grid)
    term = dual ? (J = _iso_operator(J_curr, grid, Val(_order(contrib.class))); -(J * contrib * J)) : contrib
    _add_iso!(Δ, weight, _as_iso_estimate(term))
    return nothing
end
_add_iso!(Δ, w, R::VolterraOperator{<:TensISO{4, 3}}) = _add_iso_blocks!(Δ, w, R.blocks...)
_add_iso!(Δ, w, R::VolterraOperator{<:TensISO{2, 3}}) = _add_iso_order2_blocks!(Δ, w, R.blocks[1])

# ── Trajectory path resolution for ALV — share the elastic
#    `_resolve_paths` (which now returns callables, not vectors) ──────────────
function _resolve_paths_alv(
        trajectory::Schemes.DifferentialTrajectory,
        rve::RVE, nsteps::Int, matrix::Symbol
    )
    return Schemes._resolve_paths(trajectory, rve, nsteps, matrix)
end

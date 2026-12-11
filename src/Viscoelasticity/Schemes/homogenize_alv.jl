# =============================================================================
#  homogenize_alv.jl — public dispatcher routing ViscoLaw properties
#  through the ALV homogenization pipeline.
#
#  Usage : `homogenize_alv(rve, scheme, :C; times = T)`, with `T` a
#  `Vector{<:Real}` of monotonically increasing time points.
#
#  Note there is **no** auto-routing: `homogenize` does not inspect the phase
#  properties and dispatch here on finding a `ViscoLaw`.  The entry point is
#  explicit, deliberately — `has_visco_property` below is a helper for user
#  code and for the guards, not a dispatch hook.  The Laplace-Carson route is
#  equally explicit, through `homogenize_lc`.
# =============================================================================

"""
    has_visco_property(cell, prop::Symbol = :C) -> Bool

Return `true` if any member (phase or layer) of `cell` carries a
[`ViscoLaw`](@ref) under the key `prop`.

Reads through the **raw** accessor `cell_container_property`: this is a type
inspection, and going through the resolving accessor would run a whole inner
homogenization on every declaratively nested cell just to look at a type. A
nested cell is instead recursed into, so a `ViscoLaw` buried one scale down
is still reported.
"""
function has_visco_property(cell::MFH_Core.AbstractHomogenizationCell, prop::Symbol = :C)
    for name in MFH_Core.cell_member_names(cell)
        MFH_Core.cell_has_property(cell, name, prop) || continue
        _is_visco_value(MFH_Core.cell_container_property(cell, name, prop), prop) && return true
    end
    return false
end

_is_visco_value(::AbstractViscoLaw, ::Symbol) = true
_is_visco_value(::VolterraOperator, ::Symbol) = true
_is_visco_value(v, ::Symbol) = false
_is_visco_value(h::MFH_Core.Homogenized, key::Symbol) =
    has_visco_property(h.cell, h.property === nothing ? key : h.property)

"""
    _trapezoidal_relaxation(law::AbstractViscoLaw, times, B) -> Matrix

Build the discrete relaxation block matrix from a `ViscoLaw`, regardless
of whether the law is in `:relaxation` or `:creep` mode.  When the law
is `:creep`, the trapezoidal compliance matrix is inverted (block forward
substitution at `block_size = B`) to obtain the corresponding relaxation
matrix — the convention every ALV scheme assumes internally.

`B` is the block size (`6` for order-4 4-tensor / Mandel, `3` for
order-2 vector-tensor).
"""
function _trapezoidal_relaxation(
        law::AbstractViscoLaw,
        times::AbstractVector{<:Real}, B::Int
    )
    M = trapezoidal_matrix(law, times)
    if visco_mode(law) === :creep
        return volterra_inverse(M; block_size = B)
    end
    return M
end

# An operator given directly — the result of the scale below — is already the relaxation
# operator on the grid: a plain matrix has its size checked, a `VolterraOperator` its grid,
# and it is materialized for the dense scheme formulas.
_trapezoidal_relaxation(R::AbstractMatrix, times::AbstractVector{<:Real}, B::Int) = _check_operator(R, times, B)
# An elastic tensor, written out on the grid: the tensor on the block diagonal.
_trapezoidal_relaxation(C::TensND.AbstractTens, times::AbstractVector{<:Real}, B::Int) =
    _check_operator(Matrix(VolterraOperator(C, times)), times, B)
_trapezoidal_relaxation(C::TensND.AbstractTens{2}, times::AbstractVector{<:Real}, B::Int) =
    _check_operator(Matrix(VolterraOperator(C, times)), times, B)
function _trapezoidal_relaxation(R::VolterraOperator, times::AbstractVector{<:Real}, B::Int)
    _same_grid(R.grid, TimeGrid(times), "homogenize_alv")
    return _check_operator(Matrix(R), times, B)
end

function _check_operator(R::AbstractMatrix, times::AbstractVector{<:Real}, B::Int)
    n = length(times)
    size(R) == (B * n, B * n) || throw(
        DimensionMismatch(
            "an ALV operator for $n instants and blocks of size $B is $(B * n)×$(B * n); " *
                "this one is $(size(R, 1))×$(size(R, 2)): was it computed on another time grid?"
        )
    )
    return R
end

# The order of a property, 4 or 2, from a law's sample or an operator's size.
_alv_order_int(x, times) = _val_int(_alv_order(x, times))
_val_int(::Val{N}) where {N} = N

"""
    _alv_property_order(law::AbstractViscoLaw, t) -> Int

Inspect the sample returned by `visco_eval(law, t, t)` and report the
tensor order (`2` for vector-tensor / ``3\\times 3``, `4` for 4-tensor / ``6\\times 6``
Mandel).  Used by [`homogenize_alv`](@ref) to dispatch between the
order-4 (stiffness / relaxation) and order-2 (conductivity / creep
admittance) calculations.
"""
_alv_property_order(law::AbstractViscoLaw, t::Real) = _alv_sample_order(visco_eval(law, t, t))

_alv_sample_order(::TensND.AbstractTens{2}) = 2
_alv_sample_order(::TensND.AbstractTens{4}) = 4
# A plain array tells its order by its size only, a run-time value.
function _alv_sample_order(sample::AbstractMatrix)
    size(sample) == (3, 3) && return 2
    size(sample) == (6, 6) && return 4
    return _alv_order_error(sample)
end
_alv_sample_order(sample) = _alv_order_error(sample)
_alv_order_error(sample) = throw(
    ArgumentError("homogenize_alv: cannot infer ALV order from sample of type $(typeof(sample))")
)

"""
    homogenize_alv(rve, scheme, prop::Symbol; times = nothing) -> VolterraOperator

The effective relaxation operator of `rve` in aging linear viscoelasticity, on the time grid
`times` (a vector of instants or a [`TimeGrid`](@ref)): the operator that maps a strain
history on the grid to the stress history, or a temperature gradient to a flux in
conduction. `times` may be left out when a phase property is a [`VolterraOperator`](@ref):
its grid is then the grid of the computation.

**Phase properties.** The property `prop` of a phase may be

  * a law — a [`ViscoLaw`](@ref) or any [`AbstractViscoLaw`](@ref), in relaxation or creep form,
    or an elastic tensor, which is a law constant in time;
  * an operator on the same grid, as one scale hands it to the next (the result of another
    `homogenize_alv`): a [`VolterraOperator`](@ref), or the plain ``6n\\times 6n``
    (``3n\\times 3n`` in conduction) matrix of one;
  * a [`Homogenized`](@ref) cell, homogenized here on the same grid and memoized for the whole
    call, as in elasticity.

**Result.** A [`VolterraOperator`](@ref) on the grid, stored in the cheapest symmetry class
that holds it — isotropic, the class of a phase property (transversely isotropic about its
axis, orthotropic in its frame, …), transversely isotropic about ``\\underline{e}_3``,
orthotropic in the canonical frame — and dense otherwise. It is an `AbstractMatrix` that
multiplies and inverts like the full matrix, which `Matrix(R)` writes out, and computes as
the elastic tensors do (`⊡`, `inv`, `+`); see
[Aging viscoelastic operators and histories](@ref man-volterra-operators).

The ALV calculation builds the discrete block matrices of every phase, computes the ALV Hill
kernel and dilute concentration tensors, and dispatches on `scheme` to the corresponding
`_alv` scheme function.

The function dispatches on the **order of the matrix property** (read
once from the matrix `ViscoLaw` sample type):
  * order-4 (4-tensor / ``6\\times 6`` Mandel kernel) → returns ``6n\\times 6n``
    relaxation matrix following the standard Hill-kernel +
    dilute-concentration calculation.
  * order-2 (2-tensor / ``3\\times 3`` kernel; conductivity / diffusion /
    permittivity) → returns ``3n\\times 3n`` matrix via the order-2 ALV
    calculation (`hill_kernel_order2`, time-space decoupling).

Supports three inclusion-geometry families, in both orders:
  * Single-shape ellipsoidal (`Ellipsoid`, `Spheroid`): the standard
    Hill-kernel + dilute-concentration calculation.
  * `LayeredSphere`: the ALV recurrences feed its concentration and
    contribution directly — no Hill kernel is needed. At order 4 these are
    [`gradient_gradient_concentration_alv`](@ref) and [`property_contribution_alv`](@ref)
    (bulk and shear recurrences, [`bulk_concentration_alv`](@ref),
    [`shear_concentration_alv`](@ref)); at order 2,
    [`gradient_gradient_concentration_alv`](@ref) and [`property_contribution_alv`](@ref).
    The phase property is ignored (the layers carry their own kernels); pass
    any `ViscoLaw` (e.g. `heaviside_law(C_0)`) as a placeholder.
  * [`LayeredCylinder`](@ref) of axis ``\\underline{e}_3``: its radial problems feed its
    concentration and contribution in the same way, the phase property being a
    placeholder too. Its contribution is transversely isotropic about
    ``\\underline{e}_3``.

**Cells of the plane.** When the properties are tensors of the plane (a
`TensISO{2}(α, β)` in plane strain, a law returning them, an operator of the
plane), the cell is two-dimensional, of disks and ellipses (`Circle(r)`,
`Ellipsoid(a, b)`), segments (`RibbonCrack(b; angle)`) and concentric rings
([`LayeredCylinder`](@ref) of tensors of the plane), as in elasticity. `Voigt`,
`Reuss`, `Dilute`, `DiluteDual`, `MoriTanaka`, `Maxwell`, `PonteCastanedaWillis` and
`SelfConsistent` (its Picard iteration, without rings) are available, in elasticity;
`IsoSymmetrize` averages over the orientations of the plane. The operator of the
plane of an aging material, in plane strain or in plane stress, is that of
[`plane_strain_stiffness`](@ref TensND.plane_strain_stiffness) or [`plane_stress_stiffness`](@ref TensND.plane_stress_stiffness) applied to
its operator of space.

`symmetrize` is honored in both orders, with the projector of the matching
tensor order (``6\\times 6`` Mandel blocks for order 4, 2-tensor blocks for order 2 —
see [`_maybe_symmetrize_alv`](@ref) and [`_maybe_symmetrize_alv2`](@ref)).
`Voigt` and `Reuss` average the phase relaxation matrices (Voigt) or their
Volterra inverses (Reuss) directly, each over its orientation distribution
`symmetrize`; the geometry does not enter them.

!!! note "Schemes on the running estimate"
    `Voigt`, `Reuss`, `Dilute`, `DiluteDual`, `MoriTanaka`, `Maxwell` and `PCW`
    evaluate the ALV Hill kernel against the fixed matrix; `SelfConsistent`,
    `AsymmetricSelfConsistent` and `DifferentialScheme` against their *running*
    estimate, which is kept in the class its phases allow. It is **isotropic** when
    every phase keeps it so (spheres of isotropic behavior, layered spheres, phases
    averaged with `symmetrize = :iso`, which is what randomly oriented inclusions and
    cracks mean physically): the Hill kernel is then the closed form, time and space
    decoupled. It is **transversely isotropic** about an axis ``\\underline{n}``
    when the matrix and every phase are invariant about ``\\underline{n}`` (spheres,
    spheroids and circular cylinders of axis ``\\underline{n}``, behaviors isotropic
    or transversely isotropic about it): the kernel is a quadrature over the polar
    angle. It is **dense** otherwise (a triaxial ellipsoid, misaligned phases, an
    orthotropic phase): the kernel is a quadrature over the half sphere of the
    directions, at every iteration, which costs thousands of Volterra inverses.

    Crack families and layered inclusions are computed against an isotropic running
    estimate only: a crack family needs `symmetrize = :iso`, a `LayeredCylinder`
    among phases with a Hill kernel too, and a cell whose other phases take the
    estimate out of the isotropic class raises an `ArgumentError` naming the phase.
    The Newton solver (`algorithm = NewtonDefault()`), whose unknowns are the blocks
    of an isotropic estimate, refuses such a cell as well.

    One cell needs no Hill kernel: when **every** phase, the host included, is a
    `LayeredCylinder` of axis ``\\underline{e}_3`` without orientation average, the
    three schemes run on an estimate transversely isotropic about
    ``\\underline{e}_3``. The moduli are then those of the layers:
    `SelfConsistent` treats every phase alike, `AsymmetricSelfConsistent` and
    `DifferentialScheme` take the kernel of the matrix from the only layer of the
    host (a one-layer cylinder with a perfect interface), and the iteration is the
    Picard one (`AndersonDefault()`).
"""
function homogenize_alv(
        rve::RVE, scheme::HomogenizationScheme,
        prop::Symbol; times = nothing, kw...
    )
    grid = _alv_grid(rve, prop, times)
    t = grid.times
    R = MFH_Core._with_nested_cache() do
        MFH_Core._with_alv_grid(() -> _homogenize_alv_rve(rve, scheme, prop; times = t, kw...), t)
    end
    return _compact(_result_operator(R, grid), _candidate_classes(rve, prop, t))
end

_result_operator(R::VolterraOperator, grid) = R
_result_operator(R::AbstractMatrix, grid) = VolterraOperator(R, grid)

# The reference of the closed-form schemes: stored by blocks when the pipeline has it so.
_reference(C_0, kw) = get(kw, :C_0_op, C_0)

# A phase property as the relaxation operator on the grid, in the class of its values.
# The law an operator keeps is dropped: the phases then share one operator type.
_relaxation_operator(law::AbstractViscoLaw, grid::TimeGrid) =
    _as_relaxation(_without_law(VolterraOperator(law, grid)), visco_mode(law))
_relaxation_operator(R::VolterraOperator, grid::TimeGrid) = (_same_grid(R.grid, grid, "homogenize_alv"); _without_law(R))
# An elastic tensor (a conductivity at order 2): the constant kernel C H(t - t′), block
# diagonal, in the class of C. More specific than a matrix: a second-order tensor is one.
_relaxation_operator(C::TensND.AbstractTens, grid::TimeGrid) = VolterraOperator(C, grid)
_relaxation_operator(C::TensND.AbstractTens{2}, grid::TimeGrid) = VolterraOperator(C, grid)
# A plain matrix of an operator, 6n × 6n at order 4 or 3n × 3n at order 2 (the result of
# an aging laminate, say): its block size is read on its size, and it is stored in the
# cheapest canonical class that holds it.
_relaxation_operator(M::AbstractMatrix, grid::TimeGrid) =
    _compact(
    VolterraOperator(_check_operator(M, grid.times, _operator_block_size(M, grid)), grid),
    (_ISO4, _ISO2, _TI4_E3, _TI2_E3, _ORTHO4_CANON, _ORTHO2_CANON)
)
_operator_block_size(M::AbstractMatrix, grid::TimeGrid) = size(M, 1) == 3 * length(grid.times) ? 3 : 6
# A creep law is turned into the relaxation operator the schemes assume (a run-time mode).
_as_relaxation(R, mode::Symbol) = mode === :creep ? inv(R) : R

# Aging viscoelasticity covers an RVE, with its schemes, and a Laminate, with `Laminated`,
# `Voigt` or `Reuss` (more specific methods); any other cell or scheme is refused by name,
# directly or nested as a `Homogenized` phase. The N-body schemes of a `ParticleAssembly`
# have no aging viscoelastic counterpart.
homogenize_alv(cell::MFH_Core.AbstractHomogenizationCell, scheme::HomogenizationScheme, prop::Symbol; kw...) =
    throw(
    ArgumentError(
        "homogenize_alv: no aging viscoelastic homogenization of a $(nameof(typeof(cell))) " *
            "by $(nameof(typeof(scheme))). It is available for an RVE with its schemes, and for a " *
            "Laminate with Laminated, Voigt or Reuss; the N-body schemes of a ParticleAssembly " *
            "(ClusterModel, EquivalentInclusion) have no aging viscoelastic counterpart. An elastic " *
            "cell can be homogenized first (`homogenize`) and its tensor given as the property."
    )
)

# A nested cell met inside an aging viscoelastic homogenization, on its grid.
MFH_Core._resolve_alv(cell, scheme, prop::Symbol, times; kw...) = homogenize_alv(cell, scheme, prop; times, kw...)

# The grid of a computation: given, or that of the operators among the phase properties.
_alv_grid(rve, prop, times) = TimeGrid(times)
function _alv_grid(rve, prop, ::Nothing)
    grids = [g for g in map(_grid_of, _raw_properties(rve, prop)) if g !== nothing]
    isempty(grids) && throw(
        ArgumentError("homogenize_alv: no time grid; give `times`, or a phase property that is a VolterraOperator")
    )
    for g in grids
        _same_grid(first(grids), g, "homogenize_alv")
    end
    return first(grids)
end

_grid_of(R::VolterraOperator) = R.grid
_grid_of(v) = nothing

# The property values of the members, as stored (a nested cell is not resolved here).
_raw_properties(cell, prop) = [
    MFH_Core.cell_container_property(cell, name, prop)
        for name in MFH_Core.cell_member_names(cell) if MFH_Core.cell_has_property(cell, name, prop)
]

# The classes a result is tried in, cheapest first: isotropic, those of the phase
# properties (a law's value, an operator's class), transversely isotropic about
# the axis of each layered cylinder of the cell and about e₃, orthotropic in the
# canonical frame, then transversely isotropic about the axis of each spheroid or
# circular cylinder: a scheme that integrates a full matrix (the differential one)
# returns the estimate of spheroids of a tilted axis in its class.
function _candidate_classes(rve, prop, times)
    ℬ = TensND.CanonicalBasis{3, Float64}()
    phase = Any[c for c in (_property_class(v, times) for v in _raw_properties(rve, prop)) if c isa _StructuredClass]
    axes = Any[
        c for g in _cell_geometries(rve) for c in _axis_classes(g)
    ]
    return Any[
        _ISO4, _ISO2, _ISO4_PLANE, _ISO2_PLANE, phase..., axes...,
        TensTI{4}(1.0, 1.0, 0.0, 1.0, 1.0, (0.0, 0.0, 1.0)), TensTI{2}(1.0, 1.0, (0.0, 0.0, 1.0)),
        TensOrtho{4, 3, Float64}(ntuple(_ -> 1.0, 9), ℬ), TensOrtho{2, 3, Float64}((1.0, 1.0, 1.0), ℬ),
        (c for g in _cell_geometries(rve) for c in _revolution_classes(_shape_axis(g)))...,
    ]
end
# The geometries of the phases of a cell (none for a cell without phases).
_cell_geometries(rve::RVE) = (rve.phases[name].geometry for name in rve.phase_names)
_cell_geometries(cell) = ()
# The transversely isotropic classes about the axis of a layered cylinder.
_axis_classes(g::LayeredCylinder) = (
    TensTI{4}(1.0, 1.0, 0.0, 1.0, 1.0, g.axis), TensTI{2}(1.0, 1.0, g.axis),
)
_axis_classes(g) = ()
# The transversely isotropic classes about the axis of a shape of revolution.
_revolution_classes(::Nothing) = ()
_revolution_classes(n) = (_ti_class(Val(4), n), _ti_class(Val(2), n))
_property_class(law::AbstractViscoLaw, times) = _class_of(visco_eval(law, first(times), first(times)))
_property_class(R::VolterraOperator, times) = R.class
_property_class(C::TensND.AbstractTens, times) = _class_of(C)
_property_class(v, times) = nothing

function _homogenize_alv_rve(
        rve::RVE, scheme::HomogenizationScheme,
        prop::Symbol; times::AbstractVector{<:Real}, kw...
    )
    # A cell of coaxial layered cylinders under a scheme on its running estimate:
    # no Hill kernel, an estimate transversely isotropic about their axis.
    _check_layered_host_alv(rve, scheme, prop, times)
    _alv_all_cylinders(scheme, rve) && return _homogenize_alv_cylinders(rve, scheme, prop; times, kw...)
    # 1. Matrix kernel.  `homogenize_alv` does not go through `homogenize`, so
    #    it resolves the scheme's reference medium itself.
    m = matrix_name(scheme, rve)
    C_M_law = phase_property(rve, m, prop)
    C_M_law isa ALVProperty ||
        throw(ArgumentError("homogenize_alv: matrix property $prop is neither a viscoelastic law, a relaxation operator nor an elastic tensor"))

    # Dispatch on the property order (2 vs 4) inferred from the sample.
    order = _alv_order_int(C_M_law, times)
    _alv_check_plane(scheme, Val(order), _property_class(C_M_law, times))
    if order == 2
        return _homogenize_alv_order2(
            rve, scheme, prop;
            times = times, kw...
        )
    end

    # The reference as an operator stored by the blocks of its class, and written
    # out for the formulas that compute on full matrices (cracks).
    C_0_op = _relaxation_operator(C_M_law, TimeGrid(times))
    C_0 = Matrix(C_0_op)
    f_M = volume_fraction(rve, m)

    # 2. Loop on inclusions, separating SOLIDS (`VolumeFraction`) from
    #    CRACKS (`CrackDensity`).  Cracks contribute ΔC̃_crack to the
    #    numerator of the schemes (no volume → no denominator effect).
    incl_names = inclusion_phase_names(rve, m)
    # Allow `fractions` to carry whatever element type the RVE amounts
    # store — typically `Float64` but also `ForwardDiff.Dual` for autodiff
    # sensitivities via `set_param(rve, AmountParameter(...), Dual(...))`.
    T_amount = isempty(incl_names) ? Float64 :
        promote_type((typeof(amount_value(rve.amounts[n])) for n in incl_names)...)
    fractions = T_amount[]
    # Eltype-generic containers : per-phase matrices may carry a wider
    # element type than the matrix kernel (e.g. `ForwardDiff.Dual` geometry
    # parameters flowing through `tens_UA`/`tens_VA`).
    # Operators stored by blocks (`VolterraOperator`) or full matrices.
    contribs = AbstractMatrix[]
    A_duts = AbstractMatrix[]
    C_phases = AbstractMatrix[C_0_op]
    # The orientation average of each entry of `C_phases`, for the bounds.
    phase_syms = AbstractSymmetrize[phase_symmetrize(rve, m)]
    H_phases = AbstractMatrix[]   # per-phase Hill kernels (for Maxwell distribution)
    # crack_data tuple: (geom, density, sym, H_iso_full).  `H_iso_full` is
    # the iso-projected size-independent compliance contribution H̃ scaled
    # by the Budiansky concentration factor (`4π/3` for 3D penny / elliptic,
    # `π` for 2D ribbon).  Used by the ECHOES-form MT / Maxwell / PCW
    # multiplicative formula `C_eff = C_M · (I + Σ ε_c·(4π/3)·H_iso_c·C_M)^{-1}`.
    crack_data = Tuple{Any, Any, AbstractSymmetrize, AbstractMatrix}[]
    # Cracks-against-C_M sums (stiffness, and compliance for Reuss/DiluteDual),
    # added rather than accumulated in place so that a dual crack density
    # promotes them.
    ΔC_cracks_M = zero(C_0_op)
    ΔJ_cracks_M = zero(C_0_op)

    for name in incl_names
        ph = rve.phases[name]
        a = rve.amounts[name]
        sym = phase_symmetrize(rve, name)
        if _is_crack_family(a)
            geom = ph.geometry
            geom isa MFH_Core.AbstractCrack ||
                throw(ArgumentError("homogenize_alv: phase $name has CrackDensity but geometry $(typeof(geom)) is not a crack"))
            ε = a.value
            # Optional interface-stiffness laws (`:Rn` normal, `:Rt` tangential).
            Rn_law = get(ph.properties, :Rn, nothing)
            Rt_law = get(ph.properties, :Rt, nothing)
            # Compliance + stiffness contributions, with optional
            # interface-stiffness correction
            # `B̃_eff = B̃ ∘ (𝟙 + b·K ∘ B̃)^{-vol}`.
            # Stored in the cheapest class that holds it (transversely isotropic
            # about the normal of a penny crack along e₃), as every crack
            # quantity below.
            H̃ = _as_class_operator(
                inverse_property_contribution_alv(geom, C_M_law, times; Rn = Rn_law, Rt = Rt_law),
                C_0_op.grid, _algebra_candidates((C_0_op,))
            )
            # Iso-projected, Budiansky-scaled H̃ for the ECHOES-form MT
            # denominator (cf. ECHOES `compute_visco_strain_Stress`).  The
            # `delta_inverse_property_alv` factor (4π/3 elliptic, π ribbon)
            # absorbs the Budiansky-O'Connell density convention.
            H̃_full = _maybe_symmetrize_alv(
                delta_inverse_property_alv(geom, H̃, ε),
                sym
            )
            push!(crack_data, (geom, ε, sym, H̃_full))
            Ñ = -(C_0_op * H̃ * C_0_op)
            ΔC = delta_property_alv(geom, Ñ, ε)
            ΔC = _maybe_symmetrize_alv(ΔC, sym)
            ΔC_cracks_M = ΔC_cracks_M + ΔC
            ΔJ = delta_inverse_property_alv(geom, H̃, ε)
            ΔJ = _maybe_symmetrize_alv(ΔJ, sym)
            ΔJ_cracks_M = ΔJ_cracks_M + ΔJ
        else
            C_r_law = phase_property(rve, name, prop)
            C_r, A_dut, N_dut, P_r = _inclusion_alv_quantities(
                ph.geometry, scheme, C_r_law, C_M_law, C_0_op, times
            )
            A_dut = _maybe_symmetrize_alv(A_dut, sym)
            N_dut = _maybe_symmetrize_alv(N_dut, sym)
            push!(C_phases, C_r)
            push!(phase_syms, sym)
            push!(A_duts, A_dut)
            push!(contribs, N_dut)
            push!(H_phases, P_r)
            push!(fractions, _amount_value(rve, name))
        end
    end

    return _homogenize_alv_dispatch(
        rve, scheme, prop, times,
        C_0, C_phases, A_duts, contribs,
        H_phases, fractions, f_M, m;
        phase_syms = phase_syms,
        crack_data = crack_data,
        ΔC_cracks_M = ΔC_cracks_M,
        ΔJ_cracks_M = ΔJ_cracks_M,
        C_0_op = C_0_op,
        kw...
    )
end

# A cell of the plane runs the schemes written on operators stored by blocks; those
# written on full matrices of space (the differential scheme, the asymmetric
# self-consistent one, the Newton solver of the self-consistent one) and
# conduction are refused rather than read the blocks of the plane as those of space.
_alv_check_plane(scheme, order, class) = nothing
_alv_check_plane(scheme, ::Val{2}, ::_PlaneClass) = _alv_plane_error("conduction (an order-2 property)")
_alv_check_plane(scheme::Union{DifferentialScheme, AsymmetricSelfConsistent}, ::Val{4}, ::_PlaneClass) =
    _alv_plane_error(string(nameof(typeof(scheme))))
_alv_check_plane(scheme::SelfConsistent, ::Val{4}, ::_PlaneClass) = _alv_check_plane_sc(scheme.algorithm)
_alv_check_plane_sc(::AndersonDefault) = nothing
_alv_check_plane_sc(algorithm) = _alv_plane_error("SelfConsistent(algorithm = $(algorithm))")
_alv_plane_error(what) = throw(
    ArgumentError(
        "homogenize_alv: $what is not available for a two-dimensional cell in aging " *
            "viscoelasticity; Voigt, Reuss, Dilute, DiluteDual, MoriTanaka, Maxwell, " *
            "PonteCastanedaWillis and SelfConsistent (Picard iteration) are"
    )
)

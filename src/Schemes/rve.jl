# =============================================================================
#  rve.jl — Representative Volume Element (RVE) data model.
#
#  An `RVE` aggregates a *matrix* phase with one or more *inclusion* phases,
#  storing for each phase its geometry (an `AbstractInclusion`), its material
#  properties (a `Symbol => AbstractTens` map: `:C` for stiffness, `:K` for
#  conductivity, …) and an *amount* — a `VolumeFraction` for ellipsoidal
#  inclusions, a `CrackDensity` for cracks.  Volume fractions are stored
#  **at the RVE level**, not on the inclusions: a single inclusion is still
#  usable for concentration-tensor calculations (`hill_tensor`,
#  `gradient_gradient_concentration`, …) without any fraction-related machinery.
#
#  The matrix amount is implicit (`f_matrix = 1 - Σ f_inc`) and crack
#  densities are excluded from that sum (their volume contribution → 0
#  in the penny limit).
#
#  PCW / Maxwell additionally need a *distribution shape* describing the
#  outer envelope of the phase distribution; this is stored in the
#  `distribution_shape` field through an `AbstractDistributionShape`
#  hierarchy that allows future extension to pairwise distributions
#  of [willis1982](@citet) without breaking the public API.
# =============================================================================

# =============================================================================
#  Phase: geometry + material properties
# =============================================================================

"""
    Phase(geometry::AbstractInclusion, properties::Dict{Symbol,<:AbstractTens})

A single phase of a [`RVE`](@ref): one inclusion *geometry* (ellipsoid,
crack, …) together with one or several material *property tensors*
indexed by symbol (`:C` for stiffness, `:K` for conductivity, …).

The geometry is field-typed `AbstractInclusion` (rather than parametric
`Phase{I}`) so that a heterogeneous RVE mixing ellipsoids and cracks can
be stored in a single `Dict{Symbol,Phase}` without losing information at
construction time. Specialization happens at the dispatch site
(`hill_tensor(phase.geometry, …)`, `cod_tensor(phase.geometry, …)`).
"""
mutable struct Phase
    geometry::AbstractInclusion
    properties::Dict{Symbol, Any}
end

Phase(geometry::AbstractInclusion, properties::AbstractDict) =
    Phase(geometry, Dict{Symbol, Any}(properties))

# =============================================================================
#  RVE: ordered collection of phases + fraction closure + distribution shape
# =============================================================================

"""
    RVE{T<:Number, S<:Union{Nothing,AbstractDistributionShape}}

Multi-phase representative volume element — a **description of a
microstructure** only. No phase is singled out: which one, if any,
plays the reference medium of a homogenization scheme is stated on that scheme
(see [`matrix_name`](@ref)), because the same RVE is a matrix/inclusion
composite under Mori-Tanaka and a matrix-free aggregate under the
self-consistent scheme.

Fields:

- `phase_names::Vector{Symbol}` — phases in declaration order.
- `phases::Dict{Symbol,Phase}` — geometry + properties of each phase.
- `amounts::Dict{Symbol,AbstractAmount}` — [`VolumeFraction`](@ref),
  [`CrackDensity`](@ref) or [`Remainder`](@ref) of each phase. Each entry
  keeps its own element type.
- `distribution_shape::S` — outer envelope used by Maxwell / PCW, wrapped in
  [`UniformDistribution`](@ref); `nothing` when the caller declared none, which
  is the default. Only those two schemes read it, the way only some schemes
  read a phase's geometry — but unlike a geometry it has no harmless default,
  so they raise rather than assume one (see [`distribution_shape`](@ref)).
- `closure` — the [`AbstractFractionClosure`](@ref) turning the declared
  fractions into the ones the schemes use; `nothing` until inferred.
- `rest_name` — the phase declared `fraction = :rest`, if any.
- `f_sum` — cached `Σ f`, maintained by [`add_phase!`](@ref) and by
  `set_amount!`. Do not write `amounts` directly: that would leave the cache
  stale.

`T` is the *declared* amount element type, i.e. a **floor for
promotion**, not a constraint: it seeds `zero`/`one` for an RVE whose
amounts are all narrower (an `Int` fraction still yields a `Float64`
matrix fraction under the default `T = Float64`), and any amount handed
to [`add_phase!`](@ref) that is *wider* than `T` is stored as such
rather than converted down. Amounts, moduli and geometries therefore
each carry their own element type, promoted only where the values meet:

```julia
rve = RVE()                                          # nothing to declare
add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C_complex); fraction = :rest)    # complex moduli
add_phase!(rve, :I, Ellipsoid(1.0), Dict(:C => C_complex);
           fraction = 0.3)                             # real fraction
add_phase!(rve, :J, Ellipsoid(1.0), Dict(:C => C1);
           fraction = dual_x)                          # Dual fraction
```

`eltype(rve)` reports the *effective* element type (the promotion of the
floor with every stored amount); `eltype(RVE{T,S})` reports the declared
floor `T`.

Construction is two-step:

```julia
rve = RVE(; distribution_shape = nothing)   # or RVE{ComplexF64}()
add_phase!(rve, :M, ellipsoid_matrix, Dict(:C => C0); fraction = :rest)
add_phase!(rve, :I1, ellipsoid_inc, Dict(:C => C1); fraction = 0.2)
add_phase!(rve, :CRACK, penny_crack, Dict(:C => C0); density = 0.05)
```

See also [`add_phase!`](@ref), [`volume_fraction`](@ref),
[`AbstractFractionClosure`](@ref), [`validate_rve`](@ref).
"""
mutable struct RVE{T <: Number, S <: Union{Nothing, AbstractDistributionShape}} <:
    AbstractHomogenizationCell
    phase_names::Vector{Symbol}
    phases::Dict{Symbol, Phase}
    amounts::Dict{Symbol, AbstractAmount}
    symmetrize::Dict{Symbol, AbstractSymmetrize}
    distribution_shape::S
    # `nothing` means "not yet decided": the policy is inferred at declaration
    # time (see `AbstractFractionClosure`) and frozen from then on.
    closure::Union{Nothing, AbstractFractionClosure}
    # Derived index, not a role: the single phase carrying a `Remainder`, if
    # any. Kept so the invariant "at most one" is O(1) to enforce and so the
    # hot accessors need no dict scan.
    rest_name::Union{Nothing, Symbol}
    # Cached `Σ f` over the amounts that take part in the unit sum.
    # Heterogeneous amounts make the sum's element type a runtime property, so
    # recomputing it per call costs three boxed temporaries — measurable on the
    # sub-µs schemes, which read it once per `homogenize`. `add_phase!` (the
    # only writer of `amounts` on a live RVE) refreshes it with the very same
    # loop, so the arithmetic and the dict iteration order are unchanged.
    #
    # It stores Σ, not `1 - Σ`: `ComplementFraction` wants `1 - Σ`, `Rescale`
    # and `Strict` want Σ, and `one(f_sum) - f_sum` reproduces the historical
    # value bit for bit — the unit is taken from the accumulator, so a symbolic
    # RVE still yields `1 - f` and not `1.0 - f`.
    f_sum::Any
end

"""
    RVE(; T = Float64, distribution_shape = nothing, closure = nothing)
    RVE{T}(; distribution_shape = nothing, closure = nothing)

Construct an empty RVE, then declare every phase with [`add_phase!`](@ref) —
including the one taking up the volume complement, `fraction = :rest`:

```julia
rve = RVE()
add_phase!(rve, :cem, Ellipsoid(1.0), Dict(:C => C_cem); fraction = :rest)
add_phase!(rve, :agg, Ellipsoid(1.0), Dict(:C => C_agg); fraction = 0.4)

homogenize(rve, MoriTanaka(:cem), :C)   # :cem is the reference medium
homogenize(rve, SelfConsistent(), :C)   # no phase is
```

`closure` selects the [`AbstractFractionClosure`](@ref); left unset it is
inferred. The two constructor forms are strictly equivalent; both are
optional. `T` declares
the amount element-type *floor* (default `Float64`) and is only needed
to force a wider type on amounts that are themselves narrow — complex
moduli, `ForwardDiff.Dual` or symbolic amounts propagate on their own,
without declaration (see [`RVE`](@ref)).
"""
function RVE(;
        T::Type{<:Number} = Float64,
        distribution_shape = nothing,
        closure = nothing
    )
    ds = _to_distribution_shape(distribution_shape)
    return RVE{T, typeof(ds)}(
        Symbol[],
        Dict{Symbol, Phase}(),
        Dict{Symbol, AbstractAmount}(),
        Dict{Symbol, AbstractSymmetrize}(),
        ds,
        _to_closure(closure),
        nothing,
        zero(T),
    )
end

RVE{T}(; distribution_shape = nothing, closure = nothing) where {T <: Number} =
    RVE(; T = T, distribution_shape = distribution_shape, closure = closure)

function RVE{T, S}(
        ; distribution_shape = nothing, closure = nothing
    ) where {T <: Number, S <: Union{Nothing, AbstractDistributionShape}}
    rve = RVE(; T = T, distribution_shape = distribution_shape, closure = closure)
    rve isa RVE{T, S} || throw(
        ArgumentError(
            "distribution_shape yields $(typeof(rve.distribution_shape)), not the requested $S"
        )
    )
    return rve
end

"""
    _amount_promote(::Type{T}, v) -> Number

Store `v` as an amount value under the declared floor `T`: widened to
`promote_type(T, typeof(v))`, never narrowed down to `T`. This is what
lets a `Dual` or complex amount live in a plain `RVE()`.
"""
_amount_promote(::Type{T}, v::Number) where {T <: Number} =
    convert(promote_type(T, typeof(v)), v)
# Non-`Number` scalars (symbolic backends that do not subtype `Number`)
# are stored verbatim rather than rejected.
_amount_promote(::Type{<:Number}, v) = v

"""
    _to_amount(::Type{T}, fraction, density) -> AbstractAmount

Turn the `fraction=` / `density=` kwargs of [`add_phase!`](@ref) into a stored
amount. `fraction = :rest` (or `Remainder()`) declares the phase that takes up
whatever the others leave — see [`AbstractFractionClosure`](@ref).
"""
_to_amount(::Type{T}, ::Nothing, density) where {T <: Number} =
    CrackDensity(_amount_promote(T, density))
# Neither of the two methods below is more specific when both arguments are
# `nothing`, so that corner was an ambiguity. `add_phase!` rejects it earlier
# with the same message; this makes the corner well defined for any other caller
# rather than leaving it to dispatch.
_to_amount(::Type{<:Number}, ::Nothing, ::Nothing) = throw(
    ArgumentError("specify exactly one of `fraction=…` or `density=…`")
)
_to_amount(::Type{<:Number}, ::Remainder, ::Nothing) = Remainder()
function _to_amount(::Type{<:Number}, fraction::Symbol, ::Nothing)
    fraction === :rest && return Remainder()
    throw(
        ArgumentError(
            "unknown fraction Symbol :$(fraction); expected :rest, or a number"
        )
    )
end
_to_amount(::Type{T}, fraction, ::Nothing) where {T <: Number} =
    VolumeFraction(_amount_promote(T, fraction))

"""
    eltype(rve::RVE) -> Type

Effective amount element type: the promotion of the declared floor
`T` with the element type of every stored amount. Use
`eltype(typeof(rve))` for the declared floor alone.
"""
Base.eltype(rve::RVE{T}) where {T} =
    mapfoldl(eltype, promote_type, values(rve.amounts); init = T)

"""
    promote_rve(rve, ::Type{T}) -> RVE

Return a copy of `rve` whose declared floor is `T` and whose amounts are
all converted to `promote_type(T, ·)`. Rarely needed — amounts promote
themselves where they are consumed — but useful to force an element type
on an RVE built elsewhere.
"""
function promote_rve(rve::RVE, ::Type{T}) where {T <: Number}
    new_amounts = Dict{Symbol, AbstractAmount}()
    for (k, a) in rve.amounts
        new_amounts[k] = _promote_amount(a, promote_type(T, eltype(a)))
    end
    return _rebuild_rve(rve; amounts = new_amounts, T = T)
end

# A single method: the `rve::RVE{T}` identity overload is never selected over
# this one (`Type{RVE{T}}` is itself a `UnionAll` in `S`), so the no-op case is
# handled by an explicit guard rather than by dispatch.
Base.convert(::Type{RVE{T}}, rve::RVE) where {T <: Number} =
    eltype(typeof(rve)) === T ? rve : promote_rve(rve, T)

# =============================================================================
#  Mutators
# =============================================================================

# Register `name` as the phase absorbing the volume complement, enforcing the
# two invariants that make the closure well posed: at most one such phase, and
# not under a policy that leaves no complement to absorb.
function _claim_remainder!(rve::RVE, name::Symbol)
    rve.rest_name === nothing || throw(
        ArgumentError(
            "phase :$(rve.rest_name) already absorbs the volume complement, and an " *
                "RVE has at most one. Give :$(name) an explicit fraction, or build " *
                "the RVE with `closure = :rescale` to renormalize relative proportions."
        )
    )
    rve.closure isa RescaledFractions && throw(
        ArgumentError(
            "closure = RescaledFractions() rescales the declared fractions to unit " *
                "sum, so there is no complement for :$(name) to absorb; drop " *
                "`fraction = :rest`."
        )
    )
    rve.closure === nothing && (rve.closure = ComplementFraction())
    rve.rest_name = name
    return rve
end

"""
    add_phase!(rve, name::Symbol, geometry, properties::AbstractDict;
               fraction = nothing, density = nothing, symmetrize = nothing)

Register a phase with the given `geometry` and material `properties`.
Exactly one of `fraction` (for ellipsoidal inclusions and solid
inhomogeneities) or `density` (for cracks) must be supplied; `fraction`
produces a [`VolumeFraction`](@ref), `density` a [`CrackDensity`](@ref).
`fraction = :rest` makes the phase absorb the volume complement — at most
one phase per RVE, and not under `closure = RescaledFractions()`.

Both `fraction` and `density` are stored under the RVE's declared
element-type floor `T`: widened to `promote_type(T, typeof(value))`,
never narrowed. A complex, `ForwardDiff.Dual` or symbolic amount is
therefore accepted by a plain `RVE()`, and phases may carry amounts of
different element types.

The optional `symmetrize` kwarg declares an orientation-distribution
projection of this phase's concentration tensor : `:iso` (uniform spatial
distribution → isotropic projection), `:ti` (uniaxial uniform around
z-axis), `TISymmetrize(axis)` (around an arbitrary axis), or pass an
explicit [`AbstractSymmetrize`](@ref) instance. The default
[`NoSymmetrize`](@ref) keeps the inclusion's actual single-orientation
tensor.
"""
function add_phase!(
        rve::RVE{T}, name::Symbol, geometry::AbstractInclusion,
        properties::AbstractDict;
        fraction = nothing, density = nothing,
        symmetrize = nothing
    ) where {T}
    haskey(rve.phases, name) &&
        throw(ArgumentError("phase :$(name) is already registered"))
    (fraction === nothing) == (density === nothing) &&
        throw(ArgumentError("specify exactly one of `fraction=…` or `density=…`"))

    amount = _to_amount(T, fraction, density)
    amount isa Remainder && _claim_remainder!(rve, name)
    rve.phases[name] = Phase(geometry, properties)
    push!(rve.phase_names, name)
    rve.amounts[name] = amount
    rve.f_sum = _compute_fraction_sum(rve.amounts, T)
    sym = _to_symmetrize(symmetrize)
    if !(sym isa NoSymmetrize)
        rve.symmetrize[name] = sym
    end
    return rve
end

# =============================================================================
#  In-place updates of an already-registered phase
#
#  `set_param` is the sanctioned way to change an amount: it is a pure lens,
#  returns a NEW RVE, and that is precisely what makes ForwardDiff work through
#  it. The price is a fresh `Dict` of amounts, a fresh `Dict` of phases and a
#  copy of `phase_names` per call — irrelevant for a sensitivity study, wasteful
#  in a loop that re-evaluates the same RVE at every Gauss point of every Newton
#  iteration of every time step.
#
#  The two setters below are the mutating counterpart for that loop. They are
#  NOT a replacement for `set_param`: they bypass `promote_rve`, so they do not
#  widen the RVE's declared element-type floor, and a `Dual` stored this way
#  will propagate but was never promoted with the rest.
# =============================================================================

# The same kind of amount, carrying the value `v`.
_with_value(::VolumeFraction, v) = VolumeFraction(v)
_with_value(::CrackDensity, v) = CrackDensity(v)

# The `add_phase!` keyword that declares the amount `a` again, for a scheme that
# rebuilds an RVE phase by phase.
_amount_keyword(a::VolumeFraction) = (; fraction = amount_value(a))
_amount_keyword(a::CrackDensity) = (; density = amount_value(a))
_amount_keyword(::Remainder) = (; fraction = :rest)

"""
    set_amount!(rve::RVE, name::Symbol, value) -> RVE

Overwrite the amount of an already-registered phase **in place**, keeping its
kind ([`VolumeFraction`](@ref) or [`CrackDensity`](@ref)) and refreshing the
`f_matrix` cache when needed.

Intended for the inner loop of a Gauss-point constitutive law, where the same
RVE is re-evaluated thousands of times with a slightly different crack density
or porosity. Everywhere else — and always for anything differentiated — prefer
the immutable [`set_param`](@ref) lens.

Changing the *kind* of an amount is rejected: every scheme branches on
`a isa VolumeFraction`, so turning a crack density into a volume fraction
silently changes which formula the phase goes through. Register a different
phase instead.

```julia
set_amount!(rve, :CRACK, 0.12)     # new crack density
homogenize(rve, SelfConsistent())  # sees the new value
```

!!! note "Only volume fractions touch the cache"
    ``f_0 = 1 - \\sum_i f_i`` sums [`VolumeFraction`](@ref) entries only, so a
    [`CrackDensity`](@ref) write cannot stale it — cracks carry no volume. The
    cache is still recomputed for a volume-fraction write, with the same loop
    [`add_phase!`](@ref) uses, so the value stays bit-identical to what a fresh
    RVE would hold.

See also [`set_geometry!`](@ref), [`set_param`](@ref), [`add_phase!`](@ref).
"""
function set_amount!(rve::RVE{T}, name::Symbol, value) where {T}
    haskey(rve.amounts, name) ||
        throw(ArgumentError("no phase named :$(name) carries an amount in this RVE"))
    old = rve.amounts[name]
    old isa Remainder && throw(
        ArgumentError(
            "phase :$(name) takes up the volume complement and has no declared " *
                "amount to set; change an explicit fraction instead."
        )
    )
    new = _with_value(old, _amount_promote(T, value))
    rve.amounts[name] = new
    # Only a volume fraction can move the sum the closure is applied to.
    if _sums_to_unit(new)
        rve.f_sum = _compute_fraction_sum(rve.amounts, T)
    end
    return rve
end

"""
    set_geometry!(rve::RVE, name::Symbol, geometry::AbstractInclusion) -> RVE

Replace the geometry of an already-registered phase **in place**.

[`Phase`](@ref) is mutable and nothing on the RVE is cached from a geometry, so
this invalidates no state. As with [`set_amount!`](@ref), it is the loop-friendly
counterpart of the immutable [`set_param`](@ref) lens and bypasses element-type
promotion.
"""
function set_geometry!(rve::RVE, name::Symbol, geometry::AbstractInclusion)
    haskey(rve.phases, name) ||
        throw(ArgumentError("no phase named :$(name) in RVE"))
    rve.phases[name].geometry = geometry
    return rve
end

"""
    set_property!(rve::RVE, name::Symbol, key::Symbol, value) -> RVE

Set (or add) the property `key` of an already-registered phase **in place**.

The typical use is toggling a crack family between open and closed through its
`:K_interface` spring stiffness without rebuilding the RVE. Nothing is cached
from a property, so this invalidates no state.
"""
function set_property!(rve::RVE, name::Symbol, key::Symbol, value)
    haskey(rve.phases, name) ||
        throw(ArgumentError("no phase named :$(name) in RVE"))
    rve.phases[name].properties[key] = value
    return rve
end

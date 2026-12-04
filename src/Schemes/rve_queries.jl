# =============================================================================
#  rve_queries.jl: what is read from an `RVE`.
#
#  Accessors (phases, amounts, fractions, matrix), validation, the contract of
#  `AbstractHomogenizationCell` (declared in `Core/cells.jl`) and the display.
#  Included after `rve.jl`.
# =============================================================================

# =============================================================================
#  Accessors
# =============================================================================


"""
    phase_names(rve::RVE) -> Vector{Symbol}

Names of **every** phase, in declaration order. This is what a scheme that
distinguishes no phase — the self-consistent family, the bounds — iterates
over; schemes built on a reference medium use
[`inclusion_phase_names`](@ref) instead.
"""
phase_names(rve::RVE) = rve.phase_names

"""
    inclusion_phase_names(rve::RVE, matrix::Symbol) -> Vector{Symbol}

Names of the phases other than `matrix`, in declaration order — the phases a
matrix-based scheme embeds in its reference medium.

The phase to exclude has to be named: the reference medium is a property of the
*scheme*, and an RVE holds no such designation of its own. Use
[`phase_names`](@ref) for the schemes that distinguish none.
"""
inclusion_phase_names(rve::RVE, matrix::Symbol) =
    Symbol[n for n in rve.phase_names if n != matrix]

# The phases counted by a volume, and the crack families counted by a density,
# in declaration order; with `matrix`, that phase left out.
_volume_phase_names(rve::RVE) = Symbol[n for n in rve.phase_names if !_is_crack_family(rve.amounts[n])]
_volume_phase_names(rve::RVE, matrix::Symbol) =
    Symbol[n for n in inclusion_phase_names(rve, matrix) if !_is_crack_family(rve.amounts[n])]
_crack_phase_names(rve::RVE) = Symbol[n for n in rve.phase_names if _is_crack_family(rve.amounts[n])]
_crack_phase_names(rve::RVE, matrix::Symbol) =
    Symbol[n for n in inclusion_phase_names(rve, matrix) if _is_crack_family(rve.amounts[n])]

"""
    phase_property(rve, name::Symbol, key::Symbol) -> AbstractTens

Return the property tensor `key` (e.g. `:C`, `:K`) of the phase named
`name`.

If the stored value is a [`Homogenized`](@ref) — a declaratively nested cell
— it is resolved here, memoized for the duration of the enclosing
`homogenize` call, so that every scheme kernel sees a plain tensor without
knowing that nesting exists. Use [`phase_property_raw`](@ref) to inspect the
stored value without triggering that resolution.
"""
function phase_property(rve::RVE, name::Symbol, key::Symbol)
    haskey(rve.phases, name) ||
        throw(ArgumentError("no phase named :$(name) in RVE"))
    p = rve.phases[name]
    haskey(p.properties, key) ||
        throw(ArgumentError("phase :$(name) does not carry property :$(key)"))
    return resolve_property(p.properties[key], key)
end

"""
    phase_property_raw(rve, name::Symbol, key::Symbol)

The value stored under `key` on phase `name`, **without** resolving a
[`Homogenized`](@ref). Type inspections must use this — resolving would run a
whole inner homogenization just to look at a type.
"""
function phase_property_raw(rve::RVE, name::Symbol, key::Symbol)
    haskey(rve.phases, name) ||
        throw(ArgumentError("no phase named :$(name) in RVE"))
    p = rve.phases[name]
    haskey(p.properties, key) ||
        throw(ArgumentError("phase :$(name) does not carry property :$(key)"))
    return p.properties[key]
end


"""
    volume_fraction(rve, name::Symbol) -> Number

Volume fraction of phase `name`, **as the schemes see it**: the RVE's
[`AbstractFractionClosure`](@ref) has already been applied, so a
[`Remainder`](@ref) reads as `1 - Σ f` and, under
[`RescaledFractions`](@ref), a declared fraction reads as its renormalized
value. This is the one accessor a scheme should use.

The *declared* value — what a parameter lens round-trips — is
`get_param(rve, AmountParameter(name))` instead. The two differ under
`RescaledFractions`, and only there.

A [`CrackDensity`](@ref) phase reads as zero: a flat crack carries no volume.
"""
function volume_fraction(rve::RVE{T}, name::Symbol) where {T}
    haskey(rve.amounts, name) ||
        throw(ArgumentError("no phase named :$(name) in RVE"))
    return _volume_fraction(rve.amounts[name], rve, T)
end

_volume_fraction(a::AbstractAmount, rve, ::Type) = _closure_scale(_closure(rve), amount_value(a), rve.f_sum)
_volume_fraction(a::CrackDensity, rve, ::Type{T}) where {T} = zero(promote_type(T, eltype(a)))
_volume_fraction(::Remainder, rve, ::Type) = remainder_volume_fraction(rve)

# Under `RescaledFractions` a declared fraction is divided by their sum; every
# other policy uses it as declared. A plain division, so it differentiates.
_closure_scale(::RescaledFractions, v, s) = v / s
_closure_scale(::AbstractFractionClosure, v, _s) = v

"""
    remainder_volume_fraction(rve::RVE) -> Number

The volume left over by the declared fractions, `1 - Σ f` — what the phase
declared `fraction = :rest` takes up.

[`CrackDensity`](@ref) entries do not contribute: a flat crack's volume
vanishes in the penny limit while its density stays finite.

This is a read of the cached `f_sum` field plus one subtraction, not a
recomputation. The unit comes from the accumulator rather than from the
declared floor, so a symbolic RVE yields `1 - f` and not `1.0 - f`.
"""
remainder_volume_fraction(rve::RVE) = one(rve.f_sum) - rve.f_sum

"""
    remainder_phase_name(rve::RVE) -> Union{Nothing, Symbol}

The phase declared `fraction = :rest`, or `nothing` when the RVE designates
none.
"""
remainder_phase_name(rve::RVE) = rve.rest_name

# The effective policy: `nothing` means none was declared and no phase claimed
# a complement, which is exactly the strict case.
_closure(rve::RVE) = rve.closure === nothing ? StrictFractions() : rve.closure

"""
    crack_density(rve, name::Symbol) -> Number

Crack density of phase `name`. Returns a zero of the phase's own element
type (promoted with the RVE floor) if the phase carries a
[`VolumeFraction`](@ref) instead of a [`CrackDensity`](@ref).
"""
function crack_density(rve::RVE{T}, name::Symbol) where {T}
    haskey(rve.amounts, name) || return zero(T)
    return _crack_density(rve.amounts[name], T)
end

_crack_density(a::CrackDensity, ::Type) = amount_value(a)
_crack_density(a::AbstractAmount, ::Type{T}) where {T} = zero(promote_type(T, eltype(a)))

"""
    phase_symmetrize(rve, name::Symbol) -> AbstractSymmetrize

Return the orientation-distribution projection declared for phase `name`.
Defaults to [`NoSymmetrize`](@ref) if none was set.
"""
phase_symmetrize(rve::RVE, name::Symbol) =
    get(rve.symmetrize, name, NoSymmetrize())


# Recomputation behind the `f_sum` cache. Only `add_phase!`, `set_amount!` and
# `_rebuild_rve` call it — never a scheme.
function _compute_fraction_sum(amounts::AbstractDict, ::Type{T}) where {T}
    f = zero(T)
    for (_, a) in amounts
        if _sums_to_unit(a)
            f = f + amount_value(a)
        end
    end
    return f
end

# =============================================================================
#  Validation
# =============================================================================

"""
    validate_rve(rve::RVE)

Check the RVE: at least one phase, no negative amount, and the
fraction-closure policy satisfied. Throws `ArgumentError` on hard failures;
emits `@warn` for a negative complement under the default
`ComplementFraction(on_negative = :warn)` — a non-physical RVE stays useful
for symbolic or `Dual` exploration, but is flagged.
"""
function validate_rve(rve::RVE)
    isempty(rve.phase_names) &&
        throw(ArgumentError("RVE has no phase; call add_phase! first"))
    for (name, a) in rve.amounts
        a isa Remainder && continue      # no declared value to check
        v = amount_value(a)
        # `is_hard_numeric`, not `v isa Real`: `Symbolics.Num` subtypes `Real`
        # and answers no comparison — see the same guard in `add_layer!`.
        if is_hard_numeric(v) && v < 0
            throw(ArgumentError("phase :$(name) has negative amount $(v)"))
        end
    end
    _validate_closure(_closure(rve), rve)
    return rve
end

"""
    _validate_closure(closure, rve) -> RVE

Check the RVE against its fraction-closure policy. Each policy has exactly one
way to be ill-posed, and the message says how to reach a well-posed RVE rather
than only what is wrong.
"""
function _validate_closure(c::StrictFractions, rve::RVE)
    rve.rest_name === nothing || throw(
        ArgumentError(
            "closure = StrictFractions(), but phase :$(rve.rest_name) is declared " *
                "with `fraction = :rest`"
        )
    )
    s = rve.f_sum
    if is_hard_numeric(s) && abs(s - one(s)) > c.atol
        throw(
            ArgumentError(
                "volume fractions sum to $(s), not 1 (atol = $(c.atol)). Declare one " *
                    "phase with `fraction = :rest` to absorb the complement, or build " *
                    "the RVE with `closure = :rescale` to renormalize relative " *
                    "proportions."
            )
        )
    end
    return rve
end

# The rounding of a sum of n fractions, n ulps of one: a complement negative by no
# more than that comes from fractions that sum to one, and is not an excess.
_rounding_margin(rve::RVE, f) = length(rve.amounts) * eps(float(TensND.primal_type(typeof(f))))

function _validate_closure(c::ComplementFraction, rve::RVE)
    rve.rest_name === nothing && throw(
        ArgumentError(
            "closure = ComplementFraction(), but no phase is declared with " *
                "`fraction = :rest`"
        )
    )
    f = remainder_volume_fraction(rve)
    if is_hard_numeric(f) && f < -_rounding_margin(rve, f)
        msg = "phase :$(rve.rest_name) takes up the volume complement 1 - Σ f = " *
            "$(f) < 0 — the declared fractions already exceed 1"
        c.on_negative === :error ? throw(ArgumentError(msg)) : @warn msg
    end
    return rve
end

function _validate_closure(::RescaledFractions, rve::RVE)
    s = rve.f_sum
    if is_hard_numeric(s) && s <= zero(s)
        throw(
            ArgumentError(
                "closure = RescaledFractions() needs a strictly positive fraction " *
                    "sum to divide by; got Σ f = $(s)"
            )
        )
    end
    return rve
end

# =============================================================================
#  The `AbstractHomogenizationCell` contract (declared in `Core/cells.jl`)
# =============================================================================
#
# `validate_rve` is left strictly as it was — including its requirement of a
# registered matrix phase, which is precisely the part that does NOT
# generalize to a matrix-free cell. That requirement is why the indirection
# below exists rather than a relaxed `validate_rve`.

validate_cell(rve::RVE) = validate_rve(rve)

cell_member_names(rve::RVE) = rve.phase_names

cell_container_property(rve::RVE, name::Symbol, key::Symbol) =
    phase_property_raw(rve, name, key)

cell_has_property(rve::RVE, name::Symbol, key::Symbol) =
    haskey(rve.phases, name) && haskey(rve.phases[name].properties, key)

function cell_set_property(rve::RVE, name::Symbol, key::Symbol, value)
    haskey(rve.phases, name) ||
        throw(ArgumentError("no phase named :$(name) in RVE"))
    ph = rve.phases[name]
    new_props = Dict{Symbol, Any}(ph.properties)
    new_props[key] = value
    new_phases = Dict{Symbol, Phase}(rve.phases)
    new_phases[name] = Phase(ph.geometry, new_props)
    return _rebuild_rve(rve; phases = new_phases)
end

# =============================================================================
#  Pretty printing
# =============================================================================

function Base.show(io::IO, ::MIME"text/plain", rve::RVE{T, S}) where {T, S}
    Te = eltype(rve)
    tag = Te === T ? "$T" : "$T → $Te"
    println(io, "RVE{$tag} with ", length(rve.phase_names), " phase(s)")
    # Every phase is shown the same way, with the fraction the schemes will
    # actually use. No phase is singled out as "the matrix": which one plays
    # the reference medium is the scheme's business, not the RVE's.
    for name in rve.phase_names
        _show_amount(io, rve.amounts[name], rve, name)
    end
    println(io, "  closure : ", _closure(rve))
    ds = rve.distribution_shape
    print(
        io, "  distribution_shape : ",
        ds === nothing ? "none declared (Maxwell / PCW will ask for one)" : ds
    )
    return
end

# One line per phase: a crack family by its density, the others by the fraction
# the schemes use, the complement marked as such.
_show_amount(io, a::CrackDensity, rve, name) = println(io, "  phase :$(name)   ε = $(amount_value(a))")
_show_amount(io, ::Remainder, rve, name) = println(io, "  phase :$(name)   f = $(volume_fraction(rve, name))  (rest)")
_show_amount(io, ::AbstractAmount, rve, name) = println(io, "  phase :$(name)   f = $(volume_fraction(rve, name))")

Base.show(io::IO, rve::RVE{T}) where {T} =
    print(io, "RVE{$T}(", length(rve.phase_names), " phases)")

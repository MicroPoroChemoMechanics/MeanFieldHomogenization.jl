# =============================================================================
#  amounts.jl: the amount a phase is declared with, and the closure of the fractions.
#
#  A `VolumeFraction` for an inclusion that has a volume, a `CrackDensity` for
#  a crack; the `FractionClosure` says how the declared fractions are made to
#  sum to one. Included before `rve.jl`, whose `RVE` stores them.
# =============================================================================

# =============================================================================
#  Amounts: volume fraction (ellipsoidal phases) and crack density (cracks)
# =============================================================================

"""
    AbstractAmount{T<:Number}

Supertype for the *quantity* attached to a phase in a `RVE`. Two concrete
subtypes:

- [`VolumeFraction`](@ref) — for solid (ellipsoidal) inclusions and the
  matrix; obeys the unit-sum constraint
  ``f_0 = 1 - \\sum_i f_i`` over the other `VolumeFraction` values.
- [`CrackDensity`](@ref) — for flat cracks (Budiansky-O'Connell density);
  does **not** participate in the unit-sum constraint, since the volume
  contribution of a flat crack vanishes in the penny limit while the
  density remains finite.

The type parameter `T` is the element type of the stored value
(`Float64`, `ForwardDiff.Dual`, `Complex{Float64}`, …) and propagates
through every scheme that consumes the amount. Each amount carries its
own `T`: a `RVE` may hold a `Float64` fraction next to a
`ForwardDiff.Dual` one, the element types being promoted where the
values actually meet (see [`RVE`](@ref)).
"""
abstract type AbstractAmount{T <: Number} end

"""
    VolumeFraction(f) <: AbstractAmount

Volume fraction of a solid inclusion (or of the matrix).
"""
struct VolumeFraction{T <: Number} <: AbstractAmount{T}
    value::T
end

"""
    CrackDensity(ε) <: AbstractAmount

Budiansky-O'Connell crack density of a population of flat cracks.
"""
struct CrackDensity{T <: Number} <: AbstractAmount{T}
    value::T
end

"""
    amount_value(a::AbstractAmount) -> Number

Return the scalar value carried by an `AbstractAmount`.
"""
amount_value(a::AbstractAmount) = a.value

Base.eltype(::Type{<:AbstractAmount{T}}) where {T} = T
Base.eltype(a::AbstractAmount) = eltype(typeof(a))

"""
    _sums_to_unit(a::AbstractAmount) -> Bool

Whether the amount counts toward the matrix-fraction complement
``f_0 = 1 - \\sum_i f_i``, summed over the phases for which this is `true`. `true` for
[`VolumeFraction`](@ref), `false` for [`CrackDensity`](@ref).
"""
_sums_to_unit(::VolumeFraction) = true
_sums_to_unit(::CrackDensity) = false

"""
    _is_crack_family(a::AbstractAmount) -> Bool

Whether the phase is a family of flat cracks, counted by a density rather than
a volume: `true` for [`CrackDensity`](@ref) only. The schemes branch on this
to give cracks their compliance contribution instead of a concentration tensor.
"""
_is_crack_family(::CrackDensity) = true
_is_crack_family(::AbstractAmount) = false

"""
    Remainder() <: AbstractAmount

Marker amount of the phase whose volume fraction is *derived* rather than
declared — the one that takes up whatever the others leave.

It carries no value: under [`ComplementFraction`](@ref) the value is
`1 - Σ f`, a property of the RVE and not of the phase. Read the resolved
number with [`volume_fraction`](@ref); `amount_value` deliberately throws,
so a loop that assumed every amount carries a number fails by name instead
of silently skipping the phase.

Its element type is `Union{}`, which promotes away: an RVE holding a
`Remainder` next to `Float64` and `ForwardDiff.Dual` fractions has exactly
the `eltype` it would have without it.
"""
struct Remainder <: AbstractAmount{Union{}} end

_sums_to_unit(::Remainder) = false      # it *is* the complement, it feeds no sum

amount_value(::Remainder) = throw(
    ArgumentError(
        "a Remainder amount carries no declared value — it is the volume left " *
            "over by the other phases. Read the resolved number with " *
            "`volume_fraction(rve, name)`."
    )
)

# =============================================================================
#  Fraction closure: how the declared volume fractions are made to sum to one
# =============================================================================

"""
    AbstractFractionClosure

How an [`RVE`](@ref) turns the volume fractions the caller *declared* into the
fractions the schemes *use*. Three concrete policies ship:

- [`ComplementFraction`](@ref) — one phase, declared `fraction = :rest`,
  absorbs `1 - Σ f`;
- [`RescaledFractions`](@ref) — every declared fraction is divided by their
  sum, so relative proportions may be given;
- [`StrictFractions`](@ref) — the declared fractions must already sum to one.

The policy is inferred when it is not given: `ComplementFraction()` as soon as
a phase is declared with `fraction = :rest`, `StrictFractions()` otherwise.

[`CrackDensity`](@ref) never takes part. A flat crack has no volume, so it is
outside the unit-sum constraint, is never renormalized, and is never absorbed
into a complement.
"""
abstract type AbstractFractionClosure end

"""
    StrictFractions(; atol = 1e-10) <: AbstractFractionClosure

The declared volume fractions must sum to one within `atol`; anything else is
an error naming the sum. The default policy for an RVE in which no phase is
declared with `fraction = :rest` — a polycrystal, a granular aggregate, any
microstructure in which no phase is a leftover.
"""
struct StrictFractions{T <: Real} <: AbstractFractionClosure
    atol::T
end
StrictFractions(; atol::Real = 1.0e-10) = StrictFractions(atol)

"""
    ComplementFraction(; on_negative = :warn) <: AbstractFractionClosure

The single phase declared `fraction = :rest` takes the volume the others leave,
`1 - Σ f`.

`on_negative` says what happens when that complement comes out negative, i.e.
when the declared inclusion fractions already exceed one: `:warn` (default;
a non-physical RVE is still useful for symbolic or
`ForwardDiff` exploration) or `:error`.
"""
struct ComplementFraction <: AbstractFractionClosure
    on_negative::Symbol
    function ComplementFraction(on_negative::Symbol)
        on_negative in (:warn, :error) || throw(
            ArgumentError(
                "ComplementFraction.on_negative must be :warn or :error; " *
                    "got :$(on_negative)"
            )
        )
        return new(on_negative)
    end
end
ComplementFraction(; on_negative::Symbol = :warn) = ComplementFraction(on_negative)

"""
    RescaledFractions() <: AbstractFractionClosure

Every declared volume fraction is divided by their sum, so that only their
*ratios* matter: `2, 3, 5` and `0.2, 0.3, 0.5` describe the same RVE.

No phase may then be declared `fraction = :rest` — there is no complement left
to absorb. The rescaling is a plain division, so it differentiates: under this
policy ``\\partial\\mathbb{C}^{\\mathrm{hom}}/\\partial f_i`` is the derivative along the normalized simplex, and raising
one fraction lowers the others.
"""
struct RescaledFractions <: AbstractFractionClosure end

# Coercer for the `closure` kwarg: `nothing` means "infer at declaration time".
_to_closure(::Nothing) = nothing
_to_closure(c::AbstractFractionClosure) = c
function _to_closure(s::Symbol)
    s === :strict     && return StrictFractions()
    s === :complement && return ComplementFraction()
    s === :rest       && return ComplementFraction()
    s === :rescale    && return RescaledFractions()
    s === :normalize  && return RescaledFractions()
    throw(
        ArgumentError(
            "unknown closure Symbol :$(s); expected :strict, :complement or " *
                ":rescale (or pass an AbstractFractionClosure for non-default options)"
        )
    )
end

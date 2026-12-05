# =============================================================================
#  phase_options.jl: what a phase and a cell are declared with besides their amounts.
#
#  The `Symmetrize` options (the projection of the contribution of a phase on
#  an orientation distribution; their algebra is in `symmetrize.jl`) and the
#  distribution shapes of the Ponte Castañeda-Willis and Maxwell schemes.
#  Included before `rve.jl`, whose `RVE` stores them.
# =============================================================================

# =============================================================================
#  Symmetrize: orientation-distribution projection of a phase's contribution
# =============================================================================

"""
    AbstractSymmetrize

Specifies how a phase's *concentration tensor* (and the derived stiffness /
compliance / conductivity / resistivity contributions) is averaged over an
orientation distribution before being used in the homogenization formula.

Three concrete subtypes are shipped :

- [`NoSymmetrize`](@ref) (default) — keep the contribution as computed for
  the single-orientation inclusion stored in the phase.
- [`IsoSymmetrize`](@ref) — average over **all** rotations (uniform spatial
  distribution of orientations) ; produces an isotropic projection.
- [`TISymmetrize`](@ref) — average over rotations around a specified axis
  (uniaxial uniform distribution) ; produces a transversely-isotropic
  projection.

This mirrors C++ ECHOES's `symmetrize=[ISO]` / `symmetrize=[TI]` keyword on
`ellipsoid()`, but moved to the *RVE* side (just like volume fractions) :
the same inclusion type can be re-used in different RVEs with different
distribution assumptions, and a single inclusion remains usable for
concentration-tensor calculations without any RVE.
"""
abstract type AbstractSymmetrize end

"""
    NoSymmetrize() <: AbstractSymmetrize

Default. The concentration tensor is used as computed for the single
orientation defined by the inclusion's basis.
"""
struct NoSymmetrize <: AbstractSymmetrize end

"""
    IsoSymmetrize() <: AbstractSymmetrize

The concentration tensor is averaged over a *uniform spatial distribution*
of orientations, equivalent to projecting onto the isotropic basis
`(J, K_proj)` for 4th-order tensors and onto the spherical part for
2nd-order tensors. Produces an isotropic phase contribution regardless of
the inclusion's actual shape.
"""
struct IsoSymmetrize <: AbstractSymmetrize end

"""
    TISymmetrize(axis = (0, 0, 1)) <: AbstractSymmetrize

The concentration tensor is averaged **exactly** over rotations about `axis`
(uniaxial uniform distribution).  The average preserves the full
axially-invariant structure — including the non-major-symmetric components
of concentration tensors — and returns a `TensND.TensTI{4,T,8}`
(resp. `TensTI{2,T,3}` at 2nd order).

The average is defined only when the reference medium of the auxiliary Eshelby
problem is itself invariant under rotations about `axis` (isotropic, or
transversely isotropic about `axis`): only then do averaging the concentration
tensors and averaging the contributions give the same scheme. The reference is
taken through the same average, which leaves such a reference unchanged;
`homogenize` warns when it does change it.
"""
struct TISymmetrize{T <: Number} <: AbstractSymmetrize
    axis::NTuple{3, T}
end
TISymmetrize() = TISymmetrize((0.0, 0.0, 1.0))
TISymmetrize(axis::AbstractVector) = TISymmetrize(NTuple{3}(Tuple(axis)))

# Coercer for kwargs : accept a Symbol shortcut, an `AbstractSymmetrize`, or
# nothing (no projection).
_to_symmetrize(::Nothing) = NoSymmetrize()
_to_symmetrize(s::AbstractSymmetrize) = s
function _to_symmetrize(s::Symbol)
    s === :none && return NoSymmetrize()
    s === :iso  && return IsoSymmetrize()
    s === :ISO  && return IsoSymmetrize()
    s === :ti   && return TISymmetrize()
    s === :TI   && return TISymmetrize()
    throw(ArgumentError("unknown symmetrize Symbol :$(s); expected :none, :iso or :ti (or pass an AbstractSymmetrize instance for non-default axis)"))
end

# =============================================================================
#  Distribution shape: PCW / Maxwell outer-envelope descriptor
# =============================================================================

"""
    AbstractDistributionShape

Supertype for the *outer envelope* of the phase distribution used by the
[`Maxwell`](@ref) and [`PonteCastanedaWillis`](@ref) schemes.

It is a field of the [`RVE`](@ref) rather than of those schemes because it is
**microstructure**: the ellipsoidal symmetry of the medium's two-point
statistics [ponte1995](@cite), a measurable property like a phase's shape.
That is what distinguishes it from the reference medium, which is a modeling
decision and therefore lives on the scheme. It has no default, though — see
[`distribution_shape`](@ref).

Currently a single concrete subtype is shipped:

- [`UniformDistribution`](@ref) — a single shape applied to every
  inclusion phase [sevostianovIJES2013, ponte1995](@cite).

Future extension, not implemented: a `PairwiseDistribution` carrying a
per-pair `(i, j) ↦ shape` mapping [ponte1995, willis1982](@cite).  Adding it will only require a new
concrete subtype + matching `_evaluate(rve, ::Maxwell|::PonteCastanedaWillis, …)`
methods — no public-API change.
"""
abstract type AbstractDistributionShape end

"""
    UniformDistribution(shape::AbstractInclusion) <: AbstractDistributionShape

Single distribution shape applied to every inclusion phase. The argument-free
constructor `UniformDistribution()` returns a unit sphere — an isotropic
distribution, which makes [`Maxwell`](@ref) and [`PonteCastanedaWillis`](@ref)
coincide exactly with Mori-Tanaka when the inclusions are spheres too. That is
a legitimate choice and has to be made explicitly: an `RVE` given no
distribution shape keeps `nothing` and those two schemes raise rather than
assume a sphere.
"""
struct UniformDistribution{S <: AbstractInclusion} <: AbstractDistributionShape
    shape::S
end
UniformDistribution() = UniformDistribution(Ellipsoid(1.0))

"""
    distribution_shape_of(d::UniformDistribution) -> AbstractInclusion

Return the inclusion describing the (single) distribution envelope.
"""
distribution_shape_of(d::UniformDistribution) = d.shape

"""
    _to_distribution_shape(x) -> Union{Nothing, AbstractDistributionShape}

Coerce `x` to a concrete `AbstractDistributionShape`. Accepts:

- `nothing` → `nothing`, i.e. **no distribution declared**,
- an `AbstractInclusion` → wrapped as `UniformDistribution(x)`,
- an `AbstractDistributionShape` → passed through.

`nothing` is not coerced to a unit sphere, which would erase the
difference between a caller who declared a spherical distribution and one who
declared none at all. The two are not the same statement: a sphere makes
[`Maxwell`](@ref) and [`PonteCastanedaWillis`](@ref) coincide with
Mori-Tanaka, so silently supplying one turned "I forgot" into a scheme that
quietly returned the estimate it was meant to generalize. Keeping `nothing`
lets [`distribution_shape`](@ref) say so instead.
"""
_to_distribution_shape(::Nothing) = nothing
_to_distribution_shape(s::AbstractInclusion) = UniformDistribution(s)
_to_distribution_shape(s::AbstractDistributionShape) = s

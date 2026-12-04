# =============================================================================
#  geometry.jl
#
#  Crack geometry types subtyping `Core.AbstractCrack{T}`.
# =============================================================================

"""
    CrackShape

Abstract supertype used as the second type parameter of
[`EllipticCrack`](@ref).  Concrete subtypes: [`Penny`](@ref) (``a = b``) and
[`EllipticShape`](@ref) (``a > b``).
"""
abstract type CrackShape end

"Circular (penny-shaped) flat crack: a == b."
struct Penny <: CrackShape end

"General flat elliptical crack: a > b."
struct EllipticShape <: CrackShape end

"""
    Ribbon

Placeholder type tag for ribbon-like cracks.  Mirrors the role of
[`CrackShape`](@ref) for elliptical cracks.
"""
struct Ribbon end

# =============================================================================
#  EllipticCrack
# =============================================================================

"""
    EllipticCrack{T, S<:CrackShape, B<:AbstractBasis}

Flat elliptical crack with semi-axes ``a \\ge b`` oriented by a local basis
``(\\underline{\\ell}, \\underline{m}, \\underline{n})``.
"""
struct EllipticCrack{T <: Number, S <: CrackShape, B <: TensND.AbstractBasis} <:
    MFH_Core.AbstractCrack{T}
    a::T
    b::T
    basis::B
end

# =============================================================================
#  RibbonCrack
# =============================================================================

"""
    RibbonCrack{T, B<:AbstractBasis}

Ribbon-like (tunnel) crack of half-width ``b`` along ``\\underline{m}``, unbounded along
``\\underline{\\ell}``, with normal ``\\underline{n}``.
"""
struct RibbonCrack{T <: Number, B <: TensND.AbstractBasis} <: MFH_Core.AbstractCrack{T}
    b::T
    basis::B
end

# =============================================================================
#  Internal helpers
# =============================================================================

function _classify_crack(::Type{T}, a, b) where {T}
    if is_hard_numeric(T)
        return MFH_Core._coincident(a, b, 1.0e-10) ? Penny : EllipticShape
    else
        return isequal(a, b) ? Penny : EllipticShape
    end
end

# =============================================================================
#  Constructors
# =============================================================================

"""
    EllipticCrack(a, b; euler_angles=(0,0,0))

Elliptical flat crack with semi-axes `a` and `b` oriented by ZYZ Euler
angles.  `euler_angles` accepts tuples of length 0–3 with heterogeneous
`Real` entries (trailing zeros are implicit).

**Input-order convention** (`T <: Real`): columns 1 and 2 of the local
basis carry the user's `a` and `b` respectively; column 3 is the crack
normal.  The stored semi-axes are sorted so that ``a \\ge b`` and columns 1
and 2 are permuted when needed to preserve the physical geometry.
Column 3 (normal) is never touched.
"""
function EllipticCrack(
        a::Ta, b::Tb;
        euler_angles::Tuple{Vararg{Real}} = ()
    ) where {Ta, Tb}
    T = TensND.float_like(promote_type(Ta, Tb))
    basis_in = TensND.euler_basis(euler_angles; T = T)
    axes_sorted, basis = MFH_Core._sort_axes_and_basis((T(a), T(b)), basis_in, Val(:crack))
    a_, b_ = axes_sorted
    S = _classify_crack(T, a_, b_)
    return EllipticCrack{T, S, typeof(basis)}(a_, b_, basis)
end

"""
    EllipticCrack(a, b, R::AbstractMatrix)

Elliptical flat crack whose local frame columns are the columns of `R`.
"""
function EllipticCrack(a::Ta, b::Tb, R::AbstractMatrix) where {Ta, Tb}
    T = TensND.float_like(promote_type(Ta, Tb))
    basis_in = TensND.RotatedBasis(Matrix{float(eltype(R))}(R))
    axes_sorted, basis = MFH_Core._sort_axes_and_basis((T(a), T(b)), basis_in, Val(:crack))
    a_, b_ = axes_sorted
    S = _classify_crack(T, a_, b_)
    return EllipticCrack{T, S, typeof(basis)}(a_, b_, basis)
end

"""
    EllipticCrack(a, b, basis::AbstractBasis)

Elliptical flat crack with an already-constructed TensND basis.
"""
function EllipticCrack(a::Ta, b::Tb, basis::TensND.AbstractBasis) where {Ta, Tb}
    T = TensND.float_like(promote_type(Ta, Tb))
    axes_sorted, basis_out = MFH_Core._sort_axes_and_basis((T(a), T(b)), basis, Val(:crack))
    a_, b_ = axes_sorted
    S = _classify_crack(T, a_, b_)
    return EllipticCrack{T, S, typeof(basis_out)}(a_, b_, basis_out)
end

"""
    PennyCrack(a; euler_angles=(0,0,0))

Convenience constructor for a circular (penny-shaped) flat crack.
"""
PennyCrack(a; euler_angles::Tuple{Vararg{Real}} = ()) =
    EllipticCrack(a, a; euler_angles = euler_angles)

"""
    RibbonCrack(b; euler_angles=(0,0,0))
    RibbonCrack(b; angle)

Ribbon-like (tunnel) crack of half-width `b`, unbounded along the first vector
of its frame, of normal the third.

With `angle`, the crack is that of a plane problem: unbounded along
``\\underline{e}_1``, its trace in the plane ``(\\underline{e}_2, \\underline{e}_3)``
is a segment of half-length `b` that makes the angle `angle` with
``\\underline{e}_2``. In a two-dimensional cell, whose properties are tensors of
the plane, it is that segment: a crack of the plane, whose first axis is
``\\underline{e}_2`` ([Plane problems](@ref man-plane-problems)).
"""
function RibbonCrack(
        b::Tb;
        euler_angles::Tuple{Vararg{Real}} = (), angle::Union{Nothing, Real} = nothing
    ) where {Tb}
    T = TensND.float_like(Tb)
    angle === nothing || return _plane_ribbon(T(b), angle, euler_angles)
    basis = TensND.euler_basis(euler_angles; T = T)
    return RibbonCrack{T, typeof(basis)}(T(b), basis)
end

# The frame (ℓ, m, n) of a crack of the plane (e₂, e₃): ℓ = e₁, m at `angle` from e₂.
function _plane_ribbon(b, angle, euler_angles)
    isempty(euler_angles) || throw(
        ArgumentError("a RibbonCrack is oriented by `angle` (a crack of a plane problem) or by `euler_angles`, not both")
    )
    s, c = sincos(angle)
    o, 𝟙 = zero(c), one(c)
    return RibbonCrack(b, [𝟙 o o; o c -s; o s c])
end

"""
    RibbonCrack(b, R::AbstractMatrix)

Ribbon-like crack whose local frame ``(\\underline{\\ell}, \\underline{m}, \\underline{n})``
is given by the columns of `R`.
"""
function RibbonCrack(b::Tb, R::AbstractMatrix) where {Tb}
    T = TensND.float_like(Tb)
    basis = TensND.RotatedBasis(Matrix{float(eltype(R))}(R))
    return RibbonCrack{T, typeof(basis)}(T(b), basis)
end

"""
    RibbonCrack(b, basis::AbstractBasis)

Ribbon-like crack with an already-constructed TensND basis.
"""
function RibbonCrack(b::Tb, basis::TensND.AbstractBasis) where {Tb}
    T = TensND.float_like(Tb)
    return RibbonCrack{T, typeof(basis)}(T(b), basis)
end

# =============================================================================
#  Equality and hashing (field-wise)
# =============================================================================

Base.:(==)(x::T, y::T) where {T <: EllipticCrack} =
    x.a == y.a && x.b == y.b && x.basis == y.basis

function Base.hash(x::EllipticCrack, h::UInt)
    h = hash(typeof(x), h)
    h = hash(x.a, h)
    h = hash(x.b, h)
    return hash(x.basis, h)
end

Base.:(==)(x::T, y::T) where {T <: RibbonCrack} =
    x.b == y.b && x.basis == y.basis

function Base.hash(x::RibbonCrack, h::UInt)
    h = hash(typeof(x), h)
    h = hash(x.b, h)
    return hash(x.basis, h)
end

# =============================================================================
#  Interface implementations (Core abstractions)
# =============================================================================

MFH_Core.dimension(::MFH_Core.AbstractCrack) = 3
# A segment in a cell of the plane (`plane.jl`).
MFH_Core.admits_dimension(::RibbonCrack, d::Integer) = d == 2 || d == 3
MFH_Core.inclusion_basis(c::MFH_Core.AbstractCrack) = c.basis
MFH_Core.shape_trait(::EllipticCrack{T, S}) where {T, S} = S
MFH_Core.shape_trait(::RibbonCrack) = Ribbon

"""
    shape_tensor(c::EllipticCrack) -> AbstractTens{2,3}

Return the symmetric 2nd-order shape tensor of a flat elliptic (or
penny-shaped) crack: the diagonal in the local frame
``(\\underline{\\ell}, \\underline{m}, \\underline{n})`` is
``(a, b, 0)`` — the zero entry reflects the vanishing extent along the
crack normal ``\\underline{n}`` (column 3 of the basis).
"""
function MFH_Core.shape_tensor(c::EllipticCrack{T}) where {T}
    D = zeros(T, 3, 3)
    D[1, 1] = c.a
    D[2, 2] = c.b
    return TensND.Tens(D, c.basis)
end

"""
    shape_tensor(c::RibbonCrack) -> AbstractTens{2,3}

Return the symmetric 2nd-order shape tensor of a ribbon (tunnel) crack:
the diagonal in the local frame ``(\\underline{\\ell}, \\underline{m}, \\underline{n})``
is `(Inf, b, 0)` — `Inf` along the tunnel axis ``\\underline{\\ell}``, zero along the
crack normal ``\\underline{n}``.
"""
function MFH_Core.shape_tensor(c::RibbonCrack{T}) where {T}
    D = zeros(T, 3, 3)
    D[1, 1] = T(Inf)
    D[2, 2] = c.b
    return TensND.Tens(D, c.basis)
end

# =============================================================================
#  Accessors
# =============================================================================

"Return the local basis ``(\\hat{\\mathbf l}, \\hat{\\mathbf m}, \\hat{\\mathbf n})`` of the crack."
crack_basis(c::MFH_Core.AbstractCrack) = c.basis

"Return the unit normal ``\\hat{\\mathbf n}`` of the crack plane."
crack_normal(c::MFH_Core.AbstractCrack) = TensND.tens_basis(c.basis, 3)

"""
    aspect_ratio(c)

Aspect ratio ``\\eta = b/a`` for an elliptical crack, or `zero(T)` for a
[`RibbonCrack`](@ref) (limit case).
"""
aspect_ratio(c::EllipticCrack) = c.b / c.a
aspect_ratio(c::RibbonCrack{T}) where {T} = zero(T)

"Semi-major axis of an elliptical crack."
semi_major(c::EllipticCrack) = c.a
semi_major(c::RibbonCrack) = error("`semi_major` is undefined for a ribbon crack (infinite).  Use `semi_minor` for the half-width.")

"Semi-minor axis of an elliptical crack, or half-width of a ribbon crack."
semi_minor(c::EllipticCrack) = c.b
semi_minor(c::RibbonCrack) = c.b

"""
    _crack_local_frame(c, C₀) -> (Carr, l̂, m̂, n̂, ℬ)

Everything the anisotropic COD kernels need, expressed **in one single frame**:
the components of `C₀` in the crack basis `ℬ = crack_basis(c)`, together with
the crack's own frame vectors *in that same basis* — where they are, by
construction, the canonical triad ``(\\underline{e}_1, \\underline{e}_2, \\underline{e}_3)``
with ``\\underline{e}_3 = \\underline{n}``.

Frame consistency is the purpose. `eachcol(TensND.basis_vectors(ℬ, :cov))` returns the
crack frame in *global* coordinates; combining those with components expressed
in `ℬ` mixes two frames and yields a wrong COD for every crack that is not
aligned with the canonical axes. The aligned case coincides, which is exactly
why such a mix can survive a test suite built on aligned cracks.

The COD returned by the kernels is then in the crack basis too, so wrapping it
as `Tens(…, ℬ)` is consistent.
"""
function _crack_local_frame(
        c::MFH_Core.AbstractCrack, C₀::TensND.AbstractTens{4, 3}
    )
    basis = crack_basis(c)
    Carr = Array(TensND.components(C₀, basis))
    T = eltype(Carr)
    l̂ = T[one(T), zero(T), zero(T)]
    m̂ = T[zero(T), one(T), zero(T)]
    n̂ = T[zero(T), zero(T), one(T)]
    return Carr, l̂, m̂, n̂, basis
end

"""
    crack_chi(c)

Dimensionless coefficient ``\\chi`` linking the average crack opening to the
maximum opening:  ``\\chi^{\\mathcal{E}} = 2/3`` for an [`EllipticCrack`](@ref),
``\\chi^{\\mathcal{R}} = \\pi/4`` for a [`RibbonCrack`](@ref).
"""
crack_chi(::EllipticCrack{T}) where {T <: Number} = T(2) / T(3)
crack_chi(::RibbonCrack{T}) where {T <: Number} = T(π) / T(4)

# =============================================================================
#  Pretty printing
# =============================================================================

function Base.show(io::IO, c::EllipticCrack{T, S}) where {T, S}
    shape = S === Penny ? "penny-shaped" : "elliptic"
    return print(io, "EllipticCrack{", T, "} (", shape, ", a=", c.a, ", b=", c.b, ")")
end

function Base.show(io::IO, c::RibbonCrack{T}) where {T}
    return print(io, "RibbonCrack{", T, "} (half-width b=", c.b, ")")
end

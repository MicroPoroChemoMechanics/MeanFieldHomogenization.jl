# =============================================================================
#  hill_exterior.jl — the Hill tensor at a point, inside or outside an ellipsoid.
#
#  A uniform polarization τ carried by the ellipsoid Ω = {x : x·B⁻¹·x ≤ 1},
#  B = Aᵀ·A, in an infinite matrix, creates the strain (or the gradient)
#  −ℙ(x) : τ, with
#
#      ℙ(x) = ∫_Ω 𝔾⁰(x − y) dy ,
#
#  𝔾⁰ the Green operator of the matrix (`green_operator`). Inside Ω it is the
#  uniform Hill tensor of `hill_tensor(ell, C₀)`. Outside, three results give
#  it (derivations in the theory page of the Hill tensors):
#
#  1. the confocal ellipsoid Ω_λ through x, B_λ = B + λ𝟏, λ the largest root of
#     x·(B + λ𝟏)⁻¹·x = 1, of outward unit normal n at x;
#  2. in conduction, ℙ(x) = σ [ℙ(Ω_λ) − n⊗n/(n·K·n)], σ = |Ω|/|Ω_λ|: the
#     exterior limit of the Hill tensor of Ω_λ, scaled by the ratio of the
#     volumes (`Conductivity/hill_order2_exterior.jl`, any conductivity, with
#     B_λ = B + λK);
#  3. in isotropic elasticity the same, plus a term in λ from the biharmonic
#     potential (below); in anisotropic elasticity an integral over a band of
#     directions (`hill_exterior_aniso.jl`).
#
#  This file holds the entry point, the confocal parameter and the isotropic
#  elastic case, in any dimension (ellipse of the plane, ellipsoid).
# =============================================================================

"""
    hill_tensor(ell::Ellipsoid, C₀, x; abstol = 1e-8, reltol = 1e-6, maxiters = 1_000_000)

Hill tensor of the ellipsoid `ell` in the matrix `C₀` (a stiffness, of order 4,
or a conductivity, of order 2) **at the point** `x`, counted from the center of
the ellipsoid and given by its components in the canonical frame (a vector, or
a TensND tensor of order 1):

```math
\\mathbb{P}(\\underline{x}) = \\int_{\\Omega} \\mathbb{G}^0(\\underline{x} - \\underline{y})\\,\\mathrm{d}V_y ,
```

``\\mathbb{G}^0`` the Green operator of the matrix ([`green_operator`](@ref)). A
uniform polarization ``\\boldsymbol{\\tau}`` of the ellipsoid creates the strain
``-\\mathbb{P}(\\underline{x}):\\boldsymbol{\\tau}`` at ``\\underline{x}``. Inside the
ellipsoid (boundary included) the result is the uniform tensor of
`hill_tensor(ell, C₀)`; outside it depends on the point, jumps by
``-\\boldsymbol{\\Gamma}(\\underline{n})`` across the boundary of normal
``\\underline{n}`` and decays as the dipole ``|\\Omega|\\,\\mathbb{G}^0(\\underline{x})``.

The result is a dense tensor written in the frame of the ellipsoid, whatever the
side. Closed forms serve the conduction (any conductivity) and the isotropic
elasticity, in the plane and in space; an anisotropic stiffness is integrated
over directions to the tolerances `abstol` (scaled by the decay of the far
field), `reltol` and `maxiters`.

With symbolic components the side of the point cannot be decided: the point is
taken **outside**, and only the sphere and the disc in an isotropic matrix are
written, the confocal parameter of any other shape being the root of a cubic.
"""
function hill_tensor(
        ell::Ellipsoid{d}, C₀::TensND.AbstractTens, x::AbstractVector;
        abstol::Float64 = 1.0e-8, reltol::Float64 = 1.0e-6, maxiters::Int = 1_000_000
    ) where {d}
    MFH_Core._same_space(ell, C₀)
    length(x) == d || throw(
        DimensionMismatch("the point has $(length(x)) components, the ellipsoid is of dimension $d")
    )
    y = transpose(MFH_Core._frame_matrix(ell.basis, Val(d))) * SVector{d}(x)
    T = promote_type(eltype(ell.semi_axes), eltype(C₀), eltype(y))
    return _hill_at_point(_is_inside(ell, y), ell, C₀, y, T, (; abstol, reltol, maxiters))
end

hill_tensor(ell::Ellipsoid, C₀::TensND.AbstractTens, x::TensND.AbstractTens{1}; kw...) =
    hill_tensor(ell, C₀, TensND.canonical_components(x); kw...)

# Inside or on the boundary: a comparison, which symbols do not decide.
_is_inside(ell::Ellipsoid{d, S, T}, y) where {d, S, T} =
    _is_inside(Val(TensND.is_hard_numeric(promote_type(T, eltype(y)))), ell, y)
_is_inside(::Val{true}, ell, y) = sum(abs2, y ./ SVector(ell.semi_axes)) ≤ 1
_is_inside(::Val{false}, ell, y) = false

# One dense tensor type on both sides, in the frame of the ellipsoid: inside, the
# structured tensor of the uniform field made dense; outside, `_exterior_hill`.
_hill_at_point(inside::Bool, ell, C₀, y, ::Type{T}, opts) where {T} =
    inside ? TensND.Tens(_frame_tensor(hill_tensor(ell, C₀; opts...), ell, T), ell.basis) : _exterior_hill(ell, C₀, y, T, opts)

# The components of a tensor in the frame of the ellipsoid, as a symmetric
# tensor of Tensors.jl: the closed forms below are written on these objects,
# whose products are inferred, and the result is given back its basis at the end.
_frame_tensor(P::TensND.AbstractTens, ell::Ellipsoid, ::Type{T}) where {T} =
    _symmetric_tensor(TensND.components(P, ell.basis), ell, T)
_symmetric_tensor(A::Tensors.SymmetricTensor{order, d}, ::Ellipsoid{d}, ::Type{T}) where {order, d, T} =
    convert(Tensors.SymmetricTensor{order, d, T}, A)
_symmetric_tensor(A::AbstractArray{<:Any, order}, ::Ellipsoid{d}, ::Type{T}) where {order, d, T} =
    Tensors.SymmetricTensor{order, d, T}((i...) -> A[i...])

# Σᵢ qᵢ eᵢ⊗eᵢ on the axes of the ellipsoid.
_principal_tensor(q::SVector{d, T}) where {d, T} =
    sum(ntuple(i -> q[i] * Tensors.otimes(Tensors.basevec(Tensors.Vec{d, T}, i)), Val(d)))

# Any other inclusion: the exterior tensor is not written.
hill_tensor(incl::_HillInclusion, C₀::TensND.AbstractTens, x::AbstractVector; kw...) = throw(
    ArgumentError(
        "the Hill tensor at a point is written for an ellipsoid or an ellipse (`Ellipsoid`); got $(nameof(typeof(incl)))"
    )
)

# ── Confocal parameter ───────────────────────────────────────────────────────

"""
    _largest_root(fdf, λ₀)

The largest root of a function decreasing and convex on the right of its last
pole, from a point `λ₀` on its left where it is positive: Newton's iterates then
increase to the root, and stop when rounding no longer lets them increase.
`fdf(λ)` returns the function and its derivative. The iteration runs on the
values; two more steps on the full numbers carry the derivatives of the root
up to the third order, by the implicit-function theorem.
"""
function _largest_root(fdf::F, λ₀) where {F}
    λ = MFH_Core.primal(λ₀)
    while true
        f, df = MFH_Core.primal.(fdf(λ))
        λ⁺ = λ - f / df
        λ⁺ > λ || break
        λ = λ⁺
    end
    return _newton_step(fdf, _newton_step(fdf, λ))
end

function _newton_step(fdf::F, λ) where {F}
    f, df = fdf(λ)
    return λ - f / df
end

"""
    _confocal_parameter(ell, y)

The parameter ``\\lambda > 0`` of the ellipsoid confocal with `ell` through the
exterior point of components `y` in the frame of `ell`: the largest root of
``\\sum_i y_i^2/(a_i^2 + \\lambda) = 1``.
"""
_confocal_parameter(ell::Ellipsoid{d, S, T}, y) where {d, S, T} =
    _confocal_parameter(Val(TensND.is_hard_numeric(promote_type(T, eltype(y)))), ell, y)

function _confocal_parameter(::Val{true}, ell::Ellipsoid, y)
    a² = SVector(ell.semi_axes) .^ 2
    y² = y .^ 2
    # Σ yᵢ²/(aᵢ² + λ) ≥ |y|²/(a₁² + λ): the root is beyond |y|² − a₁².
    λ₀ = max(zero(eltype(y²)), sum(y²) - maximum(a²))
    return _largest_root(λ -> (sum(y² ./ (a² .+ λ)) - 1, -sum(y² ./ (a² .+ λ) .^ 2)), λ₀)
end

# Symbols: no root selection; the sphere and the disc need none.
_confocal_parameter(::Val{false}, ell::Ellipsoid{d, <:Union{Spherical, Circular}}, y) where {d} =
    sum(y .* y) - ell.semi_axes[1]^2
_confocal_parameter(::Val{false}, ell::Ellipsoid, y) = throw(
    ArgumentError(
        "the confocal parameter of an exterior point is the largest root of a cubic, which symbols do not " *
            "select; with symbolic components the Hill tensor outside an inclusion is written for the sphere " *
            "and the disc only, got the semi-axes $(ell.semi_axes)"
    )
)

# The confocal ellipsoid of squared semi-axes `q`, in the frame and the shape
# class of `ell` (the order of the semi-axes is kept by a common shift).
_confocal_ellipsoid(ell::Ellipsoid{d, S}, q) where {d, S} =
    (a = Tuple(sqrt.(q)); Ellipsoid{d, S, eltype(a), typeof(ell.basis)}(a, ell.basis))

# ── Isotropic elasticity ─────────────────────────────────────────────────────

# (a ⊠ˢ b + b ⊠ˢ a)/2: the symmetrized product with the minor and major
# symmetries, for symmetric a and b.
_sbox(a, b) = Tensors.minorsymmetric(Tensors.otimesu(a, b))

"""
    _newton_tensor(ell::Ellipsoid{d}, ::Type{T}) -> SymmetricTensor{4, d}

The tensor

```math
\\mathbb{N} = \\frac{\\det\\boldsymbol{A}}{2}\\int_0^\\infty
\\left(\\boldsymbol{M}\\otimes\\boldsymbol{M} + 2\\,\\boldsymbol{M}\\stackrel{s}{\\boxtimes}\\boldsymbol{M}\\right)
\\frac{\\mathrm{d}s}{\\Delta(s)} , \\qquad
\\boldsymbol{M}(s) = (\\boldsymbol{B} + s\\boldsymbol{1})^{-1} , \\quad
\\Delta(s) = \\sqrt{\\det(\\boldsymbol{B} + s\\boldsymbol{1})}
```

of an ellipsoid, in its frame. With ``\\boldsymbol{E}_i = \\underline{e}_i\\otimes\\underline{e}_i``,
``\\mathbb{N} = \\sum_{i,j} N_{ij}\\,(\\boldsymbol{E}_i\\otimes\\boldsymbol{E}_j +
2\\,\\boldsymbol{E}_i\\stackrel{s}{\\boxtimes}\\boldsymbol{E}_j)`` and
``\\mathbb{N}:\\boldsymbol{1} = \\boldsymbol{B}^{-1}``, the ``N_{ij}`` of [`_newton_pairs`](@ref).
"""
function _newton_tensor(ell::Ellipsoid{d}, ::Type{T}) where {d, T}
    N = _newton_pairs(ell)
    E = ntuple(i -> Tensors.otimes(Tensors.basevec(Tensors.Vec{d, T}, i)), Val(d))
    return sum(N[i, j] * (E[i] ⊗ E[j] + 2 * _sbox(E[i], E[j])) for i in 1:d, j in 1:d)
end

"""
    _newton_pairs(ell) -> SMatrix

``N_{ij} = \\frac{\\det\\boldsymbol{A}}{2}\\int_0^\\infty\\frac{\\mathrm{d}s}{(a_i^2 + s)(a_j^2 + s)\\,\\Delta(s)}``:
Newton's second potentials over ``4\\pi`` in space
([`newton_potential_3d`](@ref MeanFieldHomogenization.Core.newton_potential_3d));
in the plane ``N_{12} = 1/(a + b)^2`` and ``3N_{ii} + N_{12} = 1/a_i^2``.
"""
function _newton_pairs(ell::Ellipsoid{3})
    _, II = MFH_Core.newton_potential_3d(ell)
    N11, N22, N33, N23, N13, N12 = II ./ (4 * oftype(first(II), π))
    return SMatrix{3, 3}(N11, N12, N13, N12, N22, N23, N13, N23, N33)
end
function _newton_pairs(ell::Ellipsoid{2})
    a, b = ell.semi_axes
    N12 = 1 / (a + b)^2
    return SMatrix{2, 2}((1 / a^2 - N12) / 3, N12, N12, (1 / b^2 - N12) / 3)
end

"""
    _exterior_iso(ell::Ellipsoid{d}, C₀::TensISO{4, d}, y, T)

Hill tensor at the exterior point `y` (components in the frame of `ell`) in an
isotropic matrix of Lamé moduli ``\\lambda_0, \\mu``, in dimension ``d``. With
``\\Omega_\\lambda`` the confocal ellipsoid through the point, of squared
semi-axes ``a_i^2 + \\lambda`` and unit normal ``\\underline{n}``,
``\\boldsymbol{M} = (\\boldsymbol{B} + \\lambda\\boldsymbol{1})^{-1}``,
``\\boldsymbol{N} = \\underline{n}\\otimes\\underline{n}``,
``\\sigma = |\\Omega|/|\\Omega_\\lambda|`` and ``c = (\\lambda_0 + \\mu)/(\\lambda_0 + 2\\mu)``:

```math
\\mathbb{P}(\\underline{x}) = \\sigma\\left[\\mathbb{P}(\\Omega_\\lambda) - \\boldsymbol{\\Gamma}(\\underline{n})
+ \\frac{\\lambda\\,c}{2\\mu}\\,\\mathbb{D}\\right] , \\qquad
\\boldsymbol{\\Gamma}(\\underline{n}) = \\frac{1}{\\mu}\\left(\\tfrac12(\\boldsymbol{N}\\stackrel{s}{\\boxtimes}\\boldsymbol{1}
+ \\boldsymbol{1}\\stackrel{s}{\\boxtimes}\\boldsymbol{N}) - c\\,\\boldsymbol{N}\\otimes\\boldsymbol{N}\\right) ,
```

```math
\\mathbb{D} = -\\mathbb{N}(\\Omega_\\lambda) + \\boldsymbol{M}\\otimes\\boldsymbol{N} + \\boldsymbol{N}\\otimes\\boldsymbol{M}
+ 2\\,(\\boldsymbol{M}\\stackrel{s}{\\boxtimes}\\boldsymbol{N} + \\boldsymbol{N}\\stackrel{s}{\\boxtimes}\\boldsymbol{M})
- 2\\,(\\boldsymbol{S}\\otimes\\boldsymbol{N} + \\boldsymbol{N}\\otimes\\boldsymbol{S})
+ (4\\,\\underline{n}\\cdot\\boldsymbol{M}\\cdot\\underline{n} - \\operatorname{tr}\\boldsymbol{M})\\,\\boldsymbol{N}\\otimes\\boldsymbol{N} ,
```

``\\boldsymbol{S} = (\\boldsymbol{M}\\cdot\\underline{n})\\otimes\\underline{n} + \\underline{n}\\otimes(\\boldsymbol{M}\\cdot\\underline{n})``
and ``\\mathbb{N}`` the tensor of [`_newton_tensor`](@ref).
"""
function _exterior_iso(ell::Ellipsoid{d}, C₀::TensND.TensISO{4, d}, y, ::Type{T}) where {d, T}
    α, β = C₀.data
    μ = β / 2
    c = 1 - d * β / (2 * (α + (d - 1) * β))          # (λ₀ + μ)/(λ₀ + 2μ), 1 if incompressible
    λ = _confocal_parameter(ell, y)
    q = SVector(ell.semi_axes) .^ 2 .+ λ
    ellλ = _confocal_ellipsoid(ell, q)
    σ = prod(ell.semi_axes) / prod(ellλ.semi_axes)
    𝟏 = one(Tensors.SymmetricTensor{2, d, T})
    M = _principal_tensor(T.(1 ./ q))
    m = M ⋅ Tensors.Vec{d, T}(Tuple(y))
    n = inv(sqrt(m ⋅ m)) * m     # a product: `tensor / Num` is ambiguous between Tensors.jl and Symbolics
    N = Tensors.otimes(n)
    Mn = M ⋅ n
    S = 2 * Tensors.symmetric(Mn ⊗ n)
    Γ = inv(μ) * (_sbox(N, 𝟏) - c * (N ⊗ N))
    𝔻 = -_newton_tensor(ellλ, T) + M ⊗ N + N ⊗ M + 4 * _sbox(M, N) - 2 * (S ⊗ N + N ⊗ S) +
        (4 * (n ⋅ Mn) - tr(M)) * (N ⊗ N)
    Pλ = _frame_tensor(_kernel(ellλ, C₀, MFH_Core.Analytical()), ell, T)
    return TensND.Tens(σ * (Pλ - Γ + (λ * c / (2μ)) * 𝔻), ell.basis)
end

# One method per dimension: the anisotropic kernels of `hill_exterior_aniso.jl`
# are written per dimension too, and an isotropic stiffness must be the more
# specific of the two.
_exterior_hill(ell::Ellipsoid{3}, C₀::TensND.TensISO{4, 3}, y, ::Type{T}, opts) where {T} = _exterior_iso(ell, C₀, y, T)
_exterior_hill(ell::Ellipsoid{2}, C₀::TensND.TensISO{4, 2}, y, ::Type{T}, opts) where {T} = _exterior_iso(ell, C₀, y, T)

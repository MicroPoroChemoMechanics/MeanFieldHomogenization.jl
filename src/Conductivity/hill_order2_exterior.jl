# =============================================================================
#  hill_order2_exterior.jl — 2nd-order Hill tensor at a point outside an
#  ellipsoid (conduction, diffusion), in the plane and in space.
#
#  In a conductor K, with B = Aᵀ·A the shape of the ellipsoid Ω, the ellipsoids
#  B_λ = B + λK are those that the change of variable x ↦ K^{-1/2}·x makes
#  confocal. The potential of a uniform polarization of Ω is, outside Ω_λ, that
#  of the same total polarization spread over Ω_λ (Maclaurin's theorem), so
#  that at a point x of the boundary of Ω_λ, of normal n,
#
#      P(x) = σ [P(Ω_λ) − n⊗n / (n·K·n)] ,   σ = |Ω| / |Ω_λ| ,
#
#  the exterior limit of the Hill tensor of Ω_λ scaled by the ratio of the
#  volumes; λ is the largest root of x·(B + λK)⁻¹·x = 1.
# =============================================================================

"""
    _exterior_hill(ell::Ellipsoid{d}, K₀::TensISO{2, d}, y, T, opts)

2nd-order Hill tensor at the exterior point `y` (components in the frame of
`ell`) in an isotropic conductor ``k_0\\,\\boldsymbol{1}``: the confocal ellipsoid
``\\Omega_\\lambda`` keeps the axes of `ell`, with the squared semi-axes
``a_i^2 + \\lambda``, and

```math
\\boldsymbol{P}(\\underline{x}) = \\frac{|\\Omega|}{|\\Omega_\\lambda|}
\\left[\\boldsymbol{P}(\\Omega_\\lambda) - \\frac{\\underline{n}\\otimes\\underline{n}}{k_0}\\right] .
```
"""
function Elasticity._exterior_hill(ell::Elasticity.Ellipsoid{d}, K₀::TensND.TensISO{2, d}, y, ::Type{T}, opts) where {d, T}
    k = K₀.data[1]
    λ = Elasticity._confocal_parameter(ell, y)
    q = SVector(ell.semi_axes) .^ 2 .+ λ
    ellλ = Elasticity._confocal_ellipsoid(ell, q)
    σ = prod(ell.semi_axes) / prod(ellλ.semi_axes)
    m = Elasticity._principal_tensor(T.(1 ./ q)) ⋅ Tensors.Vec{d, T}(Tuple(y))
    Pλ = Elasticity._frame_tensor(Elasticity._kernel(ellλ, K₀, MFH_Core.Analytical()), ell, T)
    return TensND.Tens(σ * (Pλ - inv(k * (m ⋅ m)) * Tensors.otimes(m)), ell.basis)
end

"""
    _exterior_hill(ell::Ellipsoid{d}, K₀::AbstractTens{2, d}, y, T, opts)

The same in any conductor ``\\boldsymbol{K}``: the ellipsoid ``\\Omega_\\lambda`` of
shape ``\\boldsymbol{B}_\\lambda = \\boldsymbol{B} + \\lambda\\boldsymbol{K}`` no longer has
the axes of `ell`, and

```math
\\boldsymbol{P}(\\underline{x}) = \\sqrt{\\frac{\\det\\boldsymbol{B}}{\\det\\boldsymbol{B}_\\lambda}}
\\left[\\boldsymbol{P}(\\Omega_\\lambda) - \\frac{\\underline{m}\\otimes\\underline{m}}{\\underline{m}\\cdot\\boldsymbol{K}\\cdot\\underline{m}}\\right] ,
\\qquad \\underline{m} = \\boldsymbol{B}_\\lambda^{-1}\\cdot\\underline{x} ,
```

``\\boldsymbol{P}(\\Omega_\\lambda)`` by [`_hill_order2_aniso`](@ref) from a Cholesky
factor of ``\\boldsymbol{B}_\\lambda``. Comparable numbers only: the root
``\\lambda`` is selected by a comparison.
"""
function Elasticity._exterior_hill(ell::Elasticity.Ellipsoid{d}, K₀::TensND.AbstractTens{2, d}, y, ::Type{T}, opts) where {d, T}
    TensND.is_hard_numeric(T) || throw(
        ArgumentError(
            "the Hill tensor outside an ellipsoid in an anisotropic conductor selects the largest root of a " *
                "polynomial, which symbols do not allow; give an isotropic conductivity (`TensISO`) and a sphere or a disc"
        )
    )
    K = SMatrix{d, d, T}(TensND.components(K₀, ell.basis))
    B = SMatrix{d, d, T}(Diagonal(SVector(ell.semi_axes) .^ 2))
    shape(λ) = B + λ * K
    function fdf(λ)
        w = shape(λ) \ y
        return sum(y .* w) - 1, -sum(w .* (K * w))
    end
    # x·(B + λK)⁻¹·x ≥ |x|²/(tr B + λ tr K): the root is beyond that of the bound.
    λ = Elasticity._largest_root(fdf, max(zero(T), (sum(y .* y) - tr(B)) / tr(K)))
    Bλ = shape(λ)
    U = SMatrix{d, d}(cholesky(Symmetric(Bλ)).U)
    Pλ = Elasticity._symmetric_tensor(_hill_order2_aniso(U, K), ell, T)
    m = Tensors.Vec{d, T}(Tuple(Bλ \ y))
    return TensND.Tens((prod(ell.semi_axes) / det(U)) * (Pλ - Tensors.otimes(m) / (m ⋅ Elasticity._symmetric_tensor(K, ell, T) ⋅ m)), ell.basis)
end

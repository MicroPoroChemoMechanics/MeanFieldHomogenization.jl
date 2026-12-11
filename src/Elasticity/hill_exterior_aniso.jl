# =============================================================================
#  hill_exterior_aniso.jl — Hill tensor at a point outside an ellipsoid in an
#  anisotropic elastic matrix, in space and in the plane.
#
#  The Green function of the matrix is a superposition of plane waves, each of
#  which sees the ellipsoid Ω = A·(unit ball), A symmetric, through the area of its sections
#  normal to the direction ξ: a parabola of the abscissa ξ·x, of half-width
#  ‖A·ξ‖. Differentiated twice, the parabola gives a constant inside its
#  support, which is the interior Hill tensor, and Dirac masses at its ends.
#  With ζ = A·ξ/‖A·ξ‖ on the unit sphere, u = A⁻¹·x, ρ = ‖u‖ > 1 and
#  û = u/ρ, a point outside Ω is reached only by the plane waves of the band
#  |ζ·û| < 1/ρ, and
#
#      ℙ(x) = ∫₀^{1/ρ} [F(t) − F(1/ρ)] dt ,
#      F(t) = (1/2π) ∮ Γ(A⁻¹·ζ(t, φ)) dφ ,  ζ = t û + √(1 − t²) e(φ) ,
#
#  F the mean of Γ(ξ) = ξ ⊗ˢ K(ξ)⁻¹ ⊗ˢ ξ over the parallel of colatitude t about
#  û. At ρ = 1 the band is the sphere and ℙ = ℙ(Ω) − Γ(n); far away, ℙ decays as
#  ρ⁻³. The difference is integrated as it stands, so that the tolerance bears
#  on ℙ(x) and not on the two means it is the difference of.
#
#  In the plane the sections are chords, of length a half-ellipse of ξ·x, whose
#  second derivative has an inverse square root outside its support. With θ the
#  angle of ζ from û and sin θ = √(1 − 1/ρ²) sin ψ, the singularity is absorbed:
#
#      ℙ(x) = (1/π) ∫_{−π/2}^{π/2} [Γ(A⁻¹·ζ(ψ)) − Γ(A⁻¹·ζ(θ(ψ)))] dψ ,
#
#  the interior tensor minus the mean of Γ over directions drawn toward û.
# =============================================================================

"""
    _exterior_hill(ell::Ellipsoid{3}, C₀::AbstractTens{4, 3}, y, T, opts)

Hill tensor at the exterior point `y` (components in the frame of `ell`) in an
anisotropic matrix, by nested adaptive quadratures of the band integral

```math
\\mathbb{P}(\\underline{x}) = \\int_0^{\\alpha_\\rho}\\left[F(\\alpha) - F(\\alpha_\\rho)\\right]\\cos\\alpha\\,\\mathrm{d}\\alpha ,
\\qquad \\sin\\alpha_\\rho = \\frac{1}{\\rho} , \\quad \\rho = \\|\\boldsymbol{A}^{-1}\\cdot\\underline{x}\\| ,
```

``F(\\alpha)`` the mean over ``\\varphi`` of ``\\boldsymbol{\\Gamma}(\\boldsymbol{A}^{-1}\\cdot\\underline{\\zeta})``
at ``\\underline{\\zeta} = \\sin\\alpha\\,\\underline{\\hat u} + \\cos\\alpha\\,(\\cos\\varphi\\,\\underline{e}_1 + \\sin\\varphi\\,\\underline{e}_2)``.
The absolute tolerance is that of the interior tensor scaled by the decay
``\\rho^{-3}`` of the far field.
"""
function _exterior_hill(ell::Ellipsoid{3}, C₀::TensND.AbstractTens{4, 3}, y, ::Type{T}, opts) where {T}
    C = _static_stiffness(T.(Array(TensND.components(C₀, ell.basis))))
    a = SVector(ell.semi_axes)
    u = y ./ a
    ρ = sqrt(sum(abs2, u))
    Q = MFH_Core._frame_matrix(TensND.frame_from_axis(u), Val(3))
    vals = _band_integral(C, a, ρ, Q[:, 1], Q[:, 2], Q[:, 3], T, opts)
    return TensND.symmetric_tens(_fill_hill21!(zeros(T, 3, 3, 3, 3), vals), ell.basis)
end

# Behind a function barrier: the frame about û is canonical or rotated.
function _band_integral(C, a, ρ, e₁, e₂, û, ::Type{T}, opts) where {T}
    s = 1 / ρ
    c = sqrt((ρ - 1) * (ρ + 1)) / ρ
    αρ = atan(s, c)
    atol = opts.abstol / MFH_Core.primal(ρ)^3
    function Γ(sα, cα, sφ, cφ)
        ξ = (sα * û + cα * (cφ * e₁ + sφ * e₂)) ./ a
        return _hill_integrand21(_sym3_inv_acoustic(C, ξ), ξ, T)
    end
    # The quadrature variables stay plain numbers: α = v αρ, v ∈ [0, 1].
    function parallel(v)
        sα, cα = sincos(v * αρ)
        mean, _ = MFH_Core._counted_quadgk(0.0, 2π; atol = atol / 10, rtol = opts.reltol) do φ
            sφ, cφ = sincos(φ)
            return Γ(sα, cα, sφ, cφ) - Γ(s, c, sφ, cφ)
        end
        return mean * (cα * αρ / 2π)
    end
    vals, _ = QuadGK.quadgk(
        parallel, 0.0, 1.0;
        atol, rtol = opts.reltol, maxevals = opts.maxiters, norm = MFH_Core._quadgk_norm
    )
    return vals
end

"""
    _exterior_hill(ell::Ellipsoid{2}, C₀::AbstractTens{4, 2}, y, T, opts)

Hill tensor at the exterior point `y` of an ellipse in an anisotropic matrix of
the plane:

```math
\\mathbb{P}(\\underline{x}) = \\frac{1}{\\pi}\\int_{-\\pi/2}^{\\pi/2}
\\left[\\boldsymbol{\\Gamma}\\big(\\boldsymbol{A}^{-1}\\cdot\\underline{\\zeta}(\\psi)\\big)
- \\boldsymbol{\\Gamma}\\big(\\boldsymbol{A}^{-1}\\cdot\\underline{\\zeta}(\\theta(\\psi))\\big)\\right]\\mathrm{d}\\psi ,
\\qquad \\sin\\theta = \\sqrt{1 - \\rho^{-2}}\\,\\sin\\psi ,
```

``\\underline{\\zeta}(\\theta) = \\cos\\theta\\,\\underline{\\hat u} + \\sin\\theta\\,\\underline{\\hat u}^{\\perp}``.
The absolute tolerance is that of the interior tensor scaled by the decay
``\\rho^{-2}`` of the far field.
"""
function _exterior_hill(ell::Ellipsoid{2}, C₀::TensND.AbstractTens{4, 2}, y, ::Type{T}, opts) where {T}
    C = T.(Array(TensND.components(C₀, ell.basis)))
    a = SVector(ell.semi_axes)
    u = y ./ a
    ρ = sqrt(sum(abs2, u))
    û = u / ρ
    û⊥ = SVector(-û[2], û[1])
    κ = sqrt((ρ - 1) * (ρ + 1)) / ρ
    Γ(cθ, sθ) = _hill_integrand16(C, (cθ * û + sθ * û⊥) ./ a, T)
    vals, _ = MFH_Core._counted_quadgk(
        -π / 2, π / 2;
        atol = opts.abstol / MFH_Core.primal(ρ)^2, rtol = opts.reltol, maxevals = opts.maxiters
    ) do ψ
        sψ, cψ = sincos(ψ)
        # cos θ = √(1 − κ² sin²ψ) = √(cos²ψ + sin²ψ/ρ²), without cancellation.
        return Γ(cψ, sψ) - Γ(sqrt(cψ^2 + (sψ / ρ)^2), κ * sψ)
    end
    return TensND.symmetric_tens(_plane_hill_array(vals ./ T(π)), ell.basis)
end

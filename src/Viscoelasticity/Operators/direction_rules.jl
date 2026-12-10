# =============================================================================
#  direction_rules.jl: quadrature rules over the directions, for the aging Hill
#  kernels against an anisotropic reference (`hill_alv_aniso.jl`,
#  `hill_alv_ti.jl`).
#
#  The Hill kernel of the ellipsoid x·(𝑨·𝑨ᵀ)⁻¹·x ≤ 1 is the mean of Γ̃(𝑨⁻¹·ζ)
#  over the unit sphere of ζ (the unit circle in the plane and for a cylinder).
#  Γ̃ is homogeneous of degree zero and even, so that the mean is taken over a
#  half sphere, with a product rule in the frame of the ellipsoid:
#
#    * Gauss-Legendre in the polar variable, on two panels graded toward the
#      place where the direction 𝑨⁻¹·ζ turns: the equator of a flat shape, the
#      pole of an elongated one (`_polar_rule`);
#    * the trapezoidal rule in the azimuth, whose error on a periodic analytic
#      integrand decreases geometrically, after the periodic change of variable
#      that shares the eccentricity of the section between ζ and 𝑨⁻¹·ζ
#      (`_azimuth_rule`).
#
#  The nodes are numbers (`Float64`): the changes of variable read the value of
#  the semi-axes, and the derivatives with respect to the shape pass through
#  the direction 𝑨⁻¹·ζ alone, the mean being independent of the rule.
#  Rests on `gauss_legendre_nodes` (Core).
# =============================================================================

"""
    _polar_rule(ω, n) -> (z, s, w)

Nodes and weights of the mean over ``z = \\cos\\theta \\in [0, 1]``, with
``s = \\sin\\theta``, for a shape of aspect ratio `ω` (polar semi-axis over
equatorial one): `2n` nodes, of weights of sum one up to the error of the rule.

The direction ``\\boldsymbol{A}^{-1}\\cdot\\underline{\\zeta}`` has
``\\cot\\theta' = \\cot\\theta/\\omega``: it turns in the layer ``z \\lesssim \\omega``
of a flat shape and in the cap ``s \\lesssim 1/\\omega`` of an elongated one. The
band ``z \\le 1/\\sqrt{2}`` is integrated in ``z = \\omega_b \\sinh(L u)``,
``\\omega_b = \\min(1, \\omega)``, and the cap ``s \\le 1/\\sqrt{2}`` in
``s = \\sigma \\sinh(L u)``, ``\\sigma = \\min(1, 1/\\omega)``, each by
Gauss-Legendre in ``u \\in [0, 1]``: the layer is then resolved at a rate set
by ``\\log(1/\\omega)`` instead of ``1/\\omega``.
"""
function _polar_rule(ω::Float64, n::Int)
    u, wu = MFH_Core.gauss_legendre_nodes(n, 0.0, 1.0)
    h = sqrt(0.5)
    ω_b = min(1.0, ω)
    L_b = asinh(h / ω_b)
    z_b = @. ω_b * sinh(L_b * u)
    w_b = @. wu * ω_b * L_b * cosh(L_b * u)
    σ = min(1.0, 1 / ω)
    L_c = asinh(h / σ)
    s_c = @. σ * sinh(L_c * u)
    z_c = @. sqrt((1 - s_c) * (1 + s_c))
    # dz = s ds / z on the cap
    w_c = @. wu * σ * L_c * cosh(L_c * u) * s_c / z_c
    return vcat(z_b, z_c), vcat((@. sqrt((1 - z_b) * (1 + z_b))), s_c), vcat(w_b, w_c)
end

"""
    _azimuth_rule(κ, n, turn) -> Vector{NTuple{3, Float64}}

The `n` nodes ``(\\cos\\varphi, \\sin\\varphi, w)`` of the mean over the azimuth
``\\varphi \\in [0, \\text{turn})``, of weights of sum one up to the error of the rule: the
trapezoidal rule in
``\\psi``, with ``\\tan\\varphi = \\kappa\\tan\\psi``. For a section of semi-axes
``(a_q, a_r)``, ``\\kappa = \\sqrt{a_r/a_q}`` puts the azimuth of the node halfway,
on the scale of ``\\tan``, between those of ``\\underline{\\zeta}`` and of
``\\boldsymbol{A}^{-1}\\cdot\\underline{\\zeta}``.
"""
function _azimuth_rule(κ::Float64, n::Int, turn::Float64)
    return map(1:n) do j
        sψ, cψ = sincos(turn * (j - 1) / n)
        ρ² = cψ^2 + (κ * sψ)^2
        ρ = sqrt(ρ²)
        (cψ / ρ, κ * sψ / ρ, κ / (ρ² * n))
    end
end

# The polar axis p of the rule and the two others (q, r), for semi-axes
# a₁ ≥ a₂ ≥ a₃ in the order `o`: the short axis of a shape rather flat, the long
# one of a shape rather elongated, so that the section left is the rounder.
function _polar_axes(a::NTuple{3, Float64})
    o = MFH_Core._descending_order(a)
    return a[o[2]] / a[o[3]] ≥ a[o[1]] / a[o[2]] ? (o[3], o[1], o[2]) : (o[1], o[2], o[3])
end

"""
    _alv_directions(ell, n) -> Vector{Tuple{SVector{D, T}, Float64}}

The directions ``\\underline{\\xi} = \\boldsymbol{A}^{-1}\\cdot\\underline{\\zeta}``
of the rule of `n` nodes for the inclusion `ell`, by their canonical components,
with their weights (of sum one): `4n²` directions on a half sphere for an
ellipsoid of space, `2n` on a half circle for an ellipse of the plane and for
an infinite cylinder. `T` is the type of the semi-axes and of the frame.
"""
function _alv_directions(ell::Elasticity.Ellipsoid{3}, n::Int)
    a = ell.semi_axes
    a₀ = map(x -> float(MFH_Core.primal(x)), a)
    p, q, r = _polar_axes(a₀)
    z, s, w = _polar_rule(a₀[p] / sqrt(a₀[q] * a₀[r]), n)
    az = _azimuth_rule(sqrt(a₀[r] / a₀[q]), 2n, 2π)
    e = _frame_vectors(ell.basis, Val(3))
    return vec([(z[i] / a[p] * e[p] + s[i] * c / a[q] * e[q] + s[i] * sn / a[r] * e[r], w[i] * wφ) for (c, sn, wφ) in az, i in eachindex(z)])
end
function _alv_directions(ell::Elasticity.Ellipsoid{2}, n::Int)
    a = ell.semi_axes
    a₀ = map(x -> float(MFH_Core.primal(x)), a)
    e = _frame_vectors(ell.basis, Val(2))
    return [(c / a[1] * e[1] + sn / a[2] * e[2], wφ) for (c, sn, wφ) in _azimuth_rule(sqrt(a₀[2] / a₀[1]), 2n, float(π))]
end
# An infinite cylinder along the first vector of its frame: the directions of
# its section, of semi-axes (b, c) along the second and the third.
function _alv_directions(cyl::Elasticity.Cylinder, n::Int)
    b, c = cyl.semi_axes
    e = _frame_vectors(cyl.basis, Val(3))
    κ = sqrt(float(MFH_Core.primal(c)) / float(MFH_Core.primal(b)))
    return [(cφ / b * e[2] + sφ / c * e[3], wφ) for (cφ, sφ, wφ) in _azimuth_rule(κ, 2n, float(π))]
end
_alv_directions(ell, n::Int) = throw(
    ArgumentError(
        "no aging Hill kernel against an anisotropic reference for a $(nameof(typeof(ell))): it is " *
            "computed for ellipsoids, ellipses of the plane and infinite cylinders"
    )
)

# The vectors of the frame of an inclusion, by their canonical components.
function _frame_vectors(ℬ, ::Val{D}) where {D}
    Q = SMatrix{D, D}(TensND.basis_vectors(ℬ, Val(:cov)))
    return ntuple(k -> Q[:, k], Val(D))
end

# ── Number of nodes ─────────────────────────────────────────────────────────

# The numbers of nodes tried in turn: each is about 1.5 times the one before.
const _ALV_NODE_LADDER = (4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512)

"""
    _select_nodes(estimate, rtol) -> Int

The first number of nodes `n` of the ladder whose `estimate(n)` differs from that
of the next number by less than `rtol / 4`, relative to its norm. The rule
converging geometrically, the difference is the error of the coarser of the two;
the factor 4 is the margin of the callers, whose error follows that of the
estimate without being equal to it. Refuses rather than return an estimate that
has not converged.
"""
function _select_nodes(estimate::F, rtol::Real) where {F}
    n = first(_ALV_NODE_LADDER)
    coarse = estimate(n)
    for n⁺ in Base.tail(_ALV_NODE_LADDER)
        fine = estimate(n⁺)
        4 * norm(fine - coarse) ≤ rtol * norm(fine) && return n
        n, coarse = n⁺, fine
    end
    throw(
        ArgumentError(
            "the aging Hill kernel has not converged to rtol = $rtol with $(last(_ALV_NODE_LADDER)) nodes. " *
                "Its instantaneous moduli may not be positive definite (an acoustic tensor singular in " *
                "some direction has no mean); otherwise raise `rtol`, or give the number of nodes as `nodes`"
        )
    )
end

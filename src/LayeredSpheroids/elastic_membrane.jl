# =============================================================================
#  elastic_membrane.jl — a membrane interface on a confocal spheroid.
#
#  A membrane (`MembraneInterface`, surface moduli κˢ = λˢ + μˢ and μˢ) keeps the
#  displacement continuous and carries a surface stress, tangent to the
#  interface,
#
#      σˢ = 2μˢ εˢ + λˢ (tr εˢ) 𝐏 ,      εˢ = 𝐏·ε·𝐏 ,      𝐏 = 𝟏 − e_q ⊗ e_q ,
#
#  whose equilibrium with the two solids it separates is the jump
#
#      t⁺ − t⁻ = −divˢ σˢ ,              t = σ·e_q .
#
#  It enters the matching conditions of `elastic_cases.jl` as the traction the
#  inner side sees, t⁻ = t⁺ + divˢ σˢ, exactly as a spring enters them as the
#  displacement the inner side sees.
#
#  The surface divergence is taken on the CARTESIAN components of σˢ, which
#  need no connection coefficient:
#
#      divˢ σˢ = (∂_φ σˢ)·e_φ / h_φ + (∂_p σˢ)·e_p / h_p ,
#      h_φ = c p̄ q̄ ,   h_p = c w / p̄ ,
#
#  the two derivatives by one level of dual numbers in (φ, p). The strain
#  itself comes from the second-order jet of the modes (`mode_surface_strain`),
#  so no third derivative of a potential is ever written.
#
#  The membrane also carries part of the stress of the inclusion: the average
#  stress receives (1/V) ∮ σˢ dS (`_surface_stress_moment`).
# =============================================================================

# Tag of the dual numbers that differentiate along the interface.
struct _SurfaceTag end

# The dual type seeded in (φ, p) over the element type `T`, complex for an
# oblate spheroid, and the lift of a parameter to it. Every parameter is lifted
# before the evaluation, so no operation mixes this tag with the tag of a dual
# the caller differentiates with.
_surface_dual(::Type{T}) where {T <: Real} = ForwardDiff.Dual{_SurfaceTag, T, 2}
_surface_dual(::Type{Complex{T}}) where {T <: Real} = Complex{_surface_dual(T)}
_lift(::Type{Td}, x, ::Type{T}) where {Td, T} = convert(Td, convert(T, x))

_seed(::Type{T}, x, k::Int) where {T <: Real} =
    ForwardDiff.Dual{_SurfaceTag}(convert(T, x), ForwardDiff.Partials(ntuple(i -> T(i == k), Val(2))))

_partial(z::ForwardDiff.Dual{_SurfaceTag}, k::Int) = ForwardDiff.partials(z, k)
_partial(z::Complex, k::Int) = complex(_partial(real(z), k), _partial(imag(z), k))

"""
    _surface_stress(g, reg, n, ϕ, p, q, c, μ, ν, κs, μs, ::Type{T}) -> SMatrix{3,3}

Surface stress of one unit-amplitude group on the confocal surface ``q``, in
Cartesian components, for the surface moduli ``\\kappa^{\\mathrm s}`` and
``\\mu^{\\mathrm s}``.
"""
function _surface_stress(g::ModeGroup, reg::Symbol, n::Int, ϕ, p, q, c, μ, ν, κs, μs, ::Type{T}) where {T}
    ε = ntuple(_ -> zero(T), 3)
    for (pot, m, trig, w) in g.parts
        n < m && continue
        ε = _axpy3(ε, w, mode_surface_strain(PNMode(pot, reg, n, m, trig), ϕ, p, q, c, μ, ν, T))
    end
    λθ = (κs - μs) * (ε[1] + ε[2])
    eφ, ep, _ = _chart_vectors(ϕ, p, q, T)
    return (2 * μs * ε[1] + λθ) * (eφ * transpose(eφ)) + (2 * μs * ε[2] + λθ) * (ep * transpose(ep)) +
        2 * μs * ε[3] * (eφ * transpose(ep) + ep * transpose(eφ))
end

# The unit vectors of the chart, in Cartesian components.
function _chart_vectors(ϕ, p, q, ::Type{T}) where {T}
    e = _cartesian_in_chart(ϕ, p, q, T)
    return ntuple(a -> SVector(e[1][a], e[2][a], e[3][a]), 3)
end

"""
    _membrane_traction(g, reg, n, ϕ, p, q, c, μ, ν, itf, ::Type{T}) -> NTuple{3}

``\\operatorname{div}_{\\mathrm s}\\boldsymbol{\\sigma}^{\\mathrm s}`` of one unit-amplitude group on the
confocal surface ``q``, in the chart frame ``(\\varphi, p, q)``: what a membrane adds to
the traction of its outer side to give that of its inner side.
"""
function _membrane_traction(
        g::ModeGroup, reg::Symbol, n::Int, ϕ, p, q, c, μ, ν, itf::MembraneInterface, ::Type{T}
    ) where {T}
    R = real(T)
    Td = _surface_dual(T)
    τ = _surface_stress(
        g, reg, n, _seed(R, ϕ, 1), _seed(R, p, 2), _lift(Td, q, T), _lift(Td, c, T),
        _lift(Td, μ, T), _lift(Td, ν, T), _lift(Td, itf.κs, T), _lift(Td, itf.μs, T), Td
    )
    eφ, ep, eq = _chart_vectors(ϕ, p, q, T)
    pb, qb, w = sqrt(one(T) - T(p)^2), sqrt(T(q)^2 - one(T)), sqrt(T(q)^2 - T(p)^2)
    d = (_partial.(τ, 1) * eφ) / (c * pb * qb) + (_partial.(τ, 2) * ep) * (pb / (c * w))
    return (transpose(d) * eφ, transpose(d) * ep, transpose(d) * eq)
end

_matched_fields(u, t, itf::MembraneInterface, g, reg, n, ϕ, p, q, c, μ, ν, ::Type{T}) where {T} =
    (u, t .+ _membrane_traction(g, reg, n, ϕ, p, q, c, μ, ν, itf, T))

"""
    _surface_stress_moment(groups, amps, q, c, μ, ν, itf, ::Type{T}; np = 40, nϕ = 48) -> 3×3

``\\oint \\boldsymbol{\\sigma}^{\\mathrm s}\\,\\mathrm{d}S`` over the confocal surface ``q``, for the field of
amplitudes `amps`: the stress a membrane carries, not divided by a volume.
"""
function _surface_stress_moment(
        groups, amps, q, c, μ, ν, itf::MembraneInterface, ::Type{T}; np::Int = 40, nϕ::Int = 48
    ) where {T}
    xg, wg = QuadGK.gauss(_quad_eltype(T), np)
    qb = sqrt(q^2 - one(q))
    dϕ = 2 * T(π) / nϕ
    return sum(
        c^2 * qb * sqrt(q^2 - x^2) * wx * dϕ * amp *
            _surface_stress(groups[gi], r, n, 2 * T(π) * k / nϕ, x, q, c, μ, ν, itf.κs, itf.μs, T)
            for (x, wx) in zip(xg, wg) for k in 0:(nϕ - 1) for ((gi, r, n), amp) in amps;
        init = zero(SMatrix{3, 3, T})
    )
end
_surface_stress_moment(groups, amps, q, c, μ, ν, ::AbstractInterface, ::Type{T}; kw...) where {T} =
    zero(SMatrix{3, 3, T})

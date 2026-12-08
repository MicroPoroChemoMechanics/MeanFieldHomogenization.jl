# =============================================================================
#  scheme_integration.jl — what the mean-field schemes read of an
#  `ExcenteredSphere`: the average gradient and the average flux of the whole
#  particle, from the dipoles of its far field (`conductivity.jl`,
#  `elasticity.jl`).
# =============================================================================

Core.is_homogeneous_inclusion(::ExcenteredSphere) = false

# Degrees kept by default: the series converges like (d/r)ⁿ, d the distance of
# two successive centers and r the radius of the outer one of the two spheres.
# Elasticity has three solutions per harmonic and a system nine times as
# costly to factor: it keeps fewer.
const _DEFAULT_NMAX = 12
const _DEFAULT_ELASTIC_NMAX = 8

function _dipole_tensor(s::ExcenteredSphere, K₀::TensND.TensISO{2, 3}; nmax::Int = _DEFAULT_NMAX)
    D = excentered_dipole(s, _iso_scalar(K₀); nmax)
    return TensND.Tens(TensND.SymmetricTensor{2, 3}((i, j) -> (D[i, j] + D[j, i]) / 2))
end

"""
    gradient_gradient_concentration(s::ExcenteredSphere, K₁, K₀; nmax = 12) -> Tens{2,3}

Average gradient of the whole particle per unit remote gradient,
``\\boldsymbol{A} = \\boldsymbol{1} + \\boldsymbol{D}``, ``\\boldsymbol{D}`` being the dipole of the
far field ([`excentered_dipole`](@ref)); the temperature jumps of the
interfaces are counted. `K₁` is ignored, the layers carrying their own
conductivities.
"""
function Core.gradient_gradient_concentration(
        s::ExcenteredSphere, ::TensND.AbstractTens{2, 3}, K₀::TensND.TensISO{2, 3}; kw...
    )
    return first(Core.concentration_and_flux_average(s, K₀, K₀; kw...))
end

"""
    flux_gradient_concentration(s::ExcenteredSphere, K₁, K₀; nmax = 12) -> Tens{2,3}

Average of ``k\\,\\underline{\\operatorname{grad}}\\,T`` over the whole particle per unit remote gradient,
``\\boldsymbol{B} = k_0\\,(\\boldsymbol{1} - 2\\boldsymbol{D})``, the flux carried along the
interfaces included.
"""
function Core.flux_gradient_concentration(
        s::ExcenteredSphere, ::TensND.AbstractTens{2, 3}, K₀::TensND.TensISO{2, 3}; kw...
    )
    return last(Core.concentration_and_flux_average(s, K₀, K₀; kw...))
end

"""
    property_contribution(s::ExcenteredSphere, K₁, K₀; nmax = 12) -> Tens{2,3}

Contribution of the particle to the conductivity,
``\\boldsymbol{N} = \\boldsymbol{B} - k_0\\,\\boldsymbol{A} = -3k_0\\,\\boldsymbol{D}``.
"""
function Core.property_contribution(
        s::ExcenteredSphere, ::TensND.AbstractTens{2, 3}, K₀::TensND.TensISO{2, 3}; kw...
    )
    return last(Core.concentration_and_contribution(s, K₀, K₀; kw...))
end

function Core.concentration_and_flux_average(
        s::ExcenteredSphere, ::TensND.AbstractTens{2, 3}, K₀::TensND.TensISO{2, 3}; kw...
    )
    D = _dipole_tensor(s, K₀; kw...)
    k₀ = _iso_scalar(K₀)
    return (one(D) + D, k₀ * (one(D) - 2 * D))
end

function Core.concentration_and_contribution(
        s::ExcenteredSphere, ::TensND.AbstractTens{2, 3}, K₀::TensND.TensISO{2, 3}; kw...
    )
    D = _dipole_tensor(s, K₀; kw...)
    return (one(D) + D, -3 * _iso_scalar(K₀) * D)
end

# ── Elasticity ───────────────────────────────────────────────────────────────

"""
    gradient_gradient_concentration(s::ExcenteredSphere, C₁, C₀; nmax = 8) -> Tens{4,3}

Strain concentration tensor of the whole particle in elasticity, the openings
of its spring interfaces included
([`excentered_strain_and_polarization`](@ref)). `C₁` is ignored, the layers
carrying their own stiffnesses.
"""
function Core.gradient_gradient_concentration(
        s::ExcenteredSphere, ::TensND.AbstractTens{4, 3}, C₀::TensND.TensISO{4, 3}; kw...
    )
    return first(Core.concentration_and_contribution(s, C₀, C₀; kw...))
end

"""
    property_contribution(s::ExcenteredSphere, C₁, C₀; nmax = 8) -> Tens{4,3}

Stiffness contribution tensor of the particle,
``\\mathbb{N} = \\langle\\boldsymbol{\\sigma}\\rangle - \\mathbb{C}_0:\\langle\\boldsymbol{\\varepsilon}\\rangle``
per unit remote strain, the stress of its membranes included.
"""
function Core.property_contribution(
        s::ExcenteredSphere, ::TensND.AbstractTens{4, 3}, C₀::TensND.TensISO{4, 3}; kw...
    )
    return last(Core.concentration_and_contribution(s, C₀, C₀; kw...))
end

"""
    flux_gradient_concentration(s::ExcenteredSphere, C₁, C₀; nmax = 8) -> Tens{4,3}

Average stress of the whole particle per unit remote strain,
``\\mathbb{N} + \\mathbb{C}_0:\\mathbb{A}``.
"""
function Core.flux_gradient_concentration(
        s::ExcenteredSphere, ::TensND.AbstractTens{4, 3}, C₀::TensND.TensISO{4, 3}; kw...
    )
    return last(Core.concentration_and_flux_average(s, C₀, C₀; kw...))
end

function Core.concentration_and_contribution(
        s::ExcenteredSphere, ::TensND.AbstractTens{4, 3}, C₀::TensND.TensISO{4, 3}; nmax::Int = _DEFAULT_ELASTIC_NMAX, kw...
    )
    A, N = excentered_strain_and_polarization(s, C₀; nmax)
    # major-symmetric by reciprocity: the rounding of the solve is taken off
    return (TensND.from_mandel(A), TensND.from_mandel((N + transpose(N)) / 2))
end

function Core.concentration_and_flux_average(
        s::ExcenteredSphere, C₁::TensND.AbstractTens{4, 3}, C₀::TensND.TensISO{4, 3}; kw...
    )
    A, N = Core.concentration_and_contribution(s, C₁, C₀; kw...)
    return (A, N + C₀ ⊡ A)
end

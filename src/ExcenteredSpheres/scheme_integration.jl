# =============================================================================
#  scheme_integration.jl — what the mean-field schemes read of an
#  `ExcenteredSphere` in conduction: the average gradient and the average flux of
#  the whole particle, from the dipole of its far field (`conductivity.jl`).
# =============================================================================

Core.is_homogeneous_inclusion(::ExcenteredSphere) = false

# Degrees kept by default: the series converges like (d/r)ⁿ, d the distance of
# two successive centers and r the radius of the outer one of the two spheres.
const _DEFAULT_NMAX = 12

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

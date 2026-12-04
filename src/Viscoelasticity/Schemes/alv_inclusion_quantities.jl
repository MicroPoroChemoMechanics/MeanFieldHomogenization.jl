# =============================================================================
#  alv_inclusion_quantities.jl: the operators of one inclusion in a reference medium.
#
#  Stiffness, dilute concentration, contribution and Hill kernel of an
#  inclusion as discrete operators, by geometry: ellipsoids, layered
#  inclusions, and the stiffness a bound assigns to a layered one.
# =============================================================================

# ── Per-geometry inclusion quantities ───────────────────────────────────────

"""
    _inclusion_alv_quantities(geom, scheme, C_r_law, C_M_law, C_0, times)
        -> (C_r, A_dut, N_dut, P_r)

Compute the four ``6n\\times 6n`` matrices needed by the ALV scheme
dispatch for a single inclusion of geometry `geom`.  Default method
covers ellipsoidal geometries (Hill kernel + dilute formulas);
specializations for `LayeredSphere` use the layered-sphere recurrences, and
the `scheme` only for the stiffness a bound assigns to the sphere.
"""
function _inclusion_alv_quantities(
        geom, scheme, C_r_law,
        C_M_law::ALVProperty,
        C_0::VolterraOperator,
        times::AbstractVector{<:Real}
    )
    # In the class of each: the phase's law, the reference's, the geometry's (a
    # spheroid: transversely isotropic about its axis); each operation in the
    # cheapest class that holds its operands. One inverse for both quantities.
    C_r = _alv_phase_operator(C_r_law, C_0.grid)
    P_r = _hill_kernel_op(geom, C_0)
    A_dut = _in_class_algebra(_alg_dilute_concentration, (C_r, C_0, P_r), ())
    N_dut = (C_r - C_0) * A_dut
    return (C_r, A_dut, N_dut, P_r)
end

# The operator of a phase law, refused when the property is not one.
function _alv_phase_operator(law, grid)
    law isa ALVProperty ||
        throw(ArgumentError("homogenize_alv: phase property is neither a viscoelastic law, a relaxation operator nor an elastic tensor"))
    return _relaxation_operator(law, grid)
end

# The bounds read the phase kernels alone: no concentration, and so no Hill kernel,
# which a reference off the isotropic class does not have (the matrix of a bound may
# be anisotropic). The other quantities are zeros the bounds never read.
const _ALVBound = Union{Voigt, Reuss}
function _inclusion_alv_quantities(geom, ::_ALVBound, C_r_law, C_M_law::ALVProperty, C_0::VolterraOperator, times::AbstractVector{<:Real})
    z = zero(C_0)
    return (_alv_phase_operator(C_r_law, C_0.grid), z, z, z)
end
function _inclusion_alv_quantities(sphere::_LayeredSchemeALV, scheme::_ALVBound, _C_r_law, C_M_law::ALVProperty, C_0::VolterraOperator, times::AbstractVector{<:Real})
    z = zero(C_0)
    return (_layer_bound_alv(scheme, sphere, times), z, z, z)
end

function _inclusion_alv_quantities(
        sphere::_LayeredSchemeALV, scheme, _C_r_law,
        C_M_law::ALVProperty,
        C_0::VolterraOperator,
        times::AbstractVector{<:Real}
    )
    # Per-layer moduli are stored inside the LayeredSphere geometry; the
    # phase-level C_r_law is ignored (we accept any placeholder so that
    # the existing `add_phase!` API still works).
    A_dut = gradient_gradient_concentration_alv(sphere, C_M_law, times)
    N_dut = property_contribution_alv(sphere, C_M_law, times)
    # A layered sphere has no single stiffness. The only consumer of `C_r` is
    # a bound, which takes its own average of the layer kernels.
    C_r = _layer_bound_alv(scheme, sphere, times)
    # Placeholder Hill kernel (not used by Dilute / MT / Maxwell paths).
    P_r = zeros(eltype(C_0), size(C_0)...)
    return (C_r, A_dut, N_dut, P_r)
end

# The 6n × 6n relaxation matrices of the layers of a layered sphere, and their
# volume fractions. A layer stored as an elastic tensor is a Heaviside law.
function _layer_kernels_alv(sphere::_LayeredSchemeALV, times)
    N = layer_count(sphere)
    Cs = map(1:N) do k
        C = layer_modulus(sphere, k)
        return _trapezoidal_relaxation(_as_visco_law(C), times, 6)
    end
    return Cs, [layer_volume_fraction(sphere, k) for k in 1:N]
end

# Voigt and Reuss averages of the layer kernels: the stiffness each bound
# assigns to a layered sphere, as `layer_stiffness_average` and
# `layer_compliance_average` do in elasticity.
_layer_voigt_alv(sphere::_LayeredSchemeALV, times) = voigt_alv(_layer_kernels_alv(sphere, times)...)
_layer_reuss_alv(sphere::_LayeredSchemeALV, times) = reuss_alv(_layer_kernels_alv(sphere, times)...)

# The average a scheme reads as the stiffness of a layered sphere: the Reuss
# bound inverts the average of the layer compliances, every other scheme takes
# the Voigt average (only the Voigt bound reads it).
_layer_bound_alv(scheme, sphere::_LayeredSchemeALV, times) =
    _layer_bound_alv(scheme, _reference_space(layer_modulus(sphere, 1), times), sphere, times)
_layer_bound_alv(::Reuss, ::Val{3}, sphere::_LayeredSchemeALV, times) = _layer_reuss_alv(sphere, times)
_layer_bound_alv(::HomogenizationScheme, ::Val{3}, sphere::_LayeredSchemeALV, times) = _layer_voigt_alv(sphere, times)

# Convenience: extract the scalar amount value (volume fraction or crack
# density) from the RVE.  Preserves the element type of the wrapper —
# e.g. returns `ForwardDiff.Dual` when the RVE was constructed via
# `set_param(rve, AmountParameter(...), Dual(…))` — so autodiff flows
# through the entire ALV pipeline.
function _amount_value(rve::RVE, name::Symbol)
    amount = rve.amounts[name]
    return amount.value
end

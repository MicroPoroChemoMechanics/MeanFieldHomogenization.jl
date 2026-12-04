"""
    MeanFieldHomogenization.Core

Shared abstractions and numerical kernels used throughout `MeanFieldHomogenization`.

Contents
--------
- `counters.jl`           : opt-in work counters for the benchmark script
- `abstractions.jl`       : inclusion hierarchy (`AbstractInclusion` …)
- `cells.jl`              : the homogenization *cell* interface
                             (`AbstractHomogenizationCell`, `AbstractParameter`)
                             and the declarative multiscale seam
                             (`Homogenized`, `NestedParameter`)
- `traits.jl`             : algorithm and material-symmetry traits
- `bases.jl`              : helpers around `TensND` bases
- `tensor_helpers.jl`     : low-level utilities (`_δ`, `_sfill`, `_fill_sym4!`)
- `newton_potential.jl`   : Newton potentials (2D / 3D)
- `laminate_algebra.jl`   : the laminate kernels (`flat_hill`,
                             `laminate_stiffness`, …) on TensND's Kelvin-Mandel
                             block algebra about the layer normal
- `green_residue.jl`      : Masson / Cauchy residue summation
- `green_helpers.jl`      : quadrature-agnostic Green-function helpers
- `green_dipole.jl`       : real-space Kelvin Green gradient and the dipole
                             far field of a polarized inclusion (isotropic)
- `green_operator.jl`     : real-space Green operator ``\\mathbb{G}^0(\\underline{x})`` — one derivative
                             beyond `green_dipole.jl`, the regular kernel of
                             the Lippmann-Schwinger equation (isotropic)
- `green_aniso.jl`        : its anisotropic counterpart — Barnett line integral
                             for elasticity, closed form for conduction — and
                             the `green_operator` dispatcher over both
- `green_plane_aniso.jl`  : the Green operator of an anisotropic elastic medium
                             of the plane, a finite part on the unit circle
- `quadrature.jl`         : DECUHR cubature backend seam
- `dispatch.jl`           : central `_resolve_algo` mechanism
- `dispatch_pair.jl`      : `_resolve_pair_algo` — its two-inclusion counterpart
"""
module Core

using LinearAlgebra
using StaticArrays
using TensND
import TensND: dimension   # one function for tensors, bases and inclusions
using QuadGK
using OrdinaryDiffEqTsit5: ODEProblem, Tsit5, solve
using ForwardDiff
using ..Elliptic
using Polynomials

include("counters.jl")
include("hill_cache.jl")
include("abstractions.jl")
include("order_aliases.jl")
include("cells.jl")
include("traits.jl")
include("bases.jl")
include("tensor_helpers.jl")
include("spheroid_integrals.jl")
include("newton_potential.jl")
include("laminate_algebra.jl")
include("green_residue.jl")
include("green_helpers.jl")
include("green_dipole.jl")
include("green_operator.jl")
include("green_aniso.jl")
include("green_plane_aniso.jl")
include("quadrature.jl")
include("radial_systems.jl")
include("dispatch.jl")
include("dispatch_pair.jl")

# Abstractions
export HillCache, with_hill_cache
export GradedLayer, PowerLawLayer
export AbstractInclusion, AbstractEllipsoidalInclusion,
    AbstractCrack, AbstractLayeredInclusion, AbstractCustomInclusion

# The homogenization cell contract + declarative multiscale nesting
export AbstractHomogenizationCell, AbstractParameter
export homogenize, validate_cell, get_param, set_param
export cell_member_names, cell_container_property, cell_set_property, cell_has_property
export Homogenized, NestedParameter, nested, resolve_property, has_nested_property
export dimension, admits_dimension, element_type, inclusion_basis, shape_trait, shape_tensor
export eshelby_tensor, second_hill_tensor
export is_homogeneous_inclusion

# Traits — algorithms
export AbstractAlgorithm, Analytical, Residue, DECUHR, NestedQuadGK,
    CylinderQuadrature, Multipole

# Traits — material symmetry
export MaterialSymmetry, IsotropicSym, TransverselyIsotropicSym,
    OrthotropicSym, GeneralAnisotropicSym, material_symmetry

# Modulus extractors (public — consumed by sub-modules and users)

# Exact rotation-group averages (public — used by Schemes, ALV and users)
# Exact SO(3) / azimuthal averages of minor-symmetric tensors, and their
# Kelvin-Mandel block forms. They used to live in `Core/rotational_average.jl`;
# being pure tensor algebra with nothing homogenization-specific about them
# they now belong to TensND (`src/tens_rotational_average.jl`), together with
# the non-major-symmetric Walpole read-off `ti8_params_from_mandel` that the
# laminate concentration needs. Re-exported here so that every call site of the
# form `Core.isotropify(...)` keeps working unchanged.
export isotropify, transverse_isotropify
export ti_average_mandel, iso_average_mandel
export ti8_params_from_mandel, mandel_from_ti8_params

# Newton potentials (public — used downstream and in tests)
export newton_potential_3d, newton_potential_2d, newton_potential_3d_cylinder

# Real-space Kelvin Green gradient / dipole far field (isotropic matrix)
export green_gradient_iso, dipole_displacement_iso
export green_gradient_iso2, dipole_temperature_iso
export green_operator_iso, green_operator_aniso, green_operator
export green_function_aniso, gauss_legendre_nodes

# Laminate block algebra (public — used by Laminates, the ALV twin and users).
# The Kelvin-Mandel block algebra about a normal is TensND's, re-exported so that
# `Core.plane_pinv` and the like keep working.
export MANDEL_IP, MANDEL_OP, mandel_ip_block, mandel_op_block, mandel_ip_embed, mandel_op_embed, mandel_from_blocks, mandel_inv_schur
export plane_pinv, plane_pinv2, flat_hill, acoustic_tensor, compliance_op_block
export laminate_stiffness, laminate_conductivity
export laminate_strain_concentration, laminate_stress_concentration
export laminate_stress_strain_concentration, laminate_strain_stress_concentration
export laminate_gradient_concentration, laminate_flux_concentration
export laminate_flux_gradient_concentration, laminate_gradient_flux_concentration

# Concentration & contribution: one generic function per notion for fourth- and
# second-order tensors (methods added at top level and in the sub-modules), and
# the explicit names of elasticity and conduction, each restricted to its order.
export gradient_gradient_concentration, flux_gradient_concentration
export gradient_flux_concentration, flux_flux_concentration
export harmonic_response
export property_contribution, inverse_property_contribution
export delta_property, delta_inverse_property
export strain_strain_concentration, stress_strain_concentration
export strain_stress_concentration, stress_stress_concentration
export stiffness_contribution, compliance_contribution
export conductivity_contribution, resistivity_contribution
export delta_stiffness, delta_compliance, delta_conductivity, delta_resistivity

end # module

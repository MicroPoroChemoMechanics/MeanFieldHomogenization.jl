"""
    MeanFieldHomogenization.Schemes

Mean-field homogenization schemes.  Provides the [`RVE`](@ref) container
(matrix + named phases with their volume fractions or crack densities, plus
an optional distribution shape) and the suite of homogenization
[`HomogenizationScheme`](@ref) types: bounds (`Voigt`, `Reuss`), one-shot
schemes with a matrix (`Dilute`, `DiluteDual`, `MoriTanaka`, `Maxwell`,
`PonteCastanedaWillis`), iterative self-consistent schemes
(`SelfConsistent`, `AsymmetricSelfConsistent`) and the differential
scheme (`Differential`) with user-selectable trajectory.

Public entry point: [`homogenize(rve, scheme; property=:C)`](@ref).  The
scheme can also be passed as a `Symbol` shortcut (`:MT`, `:SC`, …).
"""
module Schemes

using LinearAlgebra
using TensND
using Tensors
using ForwardDiff
using OrdinaryDiffEqTsit5
using StaticArrays: SMatrix, SVector

import ..Core
using ..Core
const MFH_Core = Core

# The homogenization *cell* contract is declared in `Core` (`Core/cells.jl`)
# so that `Schemes`, `Laminates` and user code all attach their methods to one
# canonical function per generic. `RVE` is one implementation of it; the
# laminate unit cell is another.
import ..Core: AbstractHomogenizationCell, AbstractParameter,
    homogenize, validate_cell, _evaluate, get_param, set_param,
    cell_member_names, cell_container_property, cell_set_property, cell_has_property,
    Homogenized, NestedParameter, nested, resolve_property

# Forward declarations of inclusion types we touch from the other sub-modules
# (loaded earlier than Schemes by `MeanFieldHomogenization.jl`).
# `is_hard_numeric` — the numeric/symbolic split used throughout the package.
# NOT `T <: Real`: `Symbolics.Num` subtypes `Real` and answers no comparison.
using ..Elliptic: is_hard_numeric

import ..Elasticity: Ellipsoid, hill_tensor
import ..Cracks
import ..Core: inverse_property_contribution, delta_inverse_property,
    inverse_and_property_contribution
import ..LayeredSpheres
import ..LayeredSpheroids
import ..LayeredEllipsoids
import ..LayeredCylinders
import ..LayeredSpheres: layer_property_average, layer_inverse_property_average

include("amounts.jl")            # volume fraction, crack density, closure of the fractions
include("phase_options.jl")      # symmetrize options, distribution shapes
include("rve.jl")
include("rve_queries.jl")        # accessors, validation, display
include("symmetrize.jl")
include("orientation.jl")
include("scheme_types.jl")
include("matrix_role.jl")
include("average_domain.jl")
include("homogenize.jl")
include("contribution_helpers.jl")
include("voigt.jl")
include("reuss.jl")
include("dilute.jl")
include("dilute_dual.jl")
include("mori_tanaka.jl")
include("maxwell.jl")
include("pcw.jl")
include("self_consistent.jl")
# Needs `_sc_solid_averages` (self_consistent.jl) and `TensND.sqnorm`, hence its
# position after every scheme body it decomposes.
include("crack_families.jl")
include("fracture_permeability.jl")
include("trajectory.jl")
include("differential.jl")
include("concentrations.jl")
include("parameters.jl")
include("sensitivities.jl")
include("second_moments.jl")
include("layer_parameters.jl")

# ── Exports ────────────────────────────────────────────────────────────────
# Data model
export AbstractAmount, VolumeFraction, CrackDensity, Remainder
export AbstractFractionClosure, StrictFractions, ComplementFraction, RescaledFractions
export remainder_phase_name, remainder_volume_fraction, phase_names
export AbstractDistributionShape, UniformDistribution
export AbstractSymmetrize, NoSymmetrize, IsoSymmetrize, TISymmetrize
export AbstractHomogenizationCell, Homogenized, NestedParameter, nested
export Phase, RVE
export add_phase!
export inclusion_phase_names
export phase_property, phase_property_raw
export validate_cell
export volume_fraction, crack_density
export phase_symmetrize
export validate_rve, promote_rve
export best_fit_ti, best_fit_iso, best_fit_ortho
export polar_orientation_bins

# Schemes
export HomogenizationScheme
export Voigt, Reuss, Laminated, Dilute, DiluteDual, MoriTanaka, Maxwell, PonteCastanedaWillis
export SelfConsistent, AsymmetricSelfConsistent
export ClusterModel, EquivalentInclusion, MultipoleExpansion
export AndersonDefault, NewtonDefault, AutoNonlinear
export DifferentialTrajectory, Proportional, Sequential, CustomPath, Path, DifferentialScheme

# Entry point
export homogenize, differential_path
export ConcentrationTensors, concentration_tensors
export levin_free_gradient, levin_preflux, levin_free_strain, levin_prestress
export crack_family_compliances, crack_family_residual
export fracture_permeability

# Sensitivities: parameter lenses, ForwardDiff wrappers, second moments
export AbstractParameter, AmountParameter, AbstractPropertyParameter, PropertyParameter,
    PropertyDirection, GeometryParameter, DistributionShapeParameter
export amount, property, geometry, shape_param, layer_param
export LayerParameter, LayerDirection
export get_param, set_param, get_coefficient, set_coefficient
export derivative, gradient, jacobian, sensitivity, second_moment

end # module

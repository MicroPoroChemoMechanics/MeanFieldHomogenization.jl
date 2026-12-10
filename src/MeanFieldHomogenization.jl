"""
    MeanFieldHomogenization

Julia package for mean-field homogenization of heterogeneous materials.

`MeanFieldHomogenization` unifies the computation of Hill polarization tensors for
ellipsoidal inhomogeneities, crack opening displacement (COD) tensors, stress
and displacement intensity factors, homogenization schemes over representative
volume elements (RVEs), and aging viscoelastic constitutive laws, sharing a
common abstraction for inclusions, algorithms, and material symmetry classes.

# Sub-modules

- `MeanFieldHomogenization.Elliptic`     — type-generic Legendre and Carlson elliptic
  integrals (`ForwardDiff`- and `Sym`-compatible).
- `MeanFieldHomogenization.Core`         — abstractions (`AbstractInclusion`,
  `AbstractAlgorithm`, `MaterialSymmetry`), shared numerics
  (Green / Newton kernels, Masson-style residue, DECUHR integrand), modulus
  extractors, and central dispatch.
- `MeanFieldHomogenization.Elasticity`   — Hill polarization for ellipsoidal inclusions
  and infinite cylinders (2D / 3D, isotropic and anisotropic matrix).
- `MeanFieldHomogenization.Cracks`       — COD tensors, compliance contributions, SIF
  and DIF for elliptic and ribbon cracks.
- `MeanFieldHomogenization.Conductivity` — 2nd-order Hill tensor for conductivity /
  diffusion problems.
- `MeanFieldHomogenization.Interactions` — two-inclusion interaction tensors
  ``\\mathbb{T}^{ab}``, the shared ingredient of the N-body schemes (equivalent inclusion
  method, cluster model): closed forms for ball and disk pairs, multipole
  expansion for general ellipsoids, and periodic lattice sums.
- `MeanFieldHomogenization.LayeredSpheres`   — `n`-layer composite spheres with five
  interface types, volume-average and pointwise concentration.
- `MeanFieldHomogenization.LayeredSpheroids` — `n`-layer confocal spheroids in
  conduction, with imperfect interfaces, and in elasticity, with perfect ones.
- `MeanFieldHomogenization.LayeredEllipsoids` — `n`-layer confocal ellipsoids of
  three unequal axes in conduction.
- `MeanFieldHomogenization.Schemes`      — RVEs, amounts, symmetrization and the
  homogenization schemes themselves (dilute, Mori–Tanaka, self-consistent,
  PCW, Maxwell, differential).
- `MeanFieldHomogenization.Poromechanics`  — poroelastic upscaling of a saturated
  medium with a homogeneous solid phase: Biot tensor and modulus, drained ↔
  undrained conversion, Skempton tensor, effective stresses. A post-processor
  of a homogenized stiffness, not a scheme.
- `MeanFieldHomogenization.Viscoelasticity`  — linear viscoelasticity by two approaches:
  the aging time-domain one through Volterra operators (`homogenize_alv`), and
  the non-aging Laplace-Carson one (`homogenize_lc`), with a catalog of
  rheological models, numerical Laplace inversion, and the exact Kelvin ↔
  Maxwell conversion joining them.
- `MeanFieldHomogenization.CustomInclusions` — the user-defined inclusion interface:
  `CustomInclusion` and `check_inclusion_interface`.
- `MeanFieldHomogenization.Brinkman` — Brinkman inhomogeneities (sphere, cylinder,
  layer, coated sphere) for the Stokes-to-Darcy homogenization of the permeability.
- `MeanFieldHomogenization.FiniteElements`   — inclusions whose response comes out of a
  finite-element resolution of the Eshelby problem (`FEEllipticCrack`,
  `FEExcenteredSphere`); the discretization comes from a backend extension,
  `MeanFieldHomogenizationFerriteExt` or `MeanFieldHomogenizationGridapExt`.
- `MeanFieldHomogenization.NeuralInclusions` — inclusions whose response comes out of a
  trained neural network (`NeuralHillInclusion`, `NeuralConcentrationInclusion`),
  together with the sampling and fitting machinery; the optimizer comes from
  `MeanFieldHomogenizationLuxExt`, evaluation needs no extra dependency.
- `MeanFieldHomogenization.Constitutive` — the package **as a constitutive law at
  each Gauss point** of a structural finite-element computation, the role an
  MFront behavior or an Abaqus UMAT plays: `material_response`, per-point
  internal state, consistent tangent, and the `Tensors.jl` bridge. The mirror
  image of `FiniteElements` — there the finite elements are inside MFH, here MFH
  is inside the finite-element code.

# Shared generic interface

```julia
hill_tensor(ell::AbstractEllipsoidalInclusion, C₀; method=:auto, ...)
cod_tensor(crack::AbstractCrack, C₀; method=:auto, ...)
inverse_property_contribution(crack, C₀; method=:auto, ...)    # returns H (or R)
delta_inverse_property(crack, H, ε)                             # ΔS = factor · ε · H
delta_inverse_property(crack, R, ε)                            # ΔR = factor · ε · R
sif(crack, C₀, Σ; method=:auto, ...)
dif(crack, C₀, Σ; method=:auto, ...)
```

All high-level entry points share the same algorithmic traits
(`Analytical`, `Residue`, `DECUHR`) and the same material-symmetry dispatch
rules. See the developer documentation (`docs/src/developer/`) for guidance
on extending the package with new inclusions, algorithms or schemes.
"""
module MeanFieldHomogenization

using TensND

include("Elliptic/Elliptic.jl")
include("Core/Core.jl")
include("Elasticity/Elasticity.jl")
include("Cracks/Cracks.jl")
include("Conductivity/Conductivity.jl")
# `Interactions` needs the ellipsoid types and `hill_tensor` from `Elasticity`
# and the 2nd-order kernels registered by `Conductivity`, and is needed in turn
# by the N-body schemes — so it sits between the two.
include("Interactions/Interactions.jl")
include("LayeredSpheres/LayeredSpheres.jl")
include("LayeredSpheroids/LayeredSpheroids.jl")
include("LayeredEllipsoids/LayeredEllipsoids.jl")
include("LayeredCylinders/LayeredCylinders.jl")
include("Schemes/Schemes.jl")
# `Laminates` sits between `Schemes` and `Viscoelasticity`: it extends
# `_evaluate` and uses `HomogenizationScheme`/`Laminated`/`Voigt`/`Reuss` from
# the former, and the latter needs `Laminate` for the aging-viscoelastic
# multilayer.
include("Laminates/Laminates.jl")
# `Assemblies` follows the same pattern as `Laminates`: the scheme *types* are
# declared in `Schemes`, their kernels live here with the cell they act on.
include("Assemblies/Assemblies.jl")
# `ExcenteredSpheres` shares the bookkeeping of the solutions of the Lamé
# equation, and the polarization of their dipoles, with the multipole expansion
# of `Assemblies`.
include("ExcenteredSpheres/ExcenteredSpheres.jl")
# `Poromechanics` is a *post-processor* of a homogenized stiffness, not a
# scheme: it only needs `Schemes` for the RVE convenience layer, and adds no
# `_evaluate` method. Placed here so the poroelastic parameters are available
# to the Gauss-point constitutive laws further down.
include("Poromechanics/Poromechanics.jl")
include("Viscoelasticity/Viscoelasticity.jl")
# `Seismic` reads homogenized cells and hands their stiffness and density to the
# waves of TensND: a post-processor, after the schemes and the poromechanics.
include("Seismic/Seismic.jl")

using .Elliptic
using .Core
using .Elasticity
using .Cracks
using .Conductivity
using .Interactions
using .LayeredSpheres
using .LayeredSpheroids
using .ExcenteredSpheres
using .LayeredEllipsoids
using .LayeredCylinders
using .Schemes
using .Laminates
using .Assemblies
using .Poromechanics
using .Viscoelasticity
using .Seismic

# ─── Concentration + contribution (top-level: need all sub-module APIs) ──────
# Every generic is declared in `Core`; sub-modules (and user code) extend them
# via qualified imports so that all methods attach to the same canonical
# function.
import .Core: gradient_gradient_concentration, flux_gradient_concentration,
    gradient_flux_concentration, flux_flux_concentration, property_contribution,
    inverse_property_contribution, delta_property, delta_inverse_property,
    concentration_and_contribution, concentration_and_flux_average,
    inverse_and_property_contribution, is_homogeneous_inclusion, harmonic_response
import .Core: strain_strain_concentration, stress_strain_concentration,
    strain_stress_concentration, stress_stress_concentration, stiffness_contribution,
    compliance_contribution, conductivity_contribution, resistivity_contribution,
    delta_stiffness, delta_compliance, delta_conductivity, delta_resistivity
import .Elasticity: hill_tensor

include("concentration.jl")
include("contribution.jl")

# ─── Sub-modules that build on the generic algebra above ────────────────────
# `Superspheres` holds the shape family itself; the finite-element cell that
# solves one lives in `FiniteElements` with the other two cell families, so
# the shapes must be in scope first.
include("Superspheres/Superspheres.jl")
include("CustomInclusions/CustomInclusions.jl")
# Brinkman inclusions: the Stokes-to-Darcy auxiliary problems, entered through
# the custom-inclusion contract above.
include("Brinkman/Brinkman.jl")
# Toroidal inclusions: series of toroidal harmonics in the chart of TensND,
# entered through the same contract.
include("ToroidalInclusions/ToroidalInclusions.jl")
# Holes of the plane given by a conformal map, through the same contract.
include("ConformalHoles/ConformalHoles.jl")
include("FiniteElements/FiniteElements.jl")
include("NeuralInclusions/NeuralInclusions.jl")
# `GaussianApproximation`: cracks and heterogeneities of arbitrary shape, their
# integral equations solved on a regular grid of Gaussians. It reuses the
# response cache of `FiniteElements`.
include("GaussianApproximation/GaussianApproximation.jl")
# `Constitutive` turns a whole cell + scheme into a Gauss-point material law, so
# it comes after every inclusion family a microstructure may hold. It is the
# mirror image of `FiniteElements`: there the FE code is inside MFH, here MFH is
# inside the FE code.
include("Constitutive/Constitutive.jl")
# `MaterialLaws` writes constitutive laws as materials of that same contract, so
# it comes right after it.
include("MaterialLaws/MaterialLaws.jl")

using .Superspheres
using .CustomInclusions
using .Brinkman
using .ToroidalInclusions
using .ConformalHoles
using .FiniteElements
using .NeuralInclusions
using .GaussianApproximation
using .Constitutive
using .MaterialLaws


# ── Abstractions ─────────────────────────────────────────────────────────────
export AbstractInclusion, AbstractEllipsoidalInclusion, AbstractCrack
export AbstractLayeredInclusion, AbstractCustomInclusion
export AbstractAlgorithm, Analytical, Residue, DECUHR, NestedQuadGK,
    CylinderQuadrature, Multipole
export MaterialSymmetry, IsotropicSym, TransverselyIsotropicSym,
    OrthotropicSym, GeneralAnisotropicSym
export material_symmetry, dimension, admits_dimension, inclusion_basis, shape_trait, shape_tensor
export eshelby_tensor, second_hill_tensor
export green_gradient_iso, dipole_displacement_iso, green_operator_iso
export green_gradient_iso2, dipole_temperature_iso
export green_operator_aniso, green_operator, green_function_aniso
export gauss_legendre_nodes

# ── Two-inclusion interaction tensors (EIM / cluster model ingredient) ───────
export interaction_tensor, self_interaction_tensor
export lattice_interaction_tensor, periodic_images

# ── Elasticity ───────────────────────────────────────────────────────────────
export Ellipsoid, Spheroid, Sphere, Circle
export EllipsoidShape, Spherical, Prolate, Oblate, Triaxial, Circular, Elliptic
export Cylinder, CylindricalShape, CircularCylindrical, EllipticCylindrical
export newton_potential_3d_cylinder
export tens_IA, tens_UA, tens_VA
export hill_tensor
export surface_stiffness, equivalent_particle
export cubic_residual, CubicSym
export k_mu, iso_stiffness, E_nu, iso_stiffness_E_nu
export hoenig_params, hoenig_stiffness

# ── Cracks ───────────────────────────────────────────────────────────────────
export CrackShape, Penny, EllipticShape, Ribbon
export EllipticCrack, RibbonCrack, PennyCrack
export ConductiveCrack, fracture_conductivity, with_conductivity
export crack_basis, aspect_ratio, semi_major, semi_minor, crack_normal
export cod_tensor, B_tensor
export cod_from_compliance, compliance_from_cod
export crack_density_factor
export crack_density_tensors, dilute_crack_compliance
export sif, dif, sif_from_dif
export rice_cod_tensor, CircularFronts, AnnularCrack, RiceCrack, ArcShape, CircularArcCrack
export saturn_ring_compliance

# ── Custom (user-defined) inclusions ─────────────────────────────────────────
export CustomInclusion, CustomShape, check_inclusion_interface
export BrinkmanMedium, BrinkmanPorous, BrinkmanFluid, BrinkmanSolid
export BrinkmanForm, ResistanceForm, PermeabilityForm
export AbstractBrinkmanInclusion, BrinkmanSphere, BrinkmanCylinder, BrinkmanLayer, BrinkmanCoatedSphere
export InsulatingTorus, ToroidalShape
export ConformalHole, ConformalShape, polygon_map, contour_stress, matrix_stress

# ── Finite-element inclusions (need a backend extension) ─────────────────────
export FECache, fe_assembly_count, fe_reset!, fe_available_gb
export FEBackend, AutoBackend, FerriteBackend, GridapBackend
export FEEllipticCrack, FEMeshOptions, fe_cod_breakdown, fe_mesh_report
export FEExcenteredSphere, FEAxiMeshOptions
export FECellMeshOptions, fe_cell_size_estimate
export FESupershapePore, SupershapePoreShape, has_surrogate, pore_shape_params
export check_nested_spheroids, axi_layer_set
export FEAxiLayeredSpheroid, LayeredSpheroidShape, layer_volumes, layer_fractions
export fe_cell_concentration, fe_cell_mesh_report
export fe_cell_curved_volume, fe_cell_meshed_volume
export fe_axi_concentration, fe_axi_breakdown, fe_axi_mesh_report
export FEAxiSupershapePore, AxiSupershapePoreShape
export fe_axi_pore_concentration, fe_axi_pore_breakdown, fe_axi_pore_mesh_report

# ── Neural-network (surrogate) inclusions ────────────────────────────────────
export NeuralHillInclusion, NeuralConcentrationInclusion, NeuralShape
export NeuralSurrogate, Provenance, worst_error
export save_surrogate, load_surrogate, model_path, shipped_models
export HillISO, HillTI, HillOrtho, HillISO2, HillTI2
export GradientConcentrationTI, FluxConcentrationTI, GradientConcentrationCubic, GradientConcentrationISO2, GradientConcentrationTI2

# ── Superspherical and superspheroidal morphologies ──────────────────────────
export AbstractSuperShape, Supersphere, Superspheroid
export shape_exponent, is_concave, is_convex, is_sphere
export has_coordinate_mirrors, check_coordinate_mirrors
export level_set, radial_distance, surface_point, outward_normal
export diagonal_radius, edge_radius, bounding_radius, inner_radius
export shape_volume, projected_area, equivalent_sphere_radius
export TriSurface, node_count, triangle_count
export octant_patch, unit_octahedron, project_to_shape!, shape_surface, relax_surface!
export mesh_area, mesh_volume, edge_lengths, mesh_quality
export boundary_chains, patch_corners
# ── Arbitrary shapes by Gaussian approximation ───────────────────────────────
export GaussianGrid, gaussian_generator, saturation_error, QuasiInterpolant, quasi_interpolate
export AbstractRegion, bounding_box, measure, inside_nodes, coverage
export Ellipse, Disk, Superellipse, Rectangle, StarShape, Polygon, Annulus
export Region, PixelRegion, UnionRegion, IntersectionRegion, DifferenceRegion
export edge_rule, ContourShape, PlanarCrack, crack_area, crack_opening, opening_surface
export Torus, GaussianInclusion, inclusion_volume

export DimensionlessHill, AnchoredHill, AffineHill
export SampleBox, Dataset, generate_dataset, fit_scaling
export TrainingOptions, train_surrogate, assemble_surrogate
export validate_surrogate, report_surrogate, component_labels

# ── Concentration & contribution (Eshelby dilute, Kachanov-Sevostianov) ───────
export gradient_gradient_concentration, flux_gradient_concentration, gradient_flux_concentration, flux_flux_concentration
export harmonic_response
export gradient_gradient_concentration, flux_gradient_concentration
export gradient_flux_concentration, flux_flux_concentration
export property_contribution, inverse_property_contribution
export delta_property, delta_inverse_property
export strain_strain_concentration, stress_strain_concentration
export strain_stress_concentration, stress_stress_concentration
export stiffness_contribution, compliance_contribution
export conductivity_contribution, resistivity_contribution
export delta_stiffness, delta_compliance, delta_conductivity, delta_resistivity
export is_homogeneous_inclusion

# ── LayeredSphere (Hervé-Zaoui / Hervé-Luanco / Gurtin-Murdoch / Kapitza) ────
export LayeredSphere, AbstractInterface, PerfectInterface
export GradedLayer, PowerLawLayer
export SpringInterface, MembraneInterface
export spring_compliances, spring_stiffnesses, interface_transfer
export KapitzaInterface, SurfaceConductiveInterface
export layer_count, layer_radius, layer_modulus, layer_interface,
    layer_volume_fraction, outer_radius
export graded_layers
export layer_gradient_average, sphere_gradient_average, cumulative_strain_average
export layer_flux_average, sphere_flux_average
export layer_strain_average, sphere_strain_average
export layer_stress_average, sphere_stress_average
# Pointwise fields.  Declared in `LayeredSpheres` and extended by
# `LayeredSpheroids`, hence listed once, here — see the `Laminates` note below
# for the same arrangement applied to `layer_count` & friends.
export layer_index
export LayeredSphereFields, LayeredSphereTransportFields
export region_stiffness, shell_concentration
export local_gradient_gradient_concentration, local_flux_gradient_concentration,
    local_gradient_flux_concentration, local_flux_flux_concentration
export local_gradient, local_flux, local_displacement, local_temperature
export local_strain_strain_concentration, local_stress_strain_concentration,
    local_strain_stress_concentration, local_stress_stress_concentration
export local_strain, local_stress

# ── LayeredCylinder (multi-coated fiber, transversely isotropic coaxial layers)
export LayeredCylinder, LayeredCylinderFields, LayeredCylinderTransportFields
export cylinder_gradient_average, cylinder_flux_average,
    cylinder_strain_average, cylinder_stress_average

# ── LayeredSpheroid (Barthélémy-Bignonnet confocal spheroid, conduction and elasticity)
export LayeredSpheroid, layered_spheroid_from_fractions, confocal_layer_radii
# ── ExcenteredSphere (nested spheres of different centers, series of solid harmonics)
export ExcenteredSphere, excentered_dipole, excentered_conduction_solve
export excentered_elasticity_solve, excentered_strain_and_polarization
# ── LayeredEllipsoid (confocal ellipsoid of three unequal axes, conduction)
export LayeredEllipsoid, layered_ellipsoid_from_fractions
export layer_q, layer_semiaxes, outer_semiaxes
export spheroid_state_sequence, spheroid_ba_ratios
# Elastic case I (axisymmetric): Papkovich–Neuber in the confocal chart.
export AxisymmetricCase, spheroid_elastic_coefficients, spheroid_core_strain
export TransverseShearCase, LongitudinalShearCase, spheroid_strain_concentration
export LayeredSpheroidTransportFields

# ── Elliptic integrals (type-generic) ────────────────────────────────────────
export ell_K, ell_E, ell_F, ell_RF, ell_RD

# ── Schemes : RVE + amounts + distribution shape + symmetrize ───────────────
export AbstractAmount, VolumeFraction, CrackDensity, Remainder
export AbstractFractionClosure, StrictFractions, ComplementFraction, RescaledFractions
export remainder_phase_name, remainder_volume_fraction, phase_names
export AbstractDistributionShape, UniformDistribution
export AbstractSymmetrize, NoSymmetrize, IsoSymmetrize, TISymmetrize
export isotropify, transverse_isotropify
export ti_average_mandel, iso_average_mandel
export best_fit_ti, best_fit_iso, best_fit_ortho
export polar_orientation_bins
export Phase, RVE
export add_phase!
export inclusion_phase_names
export phase_property, phase_property_raw
export volume_fraction, crack_density
export phase_symmetrize
export validate_rve, promote_rve

# ── The homogenization cell contract + declarative multiscale chaining ──────
export AbstractHomogenizationCell, validate_cell
export Homogenized, NestedParameter, nested

# ── Laminates : the periodic multilayer cell ────────────────────────────────
export Laminate, Layer, add_layer!
export layer_names, layer_property, layer_property_raw
export layer_thickness
export laminate_period, laminate_basis, laminate_normal
export validate_laminate
# `layer_count`, `layer_interface` and `layer_volume_fraction` are NOT re-listed
# here: `Laminates` extends the `LayeredSpheres` generics rather than declaring
# rival bindings, so the exports above the LayeredSphere block already cover a
# laminate. The volume fraction of a layer is `layer_volume_fraction` and the
# interface on top of it is `layer_interface`; `layer_fraction` and
# `laminate_interface` were exported here for a while and are defined nowhere.
export AnisotropicSpringInterface, AnisotropicMembraneInterface
export AnisotropicSurfaceConductiveInterface
export laminate_hill
export layer_strain_concentration, layer_stress_concentration
export layer_gradient_concentration, layer_flux_concentration
export interface_jump
export ThicknessParameter, InterfaceParameter, thickness, interface_param

# ── Assemblies : the positional cell of the N-body schemes ──────────────────
export ParticleAssembly, Particle
export AbstractAssemblyBoundary, MixedBC, PeriodicBox, box_periods, InterfacedEllipsoid
export add_matrix!, add_particle!
export matrix_property, matrix_volume_fraction
export particle_names, particle, particle_center, particle_geometry
export particle_property, particle_family, family_labels
export particle_volume, particle_volume_fraction, inclusion_volume_fraction
export assembly_volume, validate_assembly
export cubic_lattice, random_assembly, max_packing_fraction
export eim_bound_type, eim_polarizations, cluster_concentrations
export multipole_coefficients, MultipoleCoefficients
export CenterParameter, RadiusParameter, center_param, radius_param

# ── Schemes : scheme types + entry point ─────────────────────────────────────
export HomogenizationScheme
export Voigt, Reuss, Laminated, Dilute, DiluteDual, MoriTanaka, Maxwell, PonteCastanedaWillis
export SelfConsistent, AsymmetricSelfConsistent
export ClusterModel, EquivalentInclusion, MultipoleExpansion
export AndersonDefault, NewtonDefault, AutoNonlinear
export DifferentialTrajectory, Proportional, Sequential, CustomPath, Path, DifferentialScheme
export homogenize, differential_path
export HillCache, with_hill_cache
export ConcentrationTensors, concentration_tensors
export levin_free_gradient, levin_preflux, levin_free_strain, levin_prestress
export crack_family_compliances, crack_family_residual
export fracture_permeability

# ── Schemes : sensitivities (autodiff via ForwardDiff strong dependency) ────
export AbstractParameter, AmountParameter, AbstractPropertyParameter, PropertyParameter,
    PropertyDirection, GeometryParameter, DistributionShapeParameter
export amount, property, geometry, shape_param, layer_param
export LayerParameter, LayerDirection
export get_param, set_param, get_coefficient, set_coefficient
export derivative, gradient, jacobian, sensitivity, second_moment

# ── Poromechanics : Biot tensor / modulus, drained ↔ undrained ──────────────
export terzaghi_stress, biot_effective_stress
export biot_tensor, inverse_biot_modulus, biot_modulus, poroelastic_parameters
export undrained_stiffness, drained_stiffness, skempton_tensor
export pore_volume_fraction, pore_pressure_tensor, squirt_flow

# ── Seismic: what the waves see of a cell ────────────────────────────────────
export average_density, slip_compliance, fracture_compliance, linear_slip_change, fractured_stiffness,
    orthogonal_fracture_compliances

# ── Viscoelasticity (ALV) ────────────────────────────────────────────────────
export AbstractViscoLaw, ViscoLaw, VALID_VISCO_MODES
export SampledViscoLaw, operator_law, precipitated, dissolved
export TimeGrid, time_grid, VolterraOperator, TimeHistory, DenseClass, ScalarClass, convert_class, operator_value
export visco_mode, visco_eval
export maxwell_relaxation, kelvin_creep, maxwell_iso, kelvin_iso, heaviside_law
export trapezoidal_matrix
export volterra_inverse, volterra_product, volterra_divide, volterra_left_divide
export iso_params_from_blocks, iso_blocks_from_params
export hill_kernel, second_hill_kernel
export dilute_concentration_alv, dilute_contribution_alv
export voigt_alv, reuss_alv, dilute_alv, dilute_dual_alv
export mori_tanaka_alv, maxwell_alv
export self_consistent_alv, asymmetric_self_consistent_alv,
    pcw_alv, differential_alv
export bulk_concentration_alv, bulk_state_seq_alv, shear_concentration_alv
export gradient_gradient_concentration_alv, property_contribution_alv, gradient_concentration_alv
export strain_strain_concentration_alv, stiffness_contribution_alv, conductivity_contribution_alv
export flux_gradient_concentration_alv
export LayeredSphereALVFields, LayeredCylinderALVFields, local_gradient_gradient_concentration_alv,
    local_flux_gradient_concentration_alv, local_displacement_alv, local_temperature_alv
export self_consistent_alv_order2
export homogenize_alv, has_visco_property
export iso_order2_params_from_blocks, iso_order2_blocks_from_params
export hill_kernel_order2, second_hill_kernel_order2
export voigt_alv_order2, reuss_alv_order2, dilute_alv_order2,
    dilute_dual_alv_order2, mori_tanaka_alv_order2, maxwell_alv_order2
export dilute_concentration_alv_order2, dilute_contribution_alv_order2
export homogenize_alv_order2
export cod_kernel_alv, inverse_property_contribution_alv, delta_inverse_property_alv
export property_contribution_alv_at, delta_property_alv
export compliance_contribution_alv, resistivity_contribution_alv, delta_compliance_alv
export stiffness_contribution_alv_at, delta_stiffness_alv

# ── Viscoelasticity (Laplace-Carson, non-aging) ────────────────────────────
export AbstractLaplaceInversion, GaverStehfest, FixedTalbot, TalbotTrefethen, DeHoog
export DEFAULT_INVERSION
export inverse_laplace, inverse_carson, inverse_carson_rate
export AbstractRheology, AbstractTensorRheology
export carson_relaxation, carson_creep, relaxation, creep, complex_modulus
export storage_modulus, loss_modulus, loss_factor
export glassy_modulus, equilibrium_modulus, is_fluid, default_inversion
export PronyRelaxation, PronyCreep, PRONY_MERGE_TOL, PRONY_FLUID_TOL
export maxwell_to_kelvin, kelvin_to_maxwell
export prony_fit_relaxation, prony_fit_creep
export Spring, Dashpot, MaxwellUnit, KelvinUnit
export relaxation_time, retardation_time
export zener_maxwell, zener_kelvin, burgers
export ScottBlair, FractionalMaxwell, FractionalKelvin, FractionalZener, Rabotnov
export HuetSayegh, Model2S2P1D, creep_kernel, carson_creep_kernel, creep_kernel_law
export LogarithmicCreep
export AbstractIsoPairing, BulkShear, YoungPoisson, IsoRheology
export iso_rheology, iso_rheology_E_nu
export homogenize_lc

# ── Constitutive : MFH as a Gauss-point law inside an FE code ───────────────
export AbstractMFHMaterial, AbstractMaterialState, NoState
export MaterialResponse, stress, tangent, state
export initial_state, material_response
export gradient_names, flux_names, tangent_blocks, transport_property
export check_material_interface, probe_gradients
export HomogenizedElastic, stiffness
export MicrocrackedMaterial, CrackedState, open_set, apertures
export FracturedPoroelasticRock, PoroFracturedState, conductivities, fluid_content
export MaterialCache, cached!, cache_stats, reset_cache!
export plane_strain_response
export to_tensors, from_tensors
export voigt_stress, voigt_strain, stress_from_voigt, strain_from_voigt

# ── MaterialLaws : constitutive laws at a material point ────────────────
export AbstractPointLaw, ResidualLaw, PotentialLaw, PointState
export kinematics, SmallStrain, state_layout, gradient_layout, flux_layout, law_parameters
export Mandel, identity_mandel, trace_mandel, deviator, von_mises, equivalent_strain
export AbstractLocalAlgorithm, LocalNewton, LocalIntegrationError, point_update
export LinearElasticity, PowerLawElasticity, MaxwellViscoelasticity, BiotPoroelasticity
export NortonViscoplasticity, PerzynaViscoplasticity, J2Plasticity, CrystalViscoplasticity, slip_systems
export LoadingPath, point_response, PointResponse, PointDriverError
export NonlinearHomogenized, SecantMethod, ClassicalSecant, ModifiedSecant, secant_moduli
export CrackGrowthDamage, CrackGrowthResistance
export ClosingCrackPoroelasticity, ExponentialClosure
export DruckerPrager, Heterogeneities, Pores, RigidInclusions, FrictionalComposite, limit_stress
export AbstractPhaseComposite, UniformStrain, UniformStress
export PolycrystalModel, TaylorModel, KronerModel, BerveillerZaouiModel, HillModel, Polycrystal, PolycrystalState, grain_states
export PowerLawCrystal, crystal_strain_rate, TangentModel, AnisotropicTangentModel, ViscoplasticPolycrystal, flow_stress
export IncrementalTangent, AffineComposite, SecondOrderComposite, AffineEVPComposite, AffineEVPState, QuasiElasticComposite, QuasiElasticState
export QuadratureStates, commit!, rollback!
export ModelingHypothesis, ThreeD, PlaneStrain, Axisymmetric, mandel_strain, volume_weight
export quasistatic!, GlobalNewtonError, material_element!, material_system, write_material_vtk, update_points!

# ── MFH Studio launcher ──────────────────────────────────────────────────────
export mfhstudio

# ── MFH Studio (`src/Studio`) ────────────────────────────────────────────────
# Last, since its code generation and its views read the whole package.
include("Studio/Studio.jl")
using .Studio: mfhstudio

end # module

# [Essentials](@id api-essentials)

The functions most scripts need, grouped by the object they apply to. Each
name links to its description, and each section to the pages that explain the
object: the manual for the calls, the theory for the definitions. The whole
interface is in the other pages of this chapter, presented in the
[API overview](@ref api-index) and listed in the [full index](@ref api-full-index).

Names follow one rule. A function that reads something is the noun of what it
returns (`hill_tensor`, `volume_fraction`); a function that acts is a verb
(`homogenize`, `add_phase!`, with `!` when it modifies its first argument).
The tensors are those of TensND, whose own essentials are in
[its documentation](https://MicroPoroChemoMechanics.github.io/TensND.jl/stable/api/essentials).

## An inclusion

```@example essentials
using MeanFieldHomogenization
C₀ = iso_stiffness(30.0, 10.0)                 # bulk and shear moduli of the matrix
P = hill_tensor(Ellipsoid(1.0), C₀)            # a sphere
k_mu(inv(P))
```

Explained in [Choosing an inclusion](@ref man-choosing-inclusion) and
[Ellipsoidal inclusions](@ref man-ellipsoidal-inclusions); the definitions in
[The Eshelby inclusion problem](@ref th-eshelby-problem),
[Hill polarization tensors](@ref th-hill-tensors) and
[Concentration and contribution tensors](@ref th-concentration); every
function in the API pages [Elasticity](elasticity.md) and
[Concentration tensors](concentration.md).

| To | Call |
| :--- | :--- |
| build an ellipsoid, a spheroid, a cylinder | [`Ellipsoid`](@ref), [`Spheroid`](@ref), [`Cylinder`](@ref) |
| compute its Hill and Eshelby tensors in a reference medium | [`hill_tensor`](@ref), [`eshelby_tensor`](@ref) |
| compute the strain or the stress it carries, alone in the matrix | [`strain_strain_concentration`](@ref), [`stress_strain_concentration`](@ref) |
| compute what it adds to the stiffness or the compliance | [`stiffness_contribution`](@ref), [`compliance_contribution`](@ref) |

## A crack

```@example essentials
B = cod_tensor(PennyCrack(1.0), C₀)            # opening per unit stress, normal along e₃
B[3, 3], B[1, 1]                               # normal and tangential
```

Explained in [Cracks](@ref man-cracks); the definitions in
[Crack opening displacement and compliance](@ref th-cod-tensors) and
[Cracks seen as fractures](@ref th-fracture-compliance); every function in
[the API of the cracks](cracks.md).

| To | Call |
| :--- | :--- |
| build a circular, an elliptic, a ribbon crack | [`PennyCrack`](@ref), [`EllipticCrack`](@ref), [`RibbonCrack`](@ref) |
| compute its opening tensor in a reference medium | [`cod_tensor`](@ref) |
| read its normal, its semi-axes, its aspect ratio | [`crack_normal`](@ref), [`semi_major`](@ref), [`semi_minor`](@ref), [`aspect_ratio`](@ref) |
| compute its stress intensity factors | [`sif`](@ref) |
| give a family of cracks its amount in a cell | [`CrackDensity`](@ref) |

## A layered inclusion

Explained in [Layered inclusions](@ref man-layered); the definitions in
[Layered spheres and cylinders: the radial problem](@ref th-radial-problems);
every function in the API pages [Layered sphere](layered_sphere.md),
[Layered cylinder](layered_cylinder.md) and
[Layered spheroid](layered_spheroid.md).

| To | Call |
| :--- | :--- |
| build a layered sphere, cylinder or spheroid | [`LayeredSphere`](@ref), [`LayeredCylinder`](@ref), [`LayeredSpheroid`](@ref) |
| put an imperfect interface between two layers | [`SpringInterface`](@ref), [`MembraneInterface`](@ref), [`KapitzaInterface`](@ref) |
| read the number of layers, a radius, the layer that holds a radius | [`layer_count`](@ref), [`layer_radius`](@ref), [`layer_index`](@ref) |

## A cell and its phases

```@example essentials
rve = RVE()
add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C₀); fraction = :rest)
add_phase!(rve, :I, Ellipsoid(1.0), Dict(:C => iso_stiffness(60.0, 20.0)); fraction = 0.2)
phase_names(rve), volume_fraction(rve, :M)
```

Explained in [Homogenization schemes](@ref man-schemes); every function in
[the API of the schemes](schemes.md).

| To | Call |
| :--- | :--- |
| build a cell and add a phase to it | [`RVE`](@ref), [`add_phase!`](@ref) |
| read the names of its phases, a property of a phase | [`phase_names`](@ref), [`phase_property`](@ref) |
| read the amount of a phase | [`volume_fraction`](@ref), [`crack_density`](@ref) |
| check the cell before a computation | [`validate_rve`](@ref) |

## A scheme and its estimate

```@example essentials
k_mu(homogenize(rve, MoriTanaka(), :C))
```

Explained in [Homogenization schemes](@ref man-schemes) and the tutorial
[A first homogenization](@ref tut-first-estimate); what each scheme assumes in
[Homogenization schemes](@ref th-homogenization); every function in
[the API of the schemes](schemes.md).

| To | Call |
| :--- | :--- |
| choose a bound | [`Voigt`](@ref), [`Reuss`](@ref) |
| choose an estimate with a matrix | [`Dilute`](@ref), [`MoriTanaka`](@ref), [`Maxwell`](@ref), [`PonteCastanedaWillis`](@ref), [`DifferentialScheme`](@ref) |
| choose an estimate without a matrix | [`SelfConsistent`](@ref) |
| compute the effective property of a cell | [`homogenize`](@ref) |
| compute the average strain or stress of each phase | [`concentration_tensors`](@ref) |

The same calls serve the conduction, with a property `:K` of order 2
([Conductivity](@ref man-conductivity), [Extension to conductivity](@ref th-conductivity)).

## A parameter and the derivatives along it

```@example essentials
dC = derivative(rve, MoriTanaka(), amount(:I))     # ∂ℂ/∂f of the inclusions
dC[1, 1, 1, 1], dC[1, 2, 1, 2]
```

Explained in [Sensitivities](@ref man-sensitivities) and the tutorial
[Derivatives and sensitivities](@ref tut-sensitivities); the method in
[Derivatives by automatic differentiation](@ref th-autodiff); every function
in [the API of the sensitivities](sensitivities.md).

| To | Call |
| :--- | :--- |
| name the amount, a property or the geometry of a phase | [`amount`](@ref), [`property`](@ref), [`geometry`](@ref) |
| read or change the value of a parameter in a cell | [`get_param`](@ref), [`set_param`](@ref) |
| differentiate an estimate along one or several parameters | [`derivative`](@ref), [`gradient`](@ref), [`jacobian`](@ref) |
| compute the second moment of the strain in a phase | [`second_moment`](@ref) |

## A porous medium

Explained in [Poromechanics](@ref manual-poromechanics) and the tutorial
[Thermal expansion and Biot tensor](@ref tut-levin); every function in
[the API of poromechanics](poromechanics.md).

| To | Call |
| :--- | :--- |
| compute the Biot tensor and modulus | [`biot_tensor`](@ref), [`biot_modulus`](@ref) |
| compute all the poroelastic parameters at once | [`poroelastic_parameters`](@ref) |
| compute the undrained stiffness | [`undrained_stiffness`](@ref) |

## An assembly of particles

Explained in [Particle assemblies and N-body schemes](@ref man-assemblies);
the methods in [The equivalent inclusion method](@ref th-eim),
[The cluster model](@ref th-cluster) and
[The multipole expansion method](@ref th-mem); every function in
[the API of the assemblies](assemblies.md).

| To | Call |
| :--- | :--- |
| place particles in a finite or periodic cell | [`ParticleAssembly`](@ref) |
| choose the method that solves their interactions | [`EquivalentInclusion`](@ref), [`ClusterModel`](@ref), [`MultipoleExpansion`](@ref) |

## A viscoelastic law

Explained in [Aging viscoelasticity (ALV)](@ref man-viscoelasticity) and
[Non-aging viscoelasticity](@ref man-viscoelasticity-nonaging); the
definitions in [Aging linear Volterra behavior (ALV)](@ref th-viscoelasticity);
every function in [the API of viscoelasticity](viscoelasticity.md).

| To | Call |
| :--- | :--- |
| build a law from a relaxation or a creep function | [`ViscoLaw`](@ref) |
| build a Maxwell or a Kelvin law | [`maxwell_relaxation`](@ref), [`kelvin_creep`](@ref) |
| compute an estimate on a grid of times | [`mori_tanaka_alv`](@ref), [`self_consistent_alv`](@ref) |

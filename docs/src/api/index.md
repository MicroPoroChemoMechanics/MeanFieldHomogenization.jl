# [API overview](@id api-index)

The functions most scripts need are on one page, [Essentials](@ref api-essentials).
This chapter is the whole documented interface, one page per submodule, grouped
as the manual is. The [full index](@ref api-full-index) lists every documented
name alphabetically, with a link to the page that carries it.

## Foundations

| Page | Covers |
| :--- | :--- |
| [Core](@ref api-core) | the abstract types of inclusions and cracks, the algorithm tags, the generics every family extends |
| [Elliptic integrals](@ref api-elliptic) | `ell_K`, `ell_E`, `ell_F` and Carlson's `ell_RF`, `ell_RD` |

## Inclusions

| Page | Covers |
| :--- | :--- |
| [Elasticity](@ref api-elasticity) | `Ellipsoid`, `Spheroid`, `Cylinder`, their Hill and Eshelby tensors |
| [Conductivity](@ref api-conductivity) | the Hill tensor of order 2, through the same `hill_tensor` |
| [Concentration and contribution](@ref api-concentration) | concentration tensors, stiffness and compliance contributions, in elasticity and conduction |
| [Interactions](@ref api-interactions) | interaction tensors of two inclusions, of a lattice, and the Green operators |

## Cracks

| Page | Covers |
| :--- | :--- |
| [Cracks](@ref api-cracks) | `PennyCrack`, `EllipticCrack`, `RibbonCrack`, `ConductiveCrack`, the opening tensor and the stress intensity factors |

## Morphological patterns

| Page | Covers |
| :--- | :--- |
| [LayeredSphere](@ref api-layered-sphere) | the layered sphere, its interfaces, its layer accessors and its pointwise fields |
| [ExcenteredSphere](@ref api-excentered-sphere) | nested spheres that do not share a center: the type, the dipole of its far field and the coefficients of its series |
| [LayeredCylinder](@ref api-layered-cylinder) | the layered cylinder and its fields |
| [LayeredSpheroid](@ref api-layered-spheroid) | the confocal layered spheroid |
| [LayeredEllipsoid](@ref api-layered-ellipsoid) | the confocal layered ellipsoid |

## Shapes with no closed form

| Page | Covers |
| :--- | :--- |
| [Superspheres](@ref api-superspheres) | the superspherical and superspheroidal shapes |
| [Gaussian approximation](@ref api-gaussian-approximation) | planar cracks of any contour and heterogeneities of any shape |

## Homogenization schemes

| Page | Covers |
| :--- | :--- |
| [Schemes](@ref api-schemes) | `RVE`, its phases and amounts, the schemes, `homogenize`, `concentration_tensors` |
| [Laminate](@ref api-laminate) | the laminated cell, its layers and its interfaces |
| [Particle assemblies](@ref api-assemblies) | `ParticleAssembly` and the methods that solve the interactions of its particles |
| [Sensitivities](@ref api-sensitivities) | the parameters of a cell and the derivatives along them |

## Beyond the effective stiffness

| Page | Covers |
| :--- | :--- |
| [Poromechanics](@ref api-poromechanics) | Biot tensor and modulus, undrained stiffness, Skempton tensor |
| [Seismic signatures](@ref api-seismic) | fracture compliances and the stiffness of a fractured medium |

## Viscoelasticity

| Page | Covers |
| :--- | :--- |
| [Viscoelasticity](@ref api-viscoelasticity) | aging laws, Volterra operators and the aging schemes |
| [Laplace-Carson viscoelasticity](@ref api-laplace-carson) | numerical Laplace inversion, rheological models and the non-aging schemes |

## Material laws

| Page | Covers |
| :--- | :--- |
| [Constitutive](@ref api-constitutive) | the material interface: state, response, stress and tangent |
| [MaterialLaws](@ref api-material-laws) | point laws and the laws homogenized from them |

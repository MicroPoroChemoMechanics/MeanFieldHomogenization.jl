# [Manual — reading path](@id man-index)

The Manual answers *how do I do this*. It says what to call, what the arguments
mean, and where each choice bites. The **why** is in
[Theory — reading path](@ref th-index), and the exhaustive
signatures are in the API section, which the pages here link into rather than
repeat.

!!! tip "Where each subject lives"
    Theory, Manual and Tutorials have the same sections, in the same order:
    the derivation of a notion in Theory, its syntax in the Manual, a worked
    calculation in the Tutorials. The table at the end of this page gives the
    three pages of each subject.

If you have never used the package, [Getting started](@ref getting-started) and
then [Schemes and RVEs](@ref man-schemes) are the two pages that make everything
else readable.

## Inclusions: which page for which morphology

Everything a scheme needs from a phase is one response tensor. What differs
between the pages below is *how* that tensor is obtained — a closed form, a
recurrence, a grid of Gaussians, a mesh, a network — and every one of them ends up in the same
`add_phase!` call.

| Your morphology | Page | How the response is obtained |
|:--|:--|:--|
| an ellipsoid, or one of its limits | [Ellipsoidal inclusions](@ref man-ellipsoidal-inclusions) | Eshelby's closed form |
| a fiber, a cylinder | [Cylindrical inclusions](@ref man-cylindrical-inclusions) | the same, in the cylindrical limit |
| a crack, a family of cracks | [Cracks](@ref man-cracks) | the crack-opening tensor and its algebra; cracks of a plane that interact |
| a flat crack of any contour, contacts between its faces | [Planar cracks of any contour](@ref man-planar-cracks) | its integral equation, solved on a grid of Gaussians |
| a coated particle, an interphase | [Layered inclusions](@ref man-layered) | a recurrence over the layers |
| a ring-shaped pore | [Toroidal inclusions](@ref man-toroidal-inclusions) | a series of toroidal harmonics |
| a grain, a pore, a fiber or a slit in a flow, whose size matters | [Brinkman inclusions](@ref man-brinkman) | Brinkman's equation around the inclusion, which gives it a size and no Hill tensor |
| a prismatic pore whose section is not an ellipse | [Conformal holes](@ref man-conformal-holes) | complex potentials on a conformal map |
| a two-dimensional medium, in plane strain or in plane stress | [Plane problems](@ref man-plane-problems) | the schemes on inclusions and tensors of the plane, isotropic, square, orthotropic or of no symmetry |
| anything else, from your own code | [Custom inclusions](@ref man-custom-inclusions) | you supply it, through one of three entry levels |
| a shape of any kind, without a mesh | [Heterogeneities of any shape](@ref man-gaussian-inclusions) | its integral equation, solved on a grid of Gaussians |
| a shape with no closed form | [Finite-element inclusions](@ref man-fe-inclusions) | one Eshelby cell, solved |
| the same, but cheap and differentiable | [Neural-surrogate inclusions](@ref man-neural-inclusions) | a network trained on it |

[The inclusion gallery](@ref man-inclusion-gallery) draws them, if you would
rather recognize a shape than read a table.
[Choosing an inclusion](@ref man-choosing-inclusion) compares the approaches: the
reference medium each accepts, the derivatives it gives, its accuracy and its
cost.

## The rest

The Manual follows the sections of Theory, in the same order:

- **[Schemes and RVEs](@ref man-schemes)** — building a cell, choosing an
  estimate, and what each scheme assumes; [plane problems](@ref man-plane-problems)
  for the cells of the plane, [laminates](@ref man-laminates) for the exact
  periodic stack, and [multiscale](@ref man-multiscale) for a cell inside a cell.
- **[Particle assemblies](@ref man-assemblies)** — a population rather than a
  phase, for the schemes that resolve the interactions between inclusions.
- **[Seismic signatures](@ref man-seismic)** — what an estimate gives beyond the
  effective stiffness: fracture compliances, velocities, fluids.
- **[Sensitivities](@ref man-sensitivities)** — differentiating an effective
  property with respect to a modulus, a fraction or a shape parameter, and which
  inclusion types can and cannot serve that.
- **Extensions** — [conduction](@ref man-conductivity) with the
  [Brinkman inclusions](@ref man-brinkman) of a flow,
  [non-aging viscoelasticity](@ref man-viscoelasticity-nonaging) with its
  [rheological models](@ref man-rheological-models) and
  [Laplace–Carson inversion](@ref man-laplace-inversion),
  [aging viscoelasticity](@ref man-viscoelasticity), and
  [poromechanics](@ref manual-poromechanics).
- **[Parallelism](@ref man-parallelism)** — where the package computes in
  parallel: the quadrature points of a finite-element mesh.
- **[Elliptic integrals: examples](@ref man-elliptic-examples)** — the special
  functions of the closed forms, called directly.

## [Theory, manual and tutorials, subject by subject](@id man-subject-table)

| Subject | Theory | Manual | Tutorial |
| :-- | :-- | :-- | :-- |
| the Eshelby problem | [The Eshelby inclusion problem](@ref th-eshelby-problem) | [Ellipsoidal inclusions](@ref man-ellipsoidal-inclusions) | [Hill polarization tensors in practice](@ref tut-hill-tensors) |
| the field around an inclusion | [The Hill tensor outside an ellipsoid](@ref th-hill-exterior) | [The Hill tensor at a point](@ref man-hill-at-a-point) | [The field around an inclusion](@ref tut-field-around-inclusion) |
| cracks | [Crack opening displacement and compliance](@ref th-cod-tensors) | [Cracks](@ref man-cracks) | [Cracks and crack density](@ref tut-cracks) |
| morphological patterns | [Layered sphere](@ref th-layered-sphere) | [Layered inclusions](@ref man-layered) | [n-layer sphere](@ref tut-layered-sphere) |
| inclusions beyond the ellipsoid | [Toroidal inclusions](@ref th-toroidal-inclusions) | [Toroidal inclusions](@ref man-toroidal-inclusions) | |
| shapes with no closed form | [Approximation by Gaussians](@ref th-gaussian-approximation) | [Heterogeneities of any shape](@ref man-gaussian-inclusions) | [The custom-inclusion interface](@ref tut-custom-inclusion-contract) |
| schemes | [Homogenization schemes](@ref th-homogenization) | [Schemes and RVEs](@ref man-schemes) | [Bounds and classical schemes](@ref tut-bounds-and-schemes) |
| interactions between inclusions | [The cluster model](@ref th-cluster) | [Particle assemblies](@ref man-assemblies) | [Chaining scales through an N-body scheme](@ref tut-multiscale-assemblies) |
| beyond the effective stiffness | [Cracks seen as fractures](@ref th-fracture-compliance), [Levin's theorem](@ref th-levin) | [Seismic signatures](@ref man-seismic) | [Thermal expansion and Biot tensor](@ref tut-levin) |
| derivatives | [Derivatives by automatic differentiation](@ref th-autodiff) | [Sensitivities](@ref man-sensitivities) | [Derivatives and sensitivities](@ref tut-sensitivities) |
| conduction | [Extension to conductivity](@ref th-conductivity) | [Conductivity](@ref man-conductivity) | [Transport properties](@ref tut-transport) |
| viscoelasticity | [The Laplace-Carson approach](@ref th-laplace-carson), [Aging linear Volterra behavior](@ref th-viscoelasticity) | [Non-aging](@ref man-viscoelasticity-nonaging), [aging](@ref man-viscoelasticity) | [Viscoelastic composites](@ref tut-viscoelasticity) |

Finite elements appear twice in this package and the two are opposite:
[finite-element inclusions](@ref man-fe-inclusions) are a solver called *inside*
homogenization, while [finite-element coupling](@ref fe-coupling) is
homogenization called inside a solver, as a constitutive law at a Gauss point.

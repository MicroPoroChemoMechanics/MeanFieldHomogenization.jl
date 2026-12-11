# [Theory — reading path](@id th-index)

`MeanFieldHomogenization` computes effective properties of heterogeneous materials by
mean-field homogenization. This section states the theory it implements, in the
order in which it is built. Every page follows the
[Conventions](@ref th-notation) and the [Nomenclature](@ref nomenclature), and
every formula is either cited or derived on the page.

The order below is the dependency chain, in which the pages are best read.
It starts with the problems of a single heterogeneity in an infinite medium: the
Eshelby problem and the tensors it produces, the interaction of two inclusions,
the crack as the flat limit of an ellipsoid, the layered patterns that
generalize the Eshelby problem, then the inclusions that are not ellipsoids,
solved exactly for two shapes and by an approximation for any shape. The
homogenization schemes come next, one family per page, and turn those solutions
into effective properties. The derivatives of an estimate follow, with the
second moments of the local fields that they give. The chain is then extended
to another physics, conduction, and to another time dependence,
viscoelasticity.

!!! tip "The symbols"
    Every symbol of these pages is in the [Nomenclature](@ref nomenclature),
    with its meaning and its unit. Hovering an equation shows the symbols it
    holds, with their meaning on the page.

!!! tip "Where each subject lives"
    Theory, Manual and Tutorials have the same sections, in the same order:
    the derivation of a notion in Theory, its syntax in the Manual, a worked
    calculation in the Tutorials. [One table](@ref man-subject-table) gives
    the three pages of each subject.

## Foundations: the chain, in one paragraph

An **inclusion** embedded in an infinite reference medium responds to a remote
load in a way entirely captured by one object, the **Hill polarization tensor**
``\mathbb{P}`` — this is [Eshelby's result](@ref th-eshelby-problem), and
``\mathbb{P}`` depends only on the inclusion *shape* and the reference *moduli*
([Hill polarization tensors](@ref th-hill-tensors)). From ``\mathbb{P}`` follows the
**concentration tensor**, which says how much of the remote load each phase
actually sees, and hence each phase's **contribution** to the effective
stiffness ([Concentration](@ref th-concentration)).

## The chain, in one picture

Everything the package does is one chain of computations, read top to bottom. The **gray**
boxes are what you supply — each entering at the stage that needs it — the
**blue** ones what the package computes, and the **green** ones on the right
the three entry levels where you can plug in your own physics without touching the
library.

```mermaid
%%{init: {"flowchart": {"useMaxWidth": false, "nodeSpacing": 30, "rankSpacing": 45}} }%%
flowchart TB
    C0["reference medium<br/>ℂ₀ or 𝐊₀"]
    SHAPE["inclusion shape<br/>+ orientation"]
    PROP["phase properties<br/>ℂᵣ or 𝐊ᵣ"]
    AMOUNT["amount<br/>fraction f or density ε"]

    P["Hill tensor ℙ<br/><i>Elasticity, Conductivity</i>"]
    A["concentration 𝔸 = [𝕀 + ℙ:(ℂᵣ−ℂ₀)]⁻¹<br/><i>concentration.jl</i>"]
    N["contribution ℕ, ℍ<br/><i>contribution.jl</i>"]
    S["scheme<br/><i>Schemes</i>"]
    EFF["effective ℂ or 𝐊<br/>+ ∂/∂parameters"]

    C0 --> P
    SHAPE --> P
    P --> A
    PROP --> A
    A --> N
    N --> S
    AMOUNT --> S
    S --> EFF

    GA["level A<br/>hill_tensor"] -.-> P
    GB["level B<br/>gradient_gradient_concentration<br/>flux_gradient_concentration"] -.-> A
    GC["level C<br/>property_contribution<br/>inverse_property_contribution"] -.-> N

    classDef ext fill:#d7f2d7,stroke:#2e7d32,color:#1b5e20
    classDef inbox fill:#eceff1,stroke:#78909c,color:#263238
    classDef comp fill:#e3f0fb,stroke:#1565c0,color:#0d3c61
    class C0,SHAPE,AMOUNT,PROP inbox
    class GA,GB,GC ext
    class P,A,N,S,EFF comp
```

The three green entry levels are the extension mechanism. A morphology
`MeanFieldHomogenization` knows nothing about is supported by *every*
scheme once it answers one of them: the lowest reachable level is implemented and the
package derives the rest algebraically. Four families of inclusions already use them:

| Inclusions | Level | Where the answer comes from |
| :--- | :---: | :--- |
| ellipsoids, cylinders, cracks | A | closed forms, quadrature or residues |
| [composite spheres and spheroids](@ref MeanFieldHomogenization.LayeredSpheres) | B | the Hervé–Zaoui recurrences — a layered pattern has no Hill tensor |
| [finite elements](@ref man-fe-inclusions) | B / COD | a `Ferrite` or `Gridap` solve of the Eshelby problem |
| [neural surrogates](@ref man-neural-inclusions) | A / B | a trained network, differentiable in the morphology |
| [your own](@ref man-custom-inclusions) | A, B or C | a formula, a solver, a table — anything callable |

Cracks and flat objects follow the same chain with ``\mathbb H`` in place of
``\mathbb N`` and a density in place of a volume fraction; transport is the same
picture at tensor order 2, and aging viscoelasticity the same picture with
Volterra products in place of tensor products. The interface is written up in
[Adding a new inclusion](@ref dev-adding-inclusion).

## Problems of the plane

A medium invariant along an axis, or a thin plate, is homogenized on a cell of
the plane, through the same chain with tensors of dimension 2.

| Page | What it adds |
| :--- | :----------- |
| [Problems of the plane](@ref th-plane-problems) | plane strain and plane stress, the classes and the two pairs of moduli of a tensor of the plane, and the section of each chapter that treats the plane |

## The Eshelby problem

| Page | What it adds |
| :--- | :----------- |
| [The Eshelby inclusion problem](@ref th-eshelby-problem) | the uniform strain inside an ellipsoid, and the three tensors ``\mathbb{P}``, ``\mathbb{S}^{\mathrm{E}}``, ``\mathbb{Q}`` |
| [Hill polarization tensors](@ref th-hill-tensors) | the closed forms of ``\mathbb{P}``, shape by shape and symmetry class by symmetry class |
| [Concentration and contribution tensors](@ref th-concentration) | the response of an inhomogeneity to a remote load, and its contribution to the effective stiffness |
| [Two-inclusion interaction tensors](@ref th-interaction) | the field one inclusion induces in another, through the Green operator — the ingredient of the N-body schemes — and the Green operator of an anisotropic medium, in space and in the plane |
| [The Hill tensor outside an ellipsoid](@ref th-hill-exterior) | the Hill tensor at a point outside the inclusion: a band of directions for any matrix, the confocal ellipsoid through the point in conduction and in isotropic elasticity — the field around an inclusion |

## Cracks and degenerate shapes

A crack is a degenerate ellipsoid rather than a composite pattern: it keeps the
Eshelby framework and loses its volume, which is what forces a different
descriptor.

| Page | What it adds |
| :--- | :----------- |
| [Crack opening displacement](@ref th-cod-tensors) | the flat-inclusion limit: a crack has no volume, so it is described by ``\boldsymbol{B}`` and ``\mathbb{H}`` instead of a volume fraction |
| [Thermal cracks](@ref th-thermal-cracks) | the same limit for scalar transport |
| [Contributions from intensity factors](@ref th-rice-contributions) | the compliance of a crack whose opening is not known in closed form, by integration of its intensity factors along a growth of the crack |
| [Degenerate shapes](@ref th-degenerate-shapes) | the closed forms of the Hill, Eshelby and crack opening tensors at the shapes where they reach ``0/0`` limits: sphere, disc, needle |

## The generalized Eshelby problem: morphological patterns

A composite pattern has **no Hill tensor** — the strain inside it is not
uniform, so Eshelby's result does not apply as such. What does exist, and is all
any scheme needs, is its average concentration tensor, obtained by solving the
*generalized* Eshelby problem for that pattern. Any morphology admitting that
treatment belongs in this group.

| Page | Pattern |
| :--- | :------ |
| [Layered spheres and cylinders: the radial problem](@ref th-radial-problems) | the problem a concentric pattern sets, on the state an interface transmits, and the two strategies that solve it: the radial modes of a layer with their transfer matrix, and a system of the first order crossed by the power of a matrix, or integrated when the moduli vary with the radius |
| [Layered sphere](@ref th-layered-sphere) | a *composite* inclusion without a Hill tensor: its three loading modes for layers isotropic or transversely isotropic about the radius, by both strategies, its interfaces, averages, pointwise fields and second moments |
| [Excentered sphere](@ref th-excentered-sphere) | nested spheres that do not share a center, in conduction and in elasticity: the series of solid harmonics, and of solutions of the Lamé equation, about the successive centers, the two addition theorems that carry them from one center to the next, the interfaces, and the dipoles a scheme reads |
| [Layered cylinder](@ref th-layered-cylinder) | a fiber of coaxial layers, isotropic or transversely isotropic about the axis or about the radius: its radial problems by both strategies, its interfaces, averages and pointwise fields, and the composite-cylinder model recovered |
| [Layered spheroid](@ref th-layered-spheroid) | the same for confocal spheroids, where imperfect interfaces couple harmonic degrees |
| [The elastic confocal spheroid](@ref th-spheroid-elasticity) | the axisymmetric elastic problem on the same chart |
| [Layered ellipsoid](@ref th-layered-ellipsoid) | confocal layers of three unequal axes, in conduction, where the mean gradient of each layer follows without a series |

## Inclusions beyond the ellipsoid

Two shapes that are not ellipsoids have an exact solution. Like a pattern, they
have no Hill tensor and enter the schemes through their concentration tensor.
They are inclusions whatever the physics they are solved in: conduction for the
torus, elasticity and conduction for the cylindrical cavities.

| Page | Inclusion |
| :--- | :-------- |
| [Toroidal inclusions](@ref th-toroidal-inclusions) | the insulating torus in conduction: a series of toroidal harmonics, and the same tensor from an integral over the torus |
| [Holes given by a conformal map](@ref th-conformal-mapping) | a cylindrical cavity whose section is the image of a disk by a map with a finite number of terms: complex potentials in plane strain, antiplane shear, conduction and plane stress; the stress along the contour |

## Arbitrary shapes by Gaussian approximation

Beyond these shapes, the opening of a crack and the strain in a
heterogeneity are solutions of integral equations. These pages solve them on a
regular grid of Gaussians, without a mesh, and return the tensors the closed
forms give: ``\boldsymbol{B}`` and ``\mathbb{H}`` for a crack, the concentration
tensors for a heterogeneity.

| Page | What it adds |
| :--- | :----------- |
| [Approximation by Gaussians](@ref th-gaussian-approximation) | Maz'ya's quasi-interpolation: a function rebuilt from its samples, its error and its saturation level |
| [Planar cracks of any contour](@ref th-gaussian-cracks) | the integral equation of a flat crack solved with it: kernel, edge, contacts, intensity factors |
| [Heterogeneities of any shape](@ref th-gaussian-volume) | the integral equation of a heterogeneity, written for its polarization: one symmetric system for every contrast |

## Homogenization schemes

Assembling the solutions of the previous chapters under an assumption about
what surrounds each inclusion gives a **homogenization scheme**. The overview
states what every scheme estimates and gathers them in one table; each family
then has its page, with its figure, its assumption and its equations.

| Page | What it adds |
| :--- | :----------- |
| [Homogenization schemes](@ref th-homogenization) | the framework common to all schemes, the identities between contribution tensors, how a crack family enters, the concentration tensors of an estimate, and the table of schemes |
| [Voigt and Reuss bounds](@ref th-scheme-bounds) | a uniform strain or a uniform stress, and the energy principles that make them bounds |
| [Dilute estimates](@ref th-scheme-dilute) | each inclusion alone in the matrix, under the remote strain or the remote stress |
| [Mori–Tanaka](@ref th-scheme-mori-tanaka) | each inclusion under the mean strain of the matrix |
| [Maxwell](@ref th-scheme-maxwell) | a domain holding the inclusions, filled with the effective medium, disturbs the matrix far away as they do |
| [Ponte Castañeda–Willis](@ref th-scheme-pcw) | the Hashin–Shtrikman energy principle with the two-point statistics of the inclusions, one distribution ellipsoid per pair of phases |
| [Self-consistent schemes](@ref th-scheme-self-consistent) | each phase in the effective medium, with or without a distinguished matrix |
| [Differential scheme](@ref th-differential-scheme) | incorporation as an ODE in a fictitious time, and what a crack — which has no volume to replace — does to it |
| [Laminate](@ref th-laminate) | a periodic stack solved exactly: no inclusion at all, the interface algebra replaces the Hill tensor |

## Interactions between inclusions

The cluster model, the equivalent inclusion method and the multipole expansion
method drop the one-site assumption: instead of averaging the interaction
between inclusions, they resolve it, and therefore need to know *where* the
inclusions are. The last page applies the same idea to the cracks of a plane.

| Page | What it adds |
| :--- | :----------- |
| [The cluster model](@ref th-cluster) | the mean strain of every inclusion, resolved inside a cluster [molinari1996](@cite) |
| [The equivalent inclusion method](@ref th-eim) | the same physics as a variational Galerkin problem, with rigorous bounds [brisard2014](@cite) |
| [The multipole expansion method](@ref th-mem) | the whole field around each sphere, as a series of harmonics carried from one center to the next [kushch2013](@cite) |
| [The multipole expansion method in elasticity](@ref th-mem-elasticity) | the three solutions of the Lamé equation per harmonic, the response of a sphere as a matrix, and their translation |
| [The multipole expansion method for spheroids and ellipsoids](@ref th-mem-shapes) | the four following cases, on one page |
| [The multipole expansion method for spheroids](@ref th-mem-spheroids) | spheroidal harmonics, the response of a layered spheroid at any degree and order, and the translation between close spheroids |
| [The multipole expansion method for spheroids in elasticity](@ref th-mem-spheroids-elasticity) | the solutions of the Lamé equation built on the spheroidal harmonics, the response of a spheroid by least squares on a meridian, and the reading of a close neighbor |
| [The multipole expansion method for ellipsoids](@ref th-mem-ellipsoids) | Lamé functions and ellipsoidal harmonics, the response of an ellipsoid with a Kapitza interface, and the translation between ellipsoids |
| [The multipole expansion method for ellipsoids in elasticity](@ref th-mem-ellipsoids-elasticity) | the Papkovich–Neuber potentials on the ellipsoidal harmonics, the response of an ellipsoid bonded by springs, and its spherical form |
| [The multipole expansion method with anisotropic constituents](@ref th-mem-anisotropic) | the affine map that makes an orthotropic matrix isotropic, and the response of a particle of anisotropic conductivity |
| [The multipole expansion method for penny-shaped cracks](@ref th-mem-cracks) | the crack as the focal disk of its oblate coordinates, its response in conduction and in elasticity, and the reading of a close neighbor through the flux or the traction on its plane |
| [Interacting cracks](@ref th-interacting-cracks) | the intensity factors of cracks of a plane that load each other, by the method of average tractions, in an isotropic or anisotropic plane |

## Beyond the effective stiffness

Every scheme also estimates the concentration tensors of the phases; these two
pages draw from them what the effective stiffness alone does not give.

| Page | What it adds |
| :--- | :----------- |
| [Cracks seen as fractures](@ref th-fracture-compliance) | the share of each crack family in the compliance under each scheme, read as the compliance of a set of fractures; sets of fractures, and three orthogonal ones |
| [Levin's theorem](@ref th-levin) | the response to free strains and prestresses of the phases — thermal expansion, Biot tensor — from the concentration tensors of any scheme |

## Derivatives and second moments

An estimate is a function of the moduli, the amounts and the shapes of the
phases, and its derivatives are computed exactly along with it. The first page
says how; the second one shows what the derivatives with respect to the moduli
of a phase give: the second moments of the strain in that phase, which the
concentration tensors of the previous chapter do not hold.

| Page | What it adds |
| :--- | :----------- |
| [Derivatives by automatic differentiation](@ref th-autodiff) | dual numbers, and how they go through an explicit estimate, the fixed point of an implicit one and the differential equation of an incremental one; with respect to what a derivative is taken |
| [Second moments of the local fields](@ref th-second-moments) | Kreher's theorem: the mean of ``\boldsymbol{\varepsilon}\otimes\boldsymbol{\varepsilon}`` over a phase as the derivative of the effective energy with respect to the stiffness of that phase, in every symmetry class |

## Extension to conductivity

The whole chain is written again for a scalar potential and a constitutive
tensor of order two, then applied to a flow whose inclusions carry a size.

| Page | What it adds |
| :--- | :----------- |
| [Extension to conductivity](@ref th-conductivity) | the order-4 ↔ order-2 dictionary stated once — Hooke against Fourier, Fick, Darcy and Ohm — what transposes untouched, and the two things that differ |
| [Cross-property connections](@ref th-cross-property) | when the elastic and conductive contributions of the same pores and cracks are tied, exactly or approximately, and what the approximation drops |
| [Permeability from Stokes flow](@ref th-brinkman) | Darcy's law at the scale of the pores does not hold: the permeability from the Brinkman inhomogeneity problem, whose solution depends on the size of the inclusion |

## Extension to viscoelasticity

Two distinct extensions, and the distinction matters: for a **non-aging**
material a transform maps the problem onto an elastic one, so nothing new has to
be solved; for an **aging** one no such map exists, and it is the Eshelby
problem itself that must be generalized.

| Page | What it adds |
| :--- | :----------- |
| [The Laplace-Carson approach](@ref th-laplace-carson) | the correspondence principle: a non-aging problem solved as an elastic one, transform by transform; the complex modulus under harmonic loading and the relations of Kramers and Kronig that causality imposes on it |
| [Aging linear Volterra behavior](@ref th-viscoelasticity) | moduli and conductivities become Volterra operators; the algebra of the chain is unchanged, the order of its factors is not free, and every scheme is restated in that algebra |

## Appendices

| Page | Role |
| :--- | :--- |
| [The finite Eshelby cell](@ref th-corrected-cell) | a numerical device supporting the finite-element inclusions: the inclusion is solved on a *finite* cell and the truncation bias removed by its own dipole far field. Written in the language of [concentration](@ref th-concentration) and [crack opening displacement](@ref th-cod-tensors), so it is read after both |
| [Elliptic integrals](@ref th-elliptic-integrals) | the special functions the closed forms need |
| [Holomorphic functions and conformal maps](@ref th-holomorphic-functions) | the complex variable of the plane: derivatives with respect to ``z`` and ``\bar z``, harmonic and biharmonic functions, the theorems of Cauchy and of the residues, Cauchy integrals and the formulas of Plemelj, series and integrals on the unit circle, conformal maps |
| [Complex potentials of plane elasticity](@ref th-complex-potentials) | the stress and the displacement of a plane problem written with two holomorphic functions, in Cartesian, polar and principal components, in an isotropic and in an anisotropic medium, the circular and the elliptic holes solved by Cauchy integrals, the elliptic hole in an anisotropic medium, the stress in the matrix around a hole, and the insulating ellipse in an anisotropic conductor |
| [Causality and the relations of Kramers and Kronig](@ref th-kramers-kronig) | why a causal compliance is holomorphic in the lower half-plane, the Hilbert pair of its storage and loss on the whole axis and on the half-axis, a pole at the origin for a fluid, and a power law in closed form |
| [The harmonic oscillator](@ref th-harmonic-oscillator) | a mass on a spring, without then with damping, viscous then hysteretic: free and forced motion, gain, phase and the Bode diagram, resonance, energy per cycle, loss factor and quality factor, then the attenuation and dispersion of a wave in a viscoelastic bar |
| [Papkovich–Neuber in aging linear viscoelasticity](@ref th-papkovich-neuber-alv) | the displacement of an isotropic aging viscoelastic solid written with harmonic potentials and Volterra kernels, and the kernel that replaces ``4(1-\nu)`` |

## Where the two physics meet

The Eshelby framework applies verbatim to elasticity (order-4 tensors) and to
scalar transport — heat conduction, diffusion, electric conduction, Darcy flow
(order-2 tensors). The documentation treats them in parallel rather than in
separate sections, because with the convention
``\boldsymbol{\sigma} \equiv -\underline{q}`` fixed in
[Elasticity and transport: one set of formulas](@ref th-notation-sigma-q) the
algebra is not merely analogous but *identical, symbol for symbol*:

| | Elasticity | Transport |
| :--- | :--- | :--- |
| property | stiffness ``\mathbb{C}`` | conductivity ``\boldsymbol{K}`` |
| Hill tensor | ``\mathbb{P}(\boldsymbol{A},\mathbb{C})`` (order 4) | ``\boldsymbol{P}(\boldsymbol{A},\boldsymbol{K})`` (order 2) |
| Eshelby tensor | ``\mathbb{S}^{\mathrm{E}} = \mathbb{P}:\mathbb{C}`` | ``\boldsymbol{S}^{\mathrm{E}} = \boldsymbol{P}\cdot\boldsymbol{K}`` |
| crack descriptor | COD tensor ``\boldsymbol{B}``, compliance ``\mathbb{H}`` | COD scalar ``b``, resistivity ``\boldsymbol{R}`` |

One asymmetry matters from the start: for an **arbitrarily anisotropic**
matrix the order-2 Hill tensor has a *closed form* (via a square-root
transformation), whereas the order-4 one requires numerical cubature. This is
why the conductivity paths in `MeanFieldHomogenization` are analytical far more often than
the elastic ones.

## Relation to the Echoes manual

`MeanFieldHomogenization` is a pure-Julia reimplementation of the Eshelby/Hill machinery of
the [Echoes manual](https://jfbarthelemy.github.io/echoes/), and the
Hill-tensor pages follow the order and the notation of its appendix, by the
same author. Two families of difference are flagged explicitly wherever they
occur:

- **extensions**: infinite cylinders and 2-D plane strain as inclusion
  types of their own, an analytical transversely isotropic path, automatic
  differentiation and symbolic number types throughout;
- **conventions that differ**: the crack opening displacement tensor
  ``\boldsymbol{B}`` and the compliance ``\mathbb{H}`` are the notable case.
  `MeanFieldHomogenization` computes ``\boldsymbol{B}`` first and derives ``\mathbb{H}``
  from it, where Echoes computes ``\mathbb{H}`` directly and never forms
  ``\boldsymbol{B}``. The competing normalizations are named and compared in
  [Crack opening displacement](@ref th-cod-tensors).

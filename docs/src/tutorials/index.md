# [Tutorials](@id tut-index)

Mean-field homogenization replaces a heterogeneous microstructure — a matrix
carrying inclusions, pores, or cracks — by an equivalent homogeneous medium with
the same overall response. `MeanFieldHomogenization` computes that response from phase
properties, geometries, volume fractions, and a **scheme** encoding an
assumption about how the phases interact.

The groups follow the chapters of [Theory](@ref th-index), in the same order,
so that a tutorial sits where its theory is: the problems of a single
heterogeneity first, then the schemes that turn them into effective
properties, then the extensions to conductivity and viscoelasticity. One
group has no theory chapter of its own, symbolic computation. Simplest first
within each group. Pages under `generated/` are
produced from the runnable demos in `scripts/` by
[Literate.jl](https://github.com/fredrikekre/Literate.jl).

!!! tip "Where each subject lives"
    Theory, Manual and Tutorials have the same sections, in the same order:
    the derivation of a notion in Theory, its syntax in the Manual, a worked
    calculation in the Tutorials. [One table](@ref man-subject-table) gives
    the three pages of each subject.

## First steps

| Page | What it shows |
| :--- | :--- |
| [A first homogenization](@ref tut-first-estimate) | build an RVE; dilute vs Mori–Tanaka |
| [Bounds and classical schemes](@ref tut-bounds-and-schemes) | Voigt/Reuss bounds, self-consistent, where each scheme sits |

## The Eshelby problem

One inclusion in an infinite matrix: its Hill tensor, how an orientation
average acts on it, and inclusions that go beyond the ellipsoid. Theory:
[The Eshelby inclusion problem](@ref th-eshelby-problem) and
[Hill polarization tensors](@ref th-hill-tensors).

| Page | What it shows |
| :--- | :--- |
| [Hill polarization tensors in practice](@ref tut-hill-tensors) | `hill_tensor` on four geometries; residues vs cubature on an anisotropic matrix; the Eshelby tensor against its closed form; `P` → a dilute estimate |
| [Hill tensors by reduction to a sphere](@ref tut-hill-reduction) | every Hill tensor is that of a sphere in a transformed medium: the same tensor computed both ways, on a spheroid in a transversely isotropic matrix, a triaxial ellipsoid in a triclinic one and an elliptically orthotropic matrix |
| [The field around an inclusion](@ref tut-field-around-inclusion) | the Hill tensor at a point and the field around an ellipsoid: the gradient around an insulating pore, with its concentration 3/2 derived with symbols; the stress ahead of an elliptic hole, its tip value and its derivative by ForwardDiff; stress maps around a stiff and a soft spheroid, in an isotropic and in a transversely isotropic matrix |
| [Symmetrization](@ref tut-symmetrization) | exact rotation-group average vs best-fit projection |
| [The custom-inclusion interface](@ref tut-custom-inclusion-contract) | plugging an arbitrary morphology into every scheme — the three entry levels, the density mechanism, free orientation averaging |
| [An inclusion whose response is a neural network](@ref tut-neural-inclusion) | both phases — how a surrogate is **trained** (schematics of the network and of the fitting loop, the recorded learning curve) and how a trained one is **used**: what stays exact whatever the fit, accuracy against the closed form, every scheme, and the derivative with respect to the *morphology* |
| [Replacing a finite-element solve by a surrogate](@ref tut-neural-excentered-sphere) | the case the machinery exists for: the eccentric-core sphere, whose concentration tensors have no closed form. Level B with the 6-component transversely isotropic pair, the contrast ratios that replace level A's homogeneity, the accuracy against the finite elements, the speed-up, and a derivative with respect to the **eccentricity** |

## Cracks and degenerate shapes

The flat limit of the ellipsoid, where the volume fraction gives way to a crack
density. Theory: [Crack opening displacement and compliance](@ref th-cod-tensors).

| Page | What it shows |
| :--- | :--- |
| [Cracks and crack density](@ref tut-cracks) | volume fraction → crack density; the COD tensor |
| [Two approaches to a crack: the COD tensor and the flattened ellipsoid](@ref tut-crack-routes) | the identity ``\mathbb{H} = \tfrac{3}{4}\,\underline{n}\stackrel{s}{\otimes}\boldsymbol{B}\stackrel{s}{\otimes}\underline{n}`` checked: ``\boldsymbol{B}`` from the crack plane, ``\mathbb{H}`` from the first-order term of the Hill tensor of a flattened ellipsoid (by SymPy in an isotropic matrix, by ForwardDiff in random anisotropic ones); the three integrators of ``\boldsymbol{B}``; an analytic anchor in an elliptically orthotropic matrix |
| [Crack distributions: isotropic or parallel](@ref tut-crack-distributions) | the same density, two orientation rules; the two self-consistent forms and their two percolation thresholds (9/16 exactly for the compliance form, ≈ 1.158 for the stiffness one); the local-versus-global frame of a `TensRotated` result |
| [Cracks from their intensity factors](@ref tut-rice-cracks) | the annular crack, the circular arc and the crack around a spherical pore, whose contributions follow from the integration of their intensity factors along their growth |
| [Validating a finite-element crack](@ref tut-fe-crack) | the same crack solved by finite elements: what the corrected boundary condition improves, and convergence to the closed-form COD |

## The generalized Eshelby problem — morphological patterns

Composite inclusions carry no Hill tensor at all: they enter the schemes through
their volume-averaged concentration tensors instead. Theory:
[the layered sphere](@ref th-layered-sphere),
[the layered cylinder](@ref th-layered-cylinder) and
[the layered spheroid](@ref th-layered-spheroid).

| Page | What it shows |
| :--- | :--- |
| [Layered spheres](@ref tut-layered-sphere) | Hervé–Zaoui `n`-layer concentration and layer averages |
| [n-layer sphere: pointwise fields](@ref tut-layered-sphere-local-fields) | the strain, stress and displacement at any point inside and outside an n-layer sphere, perfect or imperfect interfaces, consistent with the layer averages |
| [Layered sphere: modes and transfer matrices, symbolically](@ref tut-layered-sphere-symbolic) | the modes of a layer, what an interface transmits and the chaining of the layers, derived with symbols; two closed forms |
| [Layered sphere: the systems of the first order, symbolically](@ref tut-layered-sphere-first-order-symbolic) | the systems of the three loading modes of an isotropic layer built from the field equations, their eigenvalues and eigenvectors, and the transfer matrices of the modes found again as powers of a matrix |
| [Layered sphere: layers transversely isotropic about the radius, symbolically](@ref tut-layered-sphere-radial-symbolic) | the radial modes of a layer whose axis turns with the point, derived with symbols: non-integer exponents, oscillating modes, the means read on the boundaries |
| [Coated fibers: the layered cylinder at work](@ref tut-layered-cylinder) | a unidirectional composite of coated fibers, from one fiber to the effective medium and its creep |
| [Layered cylinder: modes and transfer relations, symbolically](@ref tut-layered-cylinder-symbolic) | the modes of the four problems of a coaxial fiber, the conditions at an interface, and the order of the factors when the moduli do not commute |
| [Layered cylinder: the systems of the first order, symbolically](@ref tut-layered-cylinder-first-order-symbolic) | the systems of the loading modes of a layer isotropic or transversely isotropic about the axis, the axial strain as a second member, and the transfer of the modes found again |
| [Layered cylinder: layers transversely isotropic about the radius, symbolically](@ref tut-layered-cylinder-radial-symbolic) | the systems of the first order of a wound layer, derived with symbols for moduli that depend on the radius, and a layer graded as a power of the radius solved in closed form |
| [Graded isotropic layers with interfaces at given radii](@ref tut-graded-layers-interfaces) | a sphere and a fiber whose bulk and shear moduli are functions of the radius, with imperfect interfaces at chosen radii: syntax, checks against thin uniform layers, effective moduli and their derivatives |
| [Layered spheroids: geometry and effective conductivity](@ref tut-layered-spheroid-effective) | the confocal `n`-layer spheroid, the equivalent particle, harmonic-series accuracy |
| [Imperfect interfaces: what they do to the local fields](@ref tut-layered-spheroid-interfaces) | pointwise temperature and flux, streamlines, conductance sweep, 3-D view |
| [Highly conducting interfaces](@ref tut-layered-spheroid-hc) | equivalent conductivity of an HC-coated particle vs aspect ratio |
| [A layered spheroid, meshed](@ref tut-axi-layered-spheroid) | the same body by Fourier axisymmetric finite elements: calibrated against the two closed forms, taken to nests neither covers, then replaced by a surrogate trained on the cell so the morphology becomes differentiable |
| [Nanocomposites: the equivalent particle](@ref tut-nano-spheroids) | a Gurtin-Murdoch interface condensed into a particle stiffness, its three limiting shapes reproduced exactly, and the size effect it produces through an ordinary Mori–Tanaka estimate — no new scheme needed |

## Homogenization schemes

The schemes that turn those solutions into effective properties: the mean-field
estimates and the exact laminate. Theory:
[Homogenization schemes](@ref th-homogenization).

| Page | What it shows |
| :--- | :--- |
| [Porous materials: the self-consistent trap and every scheme](@ref tut-porous-materials) | why soft pores break the naive self-consistent iteration, then every scheme on the canonical porosity sweep, spheres and oblate pores |
| [The differential scheme and path dependence](@ref tut-differential-paths) | incremental homogenization; why mixing order matters, and four trajectories to the same fractions watched τ by τ |
| [Periodic multilayer: the exact laminate solution](@ref tut-laminate) | a cell with no matrix and no Eshelby problem: the exact effective tensor, per-layer concentration, the bounds it saturates |
| [Imperfect interfaces in a laminate, and the size effect](@ref tut-laminate-interfaces) | the four interface models on a planar interface, and the interface *density* that makes the period matter |
| [Multiscale chaining: explicit and declarative, side by side](@ref tut-laminate-multiscale) | the two ways of chaining scales, the same answer, and the `ForwardDiff` pass that goes through both |

## Interactions between inclusions

The **N-body** schemes resolve the interactions inclusion by inclusion and so
need a `ParticleAssembly`, a cell that carries positions, rather than an `RVE`.
The cluster model on cubic arrays and the equivalent inclusion method against a
published table are under **Applications**: each exists to reproduce one
paper's numbers rather than to teach the library. Theory:
[interaction tensors](@ref th-interaction), [the cluster model](@ref th-cluster)
and [the equivalent inclusion method](@ref th-eim); API on the
[particle-assembly manual page](@ref man-assemblies).

| Page | What it shows |
| :--- | :--- |
| [Chaining scales through an N-body scheme](@ref tut-multiscale-assemblies) | the declarative multiscale mechanism with an assembly on either side, and why chaining two N-body estimates needs the *anisotropic* Green operator: a cluster estimate on a cubic array is cubic, not isotropic. Three scales end to end, plus a sensitivity across them |

## Beyond the effective stiffness

Theory: [Levin's theorem](@ref th-levin).

| Page | What it shows |
| :--- | :--- |
| [Thermal expansion and Biot tensor](@ref tut-levin) | Levin's theorem on the concentration tensors of a scheme: the thermal expansion of a two-phase composite under five schemes, anisotropic with aligned platelets, the Biot tensor of a solid with pores and pressurized cracks, and both in closed form |

## Extension to conductivity

| Page | What it shows |
| :--- | :--- |
| [Transport properties](@ref tut-transport) | the same algebra at tensor order 2: diffusivity of a porous medium, anisotropy from oriented pores |

## Extension to viscoelasticity

| Page | What it shows |
| :--- | :--- |
| [Viscoelastic composites](@ref tut-viscoelasticity) | complex moduli in the frequency domain; a first taste of aging creep |
| [The rheological model catalog](@ref tut-rheological-models) | the classical chains, the fractional family and the bituminous models side by side; master curves, Cole-Cole and Black diagrams; the exact 2S2P1D pair in both domains; and one object driving both homogenization approaches |
| [Generalized Kelvin ⇄ generalized Maxwell](@ref tut-kelvin-maxwell) | the exact conversion between the two representations: the interlacing that makes it unconditionally robust, the round trip at twenty branches, and two independent closed forms — the Zener relations and the Burgers relaxation function — as references |
| [Choosing a numerical Laplace inversion](@ref tut-laplace-inversion) | four algorithms measured against four exact pairs; why branch cuts are not the problem and oscillation is; the Gaver-Stehfest optimum and why more terms is worse; `ForwardDiff` straight through |
| [Frequency or time?](@ref tut-freq-vs-time) | the complex-modulus and time-domain ALV approaches, cross-checked on the same non-aging composite |
| [Volterra operators: interpolation and inversion](@ref tut-volterra-inversion) | histories and kernels between the instants, doubled instants for loads that jump, and the creep function by inverting the relaxation operator, checked against two closed-form pairs (Zener, aging Maxwell); convergence on uniform and logarithmic grids |
| [Aging viscoelastic schemes side by side](@ref tut-alv-schemes) | Dilute / Mori–Tanaka / Maxwell / PCW on one creep test; the aspect ratio; where the distribution shape decides the answer |
| [Aging creep: loading age against inclusion shape](@ref tut-aging-ages-aspect) | aging and morphology on the same output: three loading ages × three aspect ratios, and why the shape effect is an offset independent of the age |
| [Derivatives through the aging-viscoelastic calculation](@ref tut-alv-sensitivities) | `ForwardDiff` through the Volterra assembly: the `set_param` lens for RVE parameters, closure capture for moduli and relaxation times |
| [A creeping laminate](@ref tut-laminate-alv) | the exact multilayer in aging viscoelasticity: the same algebra with Volterra products in place of tensor products |
| [An aging layered spheroid, checked three ways](@ref tut-aging-layered-spheroid) | the confocal layered spheroid with aging layers against the elastic spheroid, the Eshelby solution of one spheroid, and the correspondence principle with a Laplace–Carson inversion; what aging changes |
| [Aligned spheroids in an aging matrix: an anisotropic reference](@ref tut-aging-anisotropic-reference) | the Hill kernel against a transversely isotropic aging medium and its loss of the major symmetry; that medium as the matrix of a second scale and as the running estimate of a self-consistent scheme with aligned grains, on the laws of [barthelemyIJSS2016](@cite) |

## Differentiation and solvers

The derivatives of an estimate, and what they are used for. Theory:
[Derivatives by automatic differentiation](@ref th-autodiff) and
[Second moments of the local fields](@ref th-second-moments).

| Page | What it shows |
| :--- | :--- |
| [Derivatives and sensitivities](@ref tut-sensitivities) | differentiate any result with `ForwardDiff`, no finite differences |
| [One derivative, several approaches](@ref tut-derivative-routes) | the coefficient of a tensor in each symmetry class that contains it, and the chain rule that relates the derivatives taken in two classes |
| [From derivatives to a strength criterion](@ref tut-strength-criteria) | those derivatives as a macroscopic strength criterion |
| [Nonlinear solvers for the self-consistent fixed point](@ref tut-nonlinear-solvers) | `NonlinearSolve.jl` instead of Picard, and sensitivities that agree either way |
| [Nonlinear homogenization by the secant method](@ref tut-secant-elastoplasticity) | elastic–perfectly plastic porous solid, closed by second moments |

## Symbolic computation

| Page | What it shows |
| :--- | :--- |
| [Symbolic spheres](@ref tut-symbolic-spheres) | the same tensor algebra on `SymPy` / `Symbolics` expressions: Eshelby/Hill tensors and the closed-form estimates |
| [Symbolic laminates: arithmetic and harmonic averages](@ref tut-symbolic-laminate) | the one microstructure whose effective behavior is a closed form, derived symbolically |
| [Symbolic viscoelasticity](@ref tut-symbolic-viscoelasticity) | models with symbolic parameters, and symbolic Laplace-Carson inversion: the Burgers relaxation function *derived* rather than transcribed, and precisely where the symbolic approach stops |

# [Roadmap](@id dev-roadmap)

!!! info "Before this page"
    [Architecture](@ref dev-architecture), for the sub-modules the items below
    extend.

This page lists what is left to do and, for the two areas where the boundary
is subtle, exactly which pieces of a cited paper are and are not implemented. What the
package already does is described in the [manual](@ref man-index) and the
[theory pages](@ref th-index).

## Open

- **Uses of the Hill tensor outside an ellipsoid.** [`hill_tensor`](@ref) gives
  the tensor at a point outside an ellipsoid or an ellipse
  ([theory](@ref th-hill-exterior)): in conduction for any conductivity, in
  elasticity for any stiffness. Not built on it yet: a function returning the
  local fields around an ellipsoidal inhomogeneity (the three lines of the
  theory page, §6), and the interaction terms of the assemblies at short
  distance, which still use multipole expansions. Not written: the tensor
  outside an infinite cylinder in space (the plane problem gives its
  transverse part only), outside a crack, and for an incompressible
  anisotropic matrix.
- **Cracks in conduction.** A resistive (Kapitza-like) crack is the scalar
  `α_interface`: exact inside the integral equation of a
  [`PlanarCrack`](@ref) (any contour, any anisotropy), an approximation exact in
  its two limits for the elliptic, ribbon and annular cracks
  ([manual](@ref man-cracks)). A conductive crack is [`ConductiveCrack`](@ref),
  for the penny crack only. Open: conductive cracks (elastic-membrane analog) of
  any shape, with an anisotropic conductivity in the plane of the crack, through
  a tensorial conduction COD; and an exact resistive COD for the elliptic,
  ribbon and annular cracks.
- **Multi-layer extensions.** Layers of a sphere transversely isotropic about
  the radius ship ([theory](@ref th-layered-sphere-radial)); a layer of general
  anisotropy with fixed axes does not have the symmetry of the sphere and is
  refused. Spheres that do not share a center ship in conduction and in
  elasticity ([`ExcenteredSphere`](@ref), a series of solid harmonics about the
  successive centers, [theory](@ref th-excentered-sphere)). Open: layers of
  general anisotropy; the pointwise fields of the excentered sphere and its
  averages per layer, the coefficients of every layer being already returned by
  [`excentered_conduction_solve`](@ref) and
  [`excentered_elasticity_solve`](@ref); the excentered sphere as a particle of a
  `MultipoleExpansion`, its answer to any harmonic being the same solve.
- **Laminate extensions:** viscoelastic *interface* laws (the interface types
  carry `Number` fields, so an aging interface needs a different carrier).
- `PairwiseDistribution` envelope [willis1982](@cite) for the PCW scheme.
- **Anderson acceleration with memory > 1 for the self-consistent schemes**,
  replacing `AndersonDefault` (Picard with relaxation, memory = 1). The type-II
  Anderson of the material laws (`_anderson`, depth 4, in
  `src/MaterialLaws/algorithms.jl`) is the starting point; it has to act on the
  canonical components of a tensor and carry dual numbers.
- **Aging Hill kernel against an anisotropic reference**
  ([theory](@ref th-visco-hill-aniso)), computed for ellipsoids, ellipses and
  infinite cylinders. Open:
  - **cracks and layered inclusions against an anisotropic aging medium**: the
    crack compliances and the layered recurrences are written for an isotropic
    one, so that the self-consistent and differential schemes take them with an
    isotropic estimate only, and no scheme takes cracks in an anisotropic aging
    matrix;
  - a **route for an orthotropic reference and an ellipsoid of the same axes**,
    between the quadrature over the polar angle and the one over the half
    sphere, if cells of that symmetry come to dominate a computation;
  - the **Newton solver** of the self-consistent schemes off the isotropic
    class, and the asymmetric self-consistent, differential and order-2 schemes
    in a cell of the plane with an anisotropic estimate;
  - the Gauss–Legendre nodes of the rule come from the package's own
    `gauss_legendre_nodes`; they would come from TensND once it exposes the
    nodes of its rules over the sphere and the circle.
- Optional structured `TensTI{4,T,8}` fast path for the ALV TI schemes: the
  structured classes stop at five and six coefficients, so the exact azimuthal
  average falls back to dense blocks.
- **Laplace-Carson viscoelasticity** (see [the theory](@ref th-laplace-carson)
  and the [model manual](@ref man-rheological-models)):
  - **anisotropic tensor pairings.** Only [`IsoRheology`](@ref) exists; a
    transversely isotropic model would need six scalar channels and the
    corresponding `TensTI` assembly.
  - **aging models in the catalog.** `LogarithmicCreep` is the non-aging
    skeleton of a law that is normally written with age-dependent `E`, `C` and
    `τ`. An aging law is written today as a two-argument [`ViscoLaw`](@ref)
    `(t, t′)` for [`homogenize_alv`](@ref), which the Laplace-Carson route
    cannot carry; the catalog has no ready-made one.
- **Finite-element coupling** (see
  [Finite-element coupling](@ref fe-coupling)):
  - the **consolidation column** of [barthelemyARMA2011](@citet) § 3.1, models
    M1/M2/M3: the case where a family actually *closes* during the loading.
    Nothing new is needed for it: it is a driver, not a capability.
  - the paper's **self-consistent permeability**, whose matrix concentration factor
    (order-2 Hill tensor of the effective medium) the simpler estimate in
    `fracture_permeability` omits. It is worth ≈ 50× on the ARMA microstructure;
    the [well test](@ref fe-arma2011-scope) quantifies exactly what it costs.
  - drivers for Gridap (the Gridap extension serves only the
    [FE inclusions](@ref man-fe-inclusions)) and an Abaqus-shaped UMAT.
    FEniCSx has its [backend](@ref fe-fenicsx).
- **Finite-element inclusions**, behind the `FEBackend` interface (see
  [FE inclusions](@ref man-fe-inclusions)):
  - an **anisotropic reference medium**. The corrected boundary data needs
    ``\operatorname{\mathbf{grad}}\,\mathbb G``, which `green_function_aniso` does not expose; the
    Pan-Chou closed form in the transversely isotropic case, or a differentiated
    Barnett-Willis integral, would.
  - several off-center inclusions, or an off-center core in a
    **non-spherical envelope**. Nested coaxial spheroids are
    [`FEAxiLayeredSpheroid`](@ref).
  - **transport for the crack**, the 3 + 3 declination being elastic only.
  - **solid** supershape inclusions, which would need the inclusion meshed too
    and would enter level B with two measured tensors.
- **Gaussian approximation** (see [Planar cracks of any contour](@ref th-gaussian-cracks)
  and [Heterogeneities of any shape](@ref th-gaussian-volume)):
  - an **anisotropic reference medium for `GaussianInclusion`**: the smoothed
    Green operator as a plane-wave integral over the unit sphere, with the
    Fourier symbol the Hill tensors already use.
  - the **layer next to the surface of a heterogeneity**, which limits the
    accuracy to a few percent: subtracting the uniform part of the polarization
    and applying to it the Hill field of the sharp shape.
  - **cracks that interact, or are not flat**: Gaussians in the tangent plane of
    each node, a dense system, and the cell in an effective field of
    Markov and Kanaun [markovkanaun2014, kanaunmarkov2014](@cite).
  - intensity factors of a `PlanarCrack` within less than the 1 to 2 % that
    the present fit of the opening near the front reaches.
- **Neural-surrogate inclusions** (see
  [Neural-surrogate inclusions](@ref man-neural-inclusions)): an
  **anisotropic reference medium**, which needs a feature set describing it.

## [The elastic layered spheroid — what is left](@id dev-elastic-spheroid)

The derivation, which is not in the literature, is on
[its theory page](@ref th-spheroid-elasticity); this section is what remains of
the module and the traps that apply to it.

### What remains

- **Pointwise fields.** The solver returns harmonic amplitudes, so `u`, `ε` and
  `σ` at a point are a matter of summing modes — the conduction side already
  offers that through `local_temperature` and its siblings.
- **An arbitrary axis.** The elementary problems are written about `ê₃`;
  `spheroid_strain_concentration` refuses a tilted spheroid rather than
  rotating the result for you.

### Imperfect interfaces

Springs (`SpringInterface`) and membranes (`MembraneInterface`) ship, but they
do not fit the exact scheme of the perfect interface: either law brings a
length of its own into the matching condition, which then stops being a
polynomial identity in ``p``. The projection is a truncated one and the banding
is lost; the number of degrees kept per family is the parameter to watch, and
its convergence is measured on the theory page, for
[the spring](@ref th-spheroid-imperfect) and for
[the membrane](@ref th-spheroid-membrane). A thin confocal interphase is not a
substitute for a uniform interface: such a shell is exactly ``\omega`` times
thicker at the equator than at the pole.

Open: the membrane on a spheroid inside a `MultipoleExpansion`, which takes
springs only.

### The four traps, each of which shipped once

1. **Never run `Qₙ` upward.** `Qₙ` is the *minimal* solution of the Legendre
   three-term recurrence: upward, the seed's rounding error picks up the
   dominant `Pₙ` and is amplified by `ρ^{2n}`, `ρ = |x + √(x²−1)|`. Measured
   against the same recurrence at 600 bits, an upward `Q₁₅(5)` was wrong by a
   relative `1.3e13`. Use `legendre_odd`, which already chooses the direction
   from `ρ` — and note the choice runs **both ways**: Miller's downward
   recurrence is the wrong answer when `ρ ≈ 1` (a nearly degenerate spheroid),
   where it needs thousands of steps and upward loses nothing. Forcing Miller
   there returned a `Q` good to only `2e-7`.

2. **Impose regularity, never recover it.** In the matrix every growing
   amplitude above the degree carried by the remote field vanishes
   *identically*. Recomputing that block through the layer transfer leaves the
   linear solve's `O(1e-17)` residue, and `P_{2r-1}(q) ~ q^{2r-1}` amplifies it
   past `1e40` a few hundred radii out. Elasticity makes this **worse**, not
   better: Papkovich–Neuber carries a scalar *and* a vector potential, so there
   are several families of growing modes to zero out rather than one. The same
   applies at the core, where the singular amplitudes must be written down as
   exact zeros — see `_shear_amplitude_seq` in `LayeredSpheres`.

3. **An oblate spheroid carries a complex `q`.** Anything that tests, branches
   on, or divides by a coordinate must cope with `Complex`. Two live examples:
   a guard written `is_hard_numeric(typeof(q))` refuses every oblate particle,
   because it is `abs(q)` that is ordered; and `z / (Inf + 0im)` is
   `NaN + NaN im` where the real division would have given `0`, which turned
   every on-axis evaluation into a silent `NaN`.

4. **The chart is singular on the revolution axis.** At `|p| = 1`, `h_p` is
   infinite and `h_φ` vanishes. Every `0/0` the naive expressions carry there
   turned out to be *removable*, and removable exactly — no asymptotics — once
   the convention `P¹ₙ = -p̄ P′ₙ` is used to cancel the `p̄` of `h_φ` and the
   Legendre equation is used to eliminate `P″ₙ`. Expect the same in elasticity,
   and expect the same trap: the naive form returns a plausible-looking `NaN`
   or, worse, a finite number. **The check that catches a wrong removal is that
   the field on the axis must not depend on the azimuth `φ`**, which is
   undefined there — a wrong coefficient makes it depend on how the point was
   addressed.

### How to validate it

The conduction module was validated against the C++ reference on **effective
properties** and passed — while carrying traps 1 and 2. Integral quantities
sample the field only near the particle and at low truncation; they do not
certify the field that produces them. So:

- check the **pointwise** field, not only the averages;
- check it **far** from the particle, where the growing modes bite;
- check that the answer does **not depend on `Nseries`** — that single test
  would have caught both trap 1 and trap 2 at once;
- reduce to the closed form in every degenerate limit, **including extreme
  aspect ratios** (a 1:60 flat disc is where `ρ → 1` and the recurrence choice
  flips);
- validate special functions against an **outside** reference. Evaluating the
  new algorithm in wider precision only confirms itself; the reference used in
  `test/LayeredSpheroids/test_legendre_stability.jl` is the *original* upward
  recurrence at 600 bits, where the instability does not bite.

## Multipole expansion method — remaining pieces

[`MultipoleExpansion`](@ref) treats three-dimensional assemblies in an
isotropic matrix: spheres, layered or not, in conduction, finite or periodic
([theory](@ref th-mem)), with their concentration tensors and
`multipole_coefficients`; spheroids, layered or not, in conduction
([theory](@ref th-mem-spheroids)); ellipsoids in conduction, perfectly bonded or
with a Kapitza interface ([theory](@ref th-mem-ellipsoids)); spheres in
elasticity ([theory](@ref th-mem-elasticity)); spheroids and ellipsoids in
elasticity, perfectly bonded or with springs
([theory](@ref th-mem-spheroids-elasticity),
[theory](@ref th-mem-ellipsoids-elasticity)); penny-shaped cracks in conduction
and in elasticity ([theory](@ref th-mem-cracks)). In conduction, the
constituents may also be anisotropic, with a matrix orthotropic in the axes of
the assembly ([theory](@ref th-mem-anisotropic)). The geometry of every
particle may carry derivatives; extended precision is reached for spheres and,
in conduction, for one spheroid, crack or perfectly bonded isotropic ellipsoid
in a finite domain. What the works of Kushch contain beyond that, in the order
in which it is to be added:

- **Local fields** at a point of a sphere, from the regular field it receives,
  and the parameter lens of a radius for a layered sphere.
- **Concentration tensors in elasticity**: unlike in conduction, a regular
  solution other than the uniform strain (the third one at the degree 2) has a
  non-zero mean strain over a ball, so the averages need the field inside each
  sphere and not the received uniform strain alone.
- In assemblies of spheroids, the stress intensity factors of the cracks
  ([kushch2013](@cite), chapter 7), layers, and the stress concentrations at the interfaces of spheroids and
  ellipsoids; the fields of each spheroid and ellipsoid in conduction; particles whose axes differ from those of an
  anisotropic matrix, and imperfect interfaces with an anisotropic matrix
  [kushch2017](@cite).
- A transversely isotropic elastic matrix, and fiber composites in 2D (a
  plane assembly is refused).
- Extended precision for interacting spheroids, cracks and ellipsoids, for the
  surface integrals of an ellipsoid (Kapitza interface, anisotropic
  conductivity) and for the elastic responses of spheroids, cracks and
  ellipsoids: the truncations of the translations, the surface rule and the
  spherical form would have to follow the precision. Such numbers are refused
  there.

## N-body schemes — remaining pieces

This is the detail of what the references of the equivalent inclusion method
and of the cluster model contain and the implementation does not. See
[the theory page](@ref th-interaction) for the shared interaction kernel.

- **The cost of the anisotropic operator in space.** It is a quadrature differentiated
  twice with forward-mode AD: about 50 µs per interaction tensor at 32 nodes
  against about 0.4 µs for the isotropic closed form. Deriving the second gradient of the line integral
  analytically (the classical approach) would recover most of that, and would
  matter for assemblies of more than a few dozen particles in an anisotropic
  reference.
- **Polarization orders `p ≥ 1`** [brisard2014](@cite), which need the
  influence *pseudotensors* of their Appendix C — not tensors, with their own
  change-of-basis machinery, generated by the authors with a computer algebra
  system. Only `order = 0` is implemented; a higher order raises an error.
- **Their Table 2** (polydisperse spheres at `φ = 0.45` in a spherical SVE)
  needs a polydisperse close-packing generator; `random_assembly` is
  monodisperse.
- **The slender-fiber specialization** of [martin2023](@citet): the interaction
  integrals are reachable through the `:quadrature` back-end, with a prolate
  `Ellipsoid` standing for the fiber, but the axial
  polynomial enrichment and the finite-element self-influence coefficients are
  not implemented, and `Cylinder` is not accepted by the pair kernel.

## Where to go next

The API chapter follows, starting with
[Elliptic integrals — API](@ref api-elliptic); [API — Core](@ref api-core)
documents the abstractions that every sub-module extends.

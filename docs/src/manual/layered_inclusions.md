# [Layered inclusions](@id man-layered)

!!! info "Before this page"
    [The radial problem](@ref th-radial-problems),
    [Layered sphere](@ref th-layered-sphere),
    [Layered cylinder](@ref th-layered-cylinder),
    [Layered spheroids](@ref th-layered-spheroid) and
    [The elastic layered spheroid](@ref th-spheroid-elasticity), where the
    algebra behind the families used below is derived: the Hervé–Zaoui
    transfer matrices and the systems of the first order of the sphere and of
    the cylinder, the confocal spheroidal harmonics and the Papkovich–Neuber
    elastic solution.

## What this is

A layered inclusion is a **pattern**, not a shape: a core surrounded by
concentric shells, each with its own moduli, embedded in the matrix as one
object. It is what a coated particle, a hydrated cement grain or an
interphase-bearing fiber actually is.

The strain is **not uniform inside it**, so Eshelby's result does not apply and
it has no Hill tensor. What it does have is a volume-averaged concentration
tensor, computed exactly by a recurrence over the layers, and that is all a
scheme needs — the family enters through
[level B](@ref man-custom-inclusions), supplying both concentration tensors
directly.

Five families are shipped, and they share their whole surface:

| Type | Geometry | Layers | Physics |
|:--|:--|:--|:--|
| [`LayeredSphere`](@ref MeanFieldHomogenization.LayeredSpheres.LayeredSphere) | concentric spheres | isotropic or transversely isotropic about the radius, uniform or graded | elasticity, conduction, aging viscoelasticity |
| [`ExcenteredSphere`](@ref MeanFieldHomogenization.ExcenteredSpheres.ExcenteredSphere) | nested spheres of different centers | isotropic | elasticity and conduction |
| [`LayeredCylinder`](@ref MeanFieldHomogenization.LayeredCylinders.LayeredCylinder) | coaxial infinite cylinders | isotropic, transversely isotropic about the axis or about the radius, uniform or graded | elasticity, conduction, aging viscoelasticity |
| [`LayeredSpheroid`](@ref MeanFieldHomogenization.LayeredSpheroids.LayeredSpheroid) | **confocal** spheroids | isotropic | elasticity and conduction |
| [`LayeredEllipsoid`](@ref MeanFieldHomogenization.LayeredEllipsoids.LayeredEllipsoid) | **confocal** ellipsoids of three unequal axes | isotropic | conduction |

The general syntax comes first below; the five geometries, and what is
specific to each, come after.

## The general syntax

### 1. Build it: radii, then moduli, one per layer

```@example layered
using MeanFieldHomogenization, TensND

sphere = LayeredSphere(
    (0.5, 0.75, 1.0),                                   # ascending radii
    (iso_stiffness(10.0, 5.0),                          # core
     iso_stiffness(20.0, 9.0),                          # first shell
     iso_stiffness(35.0, 15.0)),                        # outer shell
)
```

Radii ascend, with ``r_0 = 0`` implicit; layer ``k`` lies between ``r_{k-1}``
and ``r_k``. **The constituent properties live in the geometry object**, not in
the `Dict` handed to `add_phase!` — a layered inclusion has no single stiffness
for a phase property to carry, and the `Dict` is a placeholder the kernel
ignores.

That also means **one object per physics**: a tuple of `Tens{4,3}` for
elasticity, a tuple of `Tens{2,3}` for conduction. Mixing them is a constructor
error rather than a wrong answer.

A coated fiber is built with the same two tuples, its radii being measured from
its axis; the axis, ``\underline e_3`` unless `axis` gives another one, is the
one thing a cylinder adds ([Coaxial cylinders](@ref man-layered-cylinders) below):

```@example layered
cylinder = LayeredCylinder(
    (0.5, 0.75, 1.0),                                   # ascending radii, from the axis
    (iso_stiffness(10.0, 5.0),                          # core
     iso_stiffness(20.0, 9.0),                          # first coating
     iso_stiffness(35.0, 15.0)),                        # outer coating
)
```

Everything that follows on this page is written for the sphere and holds for
the cylinder unchanged.

### 2. Use it like any other inclusion

```@example layered
C₀ = iso_stiffness(30.0, 12.0)

rve = RVE()
add_phase!(rve, :m, Sphere(), Dict(:C => C₀); fraction = :rest)
add_phase!(rve, :grains, sphere, Dict(:C => C₀); fraction = 0.3)

k_mu(homogenize(rve, MoriTanaka(), :C))    # bulk and shear moduli
```

Every scheme accepts it, orientation averaging and the sensitivity API included.
Because the inclusion is heterogeneous the package uses its exact identities
``\mathbb N = \mathbb A_{\sigma\varepsilon} - \mathbb C_0:\mathbb A_{\varepsilon\varepsilon}``
and ``\mathbb H = (\mathbb A_{\varepsilon\varepsilon} - \mathbb S_0:\mathbb
A_{\sigma\varepsilon}):\mathbb S_0``, which need no ``\mathbb C_1`` at all.

Supplying the layer fractions and properties — which these types know from their
own geometry — also unlocks the `Voigt` and `Reuss` bounds, which a
heterogeneous inclusion cannot otherwise serve.

### 3. Imperfect interfaces

One interface per radius, the last being the boundary with the matrix:

```@example layered
coated = LayeredSphere(
    (0.5, 1.0), (iso_stiffness(10.0, 5.0), iso_stiffness(35.0, 15.0));
    interfaces = (PerfectInterface{Float64}(), SpringInterface(1e3, 5e2)),
)
```

| Type | Models | Jump |
|:--|:--|:--|
| `PerfectInterface` | continuity | none |
| `SpringInterface` | a compliant film | displacement |
| `MembraneInterface` | a stiff film | traction |
| `KapitzaInterface` | thermal contact resistance | temperature |
| `SurfaceConductiveInterface` | a conductive coating | flux |

!!! warning "`SpringInterface` takes stiffnesses, not compliances"
    `SpringInterface(kn, kt)` — normal and tangential **stiffnesses**. The
    compliances are what the solver stores internally, and
    [`spring_compliances`](@ref MeanFieldHomogenization.LayeredSpheres.spring_compliances)
    / [`spring_stiffnesses`](@ref MeanFieldHomogenization.LayeredSpheres.spring_stiffnesses)
    convert. Passing a compliance where a stiffness is expected is silent and
    inverts the physics: a very compliant film reads as a very stiff one.

The matrix an interface applies to the state of a mode, outside from inside, is
[`interface_transfer`](@ref MeanFieldHomogenization.LayeredSpheres.interface_transfer):
`Val(:spherical)` for ``(u_r, \sigma_{rr})``, `Val(:deviatoric)` for
``(U, W, \sigma_{rr}, \sigma_{r\theta})``, and, in conduction, no mode for
``(\hat T, \hat q_n)``. The arguments after the interface are the moduli of the
inner layer and the radius.

```@example layered
interface_transfer(SpringInterface(1e3, 5e2), 10.0, 5.0, 0.5, Val(:spherical))
```

```@example layered
interface_transfer(MembraneInterface(2.0, 1.0), 10.0, 5.0, 0.5, Val(:deviatoric))
```

```@example layered
interface_transfer(KapitzaInterface(0.1), 1.0, 0.5)
```

An opening spring adds strain that belongs to no layer. The concentration
tensor of the whole sphere, which the schemes use, counts it, including the
opening of the outer interface, as Echoes does. `external = false` leaves that
last one to the matrix:

```@example layered
gradient_gradient_concentration(coated, C₀, C₀)                     # what the schemes use
gradient_gradient_concentration(coated, C₀, C₀; external = false)   # outer opening excluded
```

The averages of the next section are over the material and count no opening.
[Layered sphere, section 5](@ref th-layered-sphere-jumps) derives the jump terms and
lists the options, per layer included. A Kapitza resistance is treated the
same way in conduction.

### 4. Reading inside the inclusion

The layer averages, and the pointwise fields, are the reason to model a pattern
rather than an equivalent homogeneous particle:

The **averages** read off the geometry directly:

```@example layered
ε∞ = TensISO{3}(1.0)                       # a hydrostatic remote strain

layer_gradient_average(sphere, C₀, ε∞, 2)    # mean strain in shell 2
sphere_gradient_average(sphere, C₀, ε∞)      # over the whole inclusion
```

The **pointwise** fields go through a solved object, built once and reused —
it holds the harmonic amplitudes, so evaluating a profile costs one solve and
not one per point:

```@example layered
fields = LayeredSphereFields(sphere, C₀)

local_gradient(fields, [0.0, 0.0, 0.6], ε∞)  # at a point, Cartesian
local_flux(fields, 0.6, 0.0, 0.0, ε∞)    # or spherical, r θ φ
layer_index(sphere, 0.6)                     # which layer that radius is in
```

with `local_displacement`, `local_temperature`, `local_gradient`, `local_flux`
and the four `local_*_*_concentration` couplings alongside. One binding serves both
families, and the transport fields come from `LayeredSphereTransportFields`.

The vector-valued results (displacement, temperature gradient, flux, and their
averages in conduction) are order-1 tensors in the canonical basis, like every tensor of
the package: `components(u)` gives the `Vec` of their components.

!!! tip "`side` at an interface"
    A radius that falls *on* an interface is ambiguous, and across a
    `SpringInterface` the displacement jumps. `side = :outer`
    (the default) or `:inner` selects the limit; `layer = k` forces one.

Three checks come free and are worth using on a new configuration:
``\underline{\operatorname{div}}\,\boldsymbol\sigma = \underline 0``, ``\boldsymbol\varepsilon = \operatorname{\mathbf{grad}}^{\mathrm{s}}\,\underline u``,
and the continuity of tractions across every interface — with the displacement
jump matching the interface law where there is one.

### [5. The moduli of a layer, in every notation](@id man-layered-moduli)

A layer is entered by its modulus, a tensor of TensND, and TensND reads the
constants of a material in several notations. The same constructors serve the
layers of a sphere and of a cylinder:

| Layer | Entered as |
|:--|:--|
| isotropic stiffness | `iso_stiffness(κ, μ)`, `iso_stiffness_young_poisson(E, ν)`, or any other pair of moduli |
| isotropic conductivity | `TensISO{3}(k)` |
| transversely isotropic about the axis of a cylinder | `ti_from_constants(c₁, c₂, c₃, c₄, c₅, axis; form, role = :stiffness)` |
| transversely isotropic about the radius | `radial_ti(chart, c₁, c₂, c₃, c₄, c₅; form, role = :stiffness)`, with `SphericalChart()` or `CylindricalChart()` |
| conductivity, transversely isotropic | `TensTI{2}(k_T, k_A, axis)` about the axis, `radial_ti(chart, k_t, k_r)` about the radius |
| graded | a function `r -> ` one of the isotropic or radial tensors above, a [`GradedLayer`](@ref) or a [`PowerLawLayer`](@ref) |

The keyword `form` says how the five constants are read, the axis of the
material being its direction 3 (the fiber axis, or the radial direction):

| `form` | Constants | |
|:--|:--|:--|
| `:hill` | ``(k, l, m, n, p)`` | Hill's moduli: ``k = \tfrac12(C_{1111} + C_{1122})``, ``l = C_{1133}``, ``m = \tfrac12(C_{1111} - C_{1122})``, ``n = C_{3333}``, ``p = C_{2323}`` |
| `:components` | ``(C_{1111}, C_{1122}, C_{1133}, C_{3333}, C_{2323})`` | the default of `ti_from_constants` |
| `:engineering` | ``(E_1, E_3, \nu_{12}, \nu_{31}, G_{31})`` | Young moduli across and along the axis, Poisson ratios, axial shear modulus |
| `:hoenig` | ``(E, \nu_1, \nu_2, H, \Gamma)`` | Hoenig's parameters |
| `:walpole` | ``(\ell_1, \ell_2, \ell_3, \ell_5, \ell_6)`` | the default of `radial_ti` |

!!! warning "The engineering constants build a compliance unless told otherwise"
    With `form = :engineering` or `:hoenig`, TensND builds the **compliance** of
    the material by default. A layer is a stiffness: pass `role = :stiffness`.
    Hill's moduli and the components are those of the tensor itself, and need
    no `role`.

!!! warning "Each notation has its own order, and the Walpole coefficients are five"
    - Five numbers given in the order of another notation build a valid layer,
      of another material, without any error. Hill's moduli are
      ``(k, l, m, n, p)``; the Walpole coefficients
      ``(\ell_1, \ell_2, \ell_3, \ell_5, \ell_6)`` start with the one along the
      axis and carry factors: ``\ell_1 = n``, ``\ell_2 = 2k``,
      ``\ell_3 = \sqrt2\,l``, ``\ell_5 = 2m``, ``\ell_6 = 2p``.
    - `radial_ti(chart, c₁, …, c₅)` **without `form` reads Walpole
      coefficients**, not Hill's moduli: write `form = :hill`, or the keywords
      `n, l, k, m, p`, for the latter.
    - `walpole_coeffs(t)` of TensND returns **six** coefficients, ``\ell_4 = \ell_3``
      included, whereas a layer takes **five**, without ``\ell_4``: the six
      cannot be passed back as they are.
    - The axis of these notations is the direction 3 of the constants: the
      fiber axis for `ti_from_constants`, the **radial** direction for
      `radial_ti`, so that ``E_3`` is then the modulus along the radius.

    The definitions, the relations between the notations and the three lengths
    in which the Walpole coefficients are read are in the documentation of
    TensND: [Transversely isotropic parametrizations](@extref TensND th-ti-parametrizations),
    [The Walpole basis](@extref TensND th-walpole) and
    [Parametrizations and conversions](@extref TensND man-parametrizations).

Hill's moduli about the radius are also taken by name,
`radial_ti(chart; n, l, k, m, p)`. [`hill_moduli`](@extref TensND TensND.hill_moduli)
reads them back from a tensor or from a field, and `ti_constants(t; form, role)`
the constants of any form, which converts one notation into another
([Hill form](@extref TensND th-ti-hill)). Here a shell
transversely isotropic about the radius is entered by Hill's moduli, read in
engineering constants, and entered again by those:

```@example manlayered_forms
using MeanFieldHomogenization, TensND
chart = SphericalChart()
shell = radial_ti(chart, 19.0, 5.0, 11.0, 12.0, 4.0; form = :hill)          # k, l, m, n, p about the radius
Eₜ, Eᵣ, νₜ, νᵣₜ, Gᵣₜ = ti_constants(shell.pattern; form = :engineering, role = :stiffness)
```

```@example manlayered_forms
same = radial_ti(chart, Eₜ, Eᵣ, νₜ, νᵣₜ, Gᵣₜ; form = :engineering, role = :stiffness)
core, C₀ = iso_stiffness(40.0, 20.0), iso_stiffness(10.0, 6.0)
contribution(layer) = TensND.coefficients(property_contribution(LayeredSphere((0.6, 1.0), (core, layer)), C₀, C₀))
contribution(shell), contribution(same)
```

and a fiber transversely isotropic about its axis by its engineering
constants, with Hill's moduli read from it:

```@example manlayered_forms
ez = (0.0, 0.0, 1.0)
carbon = ti_from_constants(15.0, 230.0, 0.07, 0.2, 15.0, ez; form = :engineering, role = :stiffness)   # E₁, E₃, ν₁₂, ν₃₁, G₃₁
hill_moduli(carbon)
```

```@example manlayered_forms
fiber = LayeredCylinder((0.8, 1.0), (carbon, iso_stiffness(4.0, 1.5)))
hill_moduli(best_fit_ti(property_contribution(fiber, iso_stiffness(3.0, 1.2)), ez))
```

## The five geometries

### Concentric spheres

[`LayeredSphere`](@ref MeanFieldHomogenization.LayeredSpheres.LayeredSphere) is
the classical Hervé–Zaoui pattern: concentric layers, any number of them, both
physics. Nothing constrains the radii but that they ascend. Its tensors are
isotropic and have no axis, and the reference medium must be isotropic too;
since a cell of isotropic phases keeps every scheme in that class, the
self-consistent and differential schemes take it with an ordinary spherical
matrix ([Layered sphere, section 8](@ref th-layered-sphere)). The tutorials
[n-layer sphere: volume-averaged concentration tensors](@ref tut-layered-sphere)
and [n-layer sphere: pointwise fields](@ref tut-layered-sphere-local-fields)
work through one in detail.

#### Layers transversely isotropic about the radius

A layer may have the radial direction as its symmetry axis, at every point. It
is then a field of TensND, `radial_ti(SphericalChart(), …)`, in place of an
isotropic tensor, given by its Hill moduli about ``\underline{e}_r``, by any
other [notation](@ref man-layered-moduli) of a transversely isotropic material
or, in conduction, by its tangential and radial conductivities
([theory](@ref th-layered-sphere-radial)).

```@example manlayered_radial
using MeanFieldHomogenization, TensND
core = iso_stiffness(40.0, 20.0)
shell = radial_ti(SphericalChart(); n = 12.0, l = 5.0, k = 19.0, m = 11.0, p = 4.0)
particle = LayeredSphere((0.6, 1.0), (core, shell))

rve = RVE()
add_phase!(rve, :M, Sphere(), Dict(:C => iso_stiffness(10.0, 6.0)); fraction = :rest)
add_phase!(rve, :I, particle, Dict(:C => core); fraction = 0.3)
k_mu(homogenize(rve, MoriTanaka(), :C))
```

The interfaces, the schemes and the mean tensors of the sphere and of its
layers are those of the isotropic sphere. A coefficient of a layer is a
parameter, named in the frame that turns with the point, and the second
moments of the strain in a layer are obtained along a radial field
([Sensitivities](@ref man-sensitivities-layers)):

```@example manlayered_radial
derivative(rve, MoriTanaka(), layer_param(:I, 2, :Crrrr); indexer = C -> k_mu(C)[2])
```

```@example manlayered_radial
conducting = LayeredSphere((0.6, 1.0), (TensISO{3}(5.0), radial_ti(SphericalChart(), 0.2, 0.6)))   # tangential, radial
property_contribution(conducting, TensISO{3}(1.0))
```

#### A zone whose moduli vary with the radius

An interphase is often not a uniform shell: its moduli vary from those at the
surface of the particle to those of the matrix. Such a zone is entered as thin
uniform layers that follow its profile. `graded_layers` cuts it and reads the
profile at the mid-radius of each layer:

```@example manlayered_graded
using MeanFieldHomogenization, TensND
a, K_m = 1.0, 2.0                                       # radius of the particle, conductivity of the matrix
profile(r) = TensISO{3}(K_m * (1 - 0.5 * (a / r)^10))   # conductivity halved at the particle
radii, moduli = graded_layers(profile, a, 3a, 40)       # 40 layers of equal thickness between a and 3a
particle = LayeredSphere((a, radii...), (TensISO{3}(10.0), moduli...))
layer_count(particle)
```

The radii may also be given, as a vector or a tuple, to refine the layers
where the profile is steep. The response of the layers tends to that of the
graded zone as the square of their thickness;
[A graded interphase around a spherical particle](@ref app-graded-interphase)
measures it against an exact solution. The radii and moduli returned serve a
`LayeredCylinder` as well.

The profile itself may be the modulus of one layer: a function of the radius is
integrated across the layer, to a tolerance that [`GradedLayer`](@ref) sets
([theory](@ref th-radial-problems)). Its values are isotropic tensors or fields
transversely isotropic about the radius.

```@example manlayered_graded
graded = LayeredSphere((a, 3a), (TensISO{3}(10.0), profile))
property_contribution(graded, TensISO{3}(K_m)), property_contribution(particle, TensISO{3}(K_m))
```

```@example manlayered_graded
tight = LayeredSphere((a, 3a), (TensISO{3}(10.0), GradedLayer(profile; reltol = 1.0e-12)))
property_contribution(tight, TensISO{3}(K_m))
```

A layer whose moduli follow a power of the radius,
``\mathbb{C}(r) = \mathbb{C}_{\mathrm{ref}}\,(r/r_{\mathrm{ref}})^\beta``, is
crossed exactly by a [`PowerLawLayer`](@ref):

```@example manlayered_graded
shell = PowerLawLayer(TensISO{3}(K_m), -2.0; at = 3a)       # K_m at r = 3a, as r⁻² inside
property_contribution(LayeredSphere((a, 3a), (TensISO{3}(10.0), shell)), TensISO{3}(K_m))
```

These layers take the interfaces of the others and enter the schemes as they
do. Real, complex and dual numbers go through the integration; the pointwise
fields are not available with them. An elastic zone whose bulk and shear
moduli are functions of the radius, with a spring and a membrane at chosen
radii, is worked through in
[Graded isotropic layers with interfaces at given radii](@ref tut-graded-layers-interfaces).

### [Spheres that do not share a center](@id man-excentered-sphere)

[`ExcenteredSphere`](@ref MeanFieldHomogenization.ExcenteredSpheres.ExcenteredSphere)
takes one more tuple than the layered sphere, the centers of its interfaces,
each sphere strictly inside the next. A core of radius 0.5 moved by 0.3 along
``\underline e_3`` inside a coating of radius 1, behind a Kapitza resistance:

```@example manlayered_excentered
using MeanFieldHomogenization, TensND
core, coating, K₀ = TensISO{3}(10.0), TensISO{3}(2.0), TensISO{3}(1.0)
off = ExcenteredSphere((0.5, 1.0), ((0.0, 0.0, 0.3), (0.0, 0.0, 0.0)), (core, coating);
    interfaces = (KapitzaInterface(0.1), PerfectInterface{Float64}()))
canonical_components(property_contribution(off, core, K₀))
```

The tensors are no longer isotropic: the line of the centers is an axis of the
particle. It enters the schemes as the other families do:

```@example manlayered_excentered
rve = RVE()
add_phase!(rve, :matrix, Sphere(), Dict(:K => K₀); fraction = :rest)
add_phase!(rve, :grains, off, Dict(:K => core); fraction = 0.3)
canonical_components(homogenize(rve, MoriTanaka(), :K))
```

Elasticity takes the same particle with stiffnesses, and the springs and
membranes of the layered sphere on its interfaces:

```@example manlayered_excentered
grain = ExcenteredSphere((0.5, 1.0), ((0.0, 0.0, 0.3), (0.0, 0.0, 0.0)),
    (iso_stiffness(50.0, 30.0), iso_stiffness(2.0, 1.0));
    interfaces = (SpringInterface(100.0, 50.0), PerfectInterface{Float64}()))
cell = RVE()
add_phase!(cell, :paste, Sphere(), Dict(:C => iso_stiffness(10.0, 6.0)); fraction = :rest)
add_phase!(cell, :grains, grain, Dict(:C => iso_stiffness(50.0, 30.0)); fraction = 0.3)
round.(mandel(homogenize(cell, MoriTanaka(), :C), CanonicalBasis{3, Float64}())[[1, 3], [1, 3]]; digits = 4)
```

The solution is a series of solid harmonics about the successive centers,
truncated at the degree `nmax` (12 by default in conduction, 8 in elasticity),
which every function above takes as a keyword. The error decreases
geometrically with it, and more slowly as two spheres come close
([Excentered sphere, sections 5 and 6](@ref th-excentered-sphere)). The layers
and the reference medium are isotropic; with equal centers, use `LayeredSphere`,
whose solution is closed.

### [Coaxial cylinders](@id man-layered-cylinders)

[`LayeredCylinder`](@ref MeanFieldHomogenization.LayeredCylinders.LayeredCylinder)
is a coated fiber: an infinite core and coatings of ascending radii around an
axis, ``\underline e_3`` unless `axis` says otherwise. Its layers, and the
reference medium, may be transversely isotropic about that axis, which is the
symmetry of an aligned-fiber composite; a self-consistent or a differential
scheme on aligned fibers then stays within it.

```@example layered
ti(k, l, m, n, p) = ti_from_constants(k, l, m, n, p, (0.0, 0.0, 1.0); form = :hill)  # Hill's moduli about e₃
fiber = LayeredCylinder(
    (0.8, 1.0),
    (ti(30.0, 12.0, 9.0, 150.0, 14.0),                  # carbon-like core
     iso_stiffness(4.0, 1.5)),                          # isotropic sizing
    interfaces = (SpringInterface(20.0, 12.5), PerfectInterface()),
)
N = property_contribution(fiber, iso_stiffness(3.0, 1.2))
ti_constants(best_fit_ti(N, (0.0, 0.0, 1.0)))
```

Its tensors are transversely isotropic about the axis; the concentration
tensor has no major symmetry, the axial and in-plane loadings being coupled.
The derivation is on [Layered cylinder](@ref th-layered-cylinder).

A layer may also be transversely isotropic about the radial direction of the
section (a wound or a deposited material), as a field of the cylindrical chart,
and its moduli may vary with the radius, as for the sphere
([theory](@ref th-layered-cylinder-radial)):

```@example layered
wound = radial_ti(CylindricalChart(), 19.0, 5.0, 11.0, 12.0, 4.0; form = :hill)        # Hill's moduli (k, l, m, n, p) about e_r
softening(r) = iso_stiffness(4.0 / r, 1.5 / r)                                          # a profile, for 0.8 < r < 1
wrapped = LayeredCylinder((0.6, 0.8, 1.0), (ti(30.0, 12.0, 9.0, 150.0, 14.0), wound, softening))
ti_constants(best_fit_ti(property_contribution(wrapped, iso_stiffness(3.0, 1.2)), (0.0, 0.0, 1.0)))
```

The axis may point in any direction ``\underline n``, given by `axis`. A layer
that is transversely isotropic must then be so about ``\underline n``:
`ti_from_constants` takes the axis as its last argument, as `ti` above does
with ``\underline e_3``. The same fiber, turned to
``\underline n = (1, -2, 2)/3``:

```@example layered
n = (1.0, -2.0, 2.0) ./ 3
ti_n(k, l, m, n₃₃, p) = ti_from_constants(k, l, m, n₃₃, p, n; form = :hill)
fiber_n = LayeredCylinder(
    (0.8, 1.0),
    (ti_n(30.0, 12.0, 9.0, 150.0, 14.0), iso_stiffness(4.0, 1.5)),
    interfaces = (SpringInterface(20.0, 12.5), PerfectInterface()),
    axis = n,
)
N_n = property_contribution(fiber_n, iso_stiffness(3.0, 1.2))
ti_constants(best_fit_ti(N_n, n))
```

Drag to rotate: the turned fiber, its core and its coating cut open, and its
axis ``\underline n``.

```@example layered
include(joinpath(pkgdir(MeanFieldHomogenization), "scripts", "common", "docviz.jl"));
plotly_scene(shape_traces(fiber_n); uid = "layered-fiber-turned", height = 420,
    title = "The fiber turned to n = (1, −2, 2)/3")
```

The constants about ``\underline n`` are those found about ``\underline e_3``:
turning the fiber turns its contribution and changes nothing else. A
transversely isotropic tensor is stored by its coefficients and its axis, so
no rotation is computed in elasticity. The aging case is in
[Coaxial layered cylinders: a transversely isotropic reference](@ref man-alv-cylinders-ti),
and the tutorial
[Coated fibers: the layered cylinder at work](@ref tut-layered-cylinder) follows
one fiber from its fields to the composite and its creep.

### Confocal spheroids

[`LayeredSpheroid`](@ref MeanFieldHomogenization.LayeredSpheroids.LayeredSpheroid)
takes two tuples — the axis radii and the disk radii — and they are **not
free**:

```@example layered
focal² = 0.27
axis = (0.6, 0.9, 1.2)
disk = map(a -> sqrt(a^2 - focal²), axis)
spheroid = LayeredSpheroid(axis, disk, (TensISO{3}(1.0), TensISO{3}(3.0), TensISO{3}(2.0)))
```

Every layer must share the same ``\text{axis}^2 - \text{disk}^2``: the surfaces
are **confocal**, not similar. That is a modeling constraint and not a
convenience — a family of similar spheroids does not admit the harmonic
separation the solution rests on. A consequence worth expecting: the inner
shells are *more* elongated than the outer ones.

[`layered_spheroid_from_fractions`](@ref MeanFieldHomogenization.LayeredSpheroids.layered_spheroid_from_fractions)
builds one from volume fractions instead, which is usually what is known.

Both physics are served, and elasticity is a different solve from
conduction: the confocal surfaces are not homothetic, so the harmonic degrees
couple across a *perfect* interface too, and one global system is assembled
rather than a chain of transfer matrices. `Nseries` sets the truncation.

In elasticity the interfaces are perfect, springs or membranes. An imperfect
one turns the exact matching into a truncated projection, which converges
geometrically with the number `D` of degrees kept per family (16 by default,
6 when every interface is perfect); the asymmetry of the contribution tensor,
zero for the exact solution, tells how far the truncation is:

```@example layered
using LinearAlgebra: norm
soft, stiff = iso_stiffness(10.0, 6.0), iso_stiffness(60.0, 30.0)
filmed = LayeredSpheroid((2.0,), (1.0,), (stiff,); interfaces = (MembraneInterface(5.0, 3.0),))
asymmetry(D) = (N = mandel(property_contribution(filmed, stiff, soft; D), CanonicalBasis{3, Float64}());
    norm(N - N') / norm(N))
[(D, round(asymmetry(D); sigdigits = 2)) for D in (6, 10, 16)]
```

The membrane carries part of the stress of the particle, which
`flux_gradient_concentration` and `property_contribution` count.
[The spring](@ref th-spheroid-imperfect) and
[the membrane](@ref th-spheroid-membrane) are derived on the theory page. A
thin confocal interphase is not a substitute for a uniform interface: such a
shell is exactly ``\omega`` times thicker at the equator than at the pole.

### Confocal ellipsoids

[`LayeredEllipsoid`](@ref MeanFieldHomogenization.LayeredEllipsoids.LayeredEllipsoid)
is the same pattern with three unequal axes, in conduction. Its boundaries are
confocal too: the squares of the semi-axes of two of them differ by one
number. [`layered_ellipsoid_from_fractions`](@ref MeanFieldHomogenization.LayeredEllipsoids.layered_ellipsoid_from_fractions)
finds them from the semi-axes of the core and the volume fractions of the
layers:

```@example layered
k = (TensISO{3}(100.0), TensISO{3}(10.0))
ellipsoid = layered_ellipsoid_from_fractions((1.0, 2.0, 5.0), (0.8, 0.2), k)
layer_semiaxes(ellipsoid, 2)
```

Its tensors are diagonal in the axes of the ellipsoid, given by `basis`, and
come from a linear system on the mean gradients of the layers, with no series
([Layered ellipsoid](@ref th-layered-ellipsoid)):

```@example layered
canonical_components(property_contribution(ellipsoid, TensISO{3}(1.0), TensISO{3}(1.0)))
```

The layers and the surrounding medium are isotropic and the interfaces
perfect; the conductivities may be symbols.

## What is not available, and why

- **Pointwise elastic fields on the spheroid**, and an arbitrary symmetry axis:
  the solver returns harmonic amplitudes and the sums are simply not written
  yet. Conduction already has them.
- **The exact spherical limit of a confocal spheroid**: the coordinates
  degenerate. Use `LayeredSphere`, or a nearly spherical aspect ratio.
- **With layers transversely isotropic about the radius, or graded**, the
  pointwise fields of the sphere and of the cylinder, the response of the
  sphere to a harmonic of any degree (multipole expansion) and aging
  viscoelasticity: the mean tensors and the schemes are available, these are
  not written.
- **A cylinder with incompressible or void layers**, or a reference that is
  not transversely isotropic about its axis: the radial problems divide by the
  plane-strain bulk and the shear moduli, and their decoupling rests on that
  symmetry. The axis itself may point in any direction, in aging
  viscoelasticity as well.

## Where to go next

A morphology outside the shipped families enters the schemes through
[Custom inclusions](@ref man-custom-inclusions), the interface the two layered
families themselves use through level B. The tutorials
[n-layer sphere: volume-averaged concentration tensors](@ref tut-layered-sphere),
[Coated fibers: the layered cylinder at work](@ref tut-layered-cylinder)
and
[The n-layer confocal spheroid: geometry and effective conductivity](@ref tut-layered-spheroid-effective)
work through the first three geometries, and
[The interfacial transition zone in concrete](@ref app-itz-concrete) uses a
coated sphere for an aggregate and its transition zone.
[A graded interphase around a spherical particle](@ref app-graded-interphase)
replaces the uniform shell by a zone whose moduli vary with the radius.

- [The radial problem](@ref th-radial-problems),
  [Layered sphere](@ref th-layered-sphere),
  [Layered cylinder](@ref th-layered-cylinder),
  [Layered spheroids](@ref th-layered-spheroid),
  [The elastic layered spheroid](@ref th-spheroid-elasticity) — the derivations
- [API — LayeredSphere](@ref api-layered-sphere),
  [API — LayeredCylinder](@ref api-layered-cylinder),
  [API — LayeredSpheroid](@ref api-layered-spheroid) — the docstrings

Next in this chapter: [Toroidal inclusions](@ref man-toroidal-inclusions) — the insulating torus.

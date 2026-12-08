# [Excentered sphere](@id th-excentered-sphere)

!!! info "Before this page"
    [Layered sphere](@ref th-layered-sphere), whose layers, interfaces and
    state per harmonic are kept here, and
    [The multipole expansion method](@ref th-mem), sections A.1 and A.3 for the
    solid harmonics and their expansion about another center, and
    [part B](@ref th-mem-elasticity) for the solutions of the Lamé equation.

[`ExcenteredSphere`](@ref) is a layered sphere whose spherical interfaces do
not share a center: a core that sits off the center of its coating, a pore
against the wall of a grain, and more generally ``N`` spheres of radii ``r_k``
and centers ``\underline O_k``, each strictly inside the next,

```math
\|\underline O_{k+1} - \underline O_k\| + r_k < r_{k+1} , \qquad 1 \le k < N .
```

Layer 1 is the ball of the first sphere, layer ``k`` the region between the
spheres ``k-1`` and ``k``, and the matrix lies outside the last one. With equal
centers the particle is the [layered sphere](@ref th-layered-sphere), whose
solution is closed: each harmonic keeps to itself and three transfer matrices
are enough. Off center no coordinate system fits two interfaces at once, and
the solution is a series. This page builds it for isotropic layers and the
interfaces of the layered sphere: in conduction first, where one harmonic
function is at stake, then [in elasticity](@ref th-excentered-elasticity), by
the same steps.

![Two spheres that do not share a center: a point of the outer interface is seen from the two centers, and the decaying harmonics about the inner center expand on those about the outer one outside the dashed sphere.](../assets/geometry/excentered_sphere.svg)

## 1. The fields of a layer

The temperature ``T`` is harmonic in each layer, of conductivity ``k_k``, and
in the matrix, of conductivity ``k_0``; the flux is
``\underline q = -k\,\underline{\operatorname{grad}}\,T``. Far away
``T \to \underline G\cdot\underline x``.

With ``y_n^m`` and ``Y_n^m`` the regular and the decaying solid harmonics of
[the multipole expansion method](@ref th-mem-conduction), a function harmonic
between two spheres is the sum of one that is harmonic inside the outer sphere
and of one that is harmonic outside the inner sphere and vanishes at infinity.
The first expands on the regular harmonics about any point of the outer ball,
the second on the decaying harmonics about any point of the inner one. Each is
taken about the center of the sphere that bounds it:

```math
T_k(\underline x) = \sum_{n,m} b^{(k)}_{nm}\;y_n^m(\underline x - \underline O_k)
   + \sum_{n,m} c^{(k)}_{nm}\;Y_n^m(\underline x - \underline O_{k-1}) ,
\qquad 1 \le k \le N+1 .
```

The core has no decaying part (``c^{(1)} = 0``). The matrix is the layer
``N+1``, written about ``\underline O_N``: its regular part is the remote
field, given, and its decaying part ``c^{(N+1)}`` is the answer of the
particle.

## 2. From one center to the next

The interface ``k`` is a sphere about ``\underline O_k``. On it the surface
harmonics about ``\underline O_k`` are orthogonal, so its two conditions
separate, harmonic by harmonic, as soon as both sides are written about
``\underline O_k``. Of the four families that meet there, two already are:
the regular one of the layer inside and the decaying one of the layer outside.
The other two are carried to ``\underline O_k`` by two addition theorems
[kushch2013](@cite), with ``\underline x - \underline O = \underline r +
\underline R`` and ``\underline R`` the vector from the old center to the new
one.

**Regular to regular.** A regular harmonic of degree ``n'`` is a homogeneous
polynomial of degree ``n'``; about another center it is a polynomial of the
same degree, hence a *finite* sum,

```math
y_{n'}^{m'}(\underline r + \underline R) = \sum_{n=0}^{n'}\,\sum_{|m| \le n}
   y_{n'-n}^{m'-m}(\underline R)\;y_n^m(\underline r) .
```

It follows from the generating function of the ``y_n^m``: with
``g(\underline x, t) = x_3 + \tfrac12\bigl[t\,(x_1 + \mathrm i x_2) - (x_1 - \mathrm i x_2)/t\bigr]``,
which is linear in ``\underline x``, ``g^n/n! = \sum_m y_n^m\,t^m``; the
binomial expansion of ``g(\underline r + \underline R, t)^{n'} = [g(\underline r, t) + g(\underline R, t)]^{n'}``
and the identification of the powers of ``t`` give the sum.

**Decaying to decaying.** A decaying harmonic about ``\underline O_{k-1}`` is,
outside the sphere about ``\underline O_k`` that passes through
``\underline O_{k-1}``, a harmonic function that vanishes at infinity: it
expands there on the decaying harmonics about ``\underline O_k``,

```math
Y_{n'}^{m'}(\underline r + \underline R) = \sum_{n \ge n'}\,\sum_{|m| \le n}
   (-1)^{n'+n+m'+m}\;y_{n-n'}^{m'-m}(\underline R)\;Y_n^m(\underline r) ,
\qquad \|\underline r\| > \|\underline R\| .
```

For ``n' = m' = 0`` it is the expansion of ``1/\|\underline r + \underline R\|``
in powers of ``\|\underline R\|/\|\underline r\|``; the other degrees follow by
differentiating along ``\underline R``, each derivative of a ``Y_n^m`` being
another one. The interface ``k`` lies in the domain of convergence, since
``\|\underline R\| = \|\underline O_k - \underline O_{k-1}\| < r_k``, and on it the
terms decrease like ``(\|\underline R\|/r_k)^n``. This series is the only
approximation of the method.

Both theorems are those of TensND,
[`solid_harmonic_translation`](@extref TensND TensND.solid_harmonic_translation),
where the three expansions of the solid harmonics are
[derived in full](@extref TensND th-solid-harmonics):

```@example excentered
using MeanFieldHomogenization, TensND, LinearAlgebra
R, r = [0.2, -0.1, 0.25], [0.6, 0.9, -0.7]              # ‖r‖ > ‖R‖
yR = regular_solid_harmonics(R, 30)
finite = sum(solid_harmonic_translation(RegularToRegular(), 3, n, 1, m, yR) * regular_solid_harmonics(r, 3)[n, m]
    for n in 0:3 for m in -n:n)
series = sum(solid_harmonic_translation(IrregularToIrregular(), 2, n, 1, m, yR) * irregular_solid_harmonics(r, 30)[n, m]
    for n in 2:30 for m in -n:n)
(finite ≈ regular_solid_harmonics(r + R, 3)[3, 1], series ≈ irregular_solid_harmonics(r + R, 2)[2, 1])
```

## 3. The conditions of an interface

About ``\underline O_k`` the two sides of the interface ``k`` now read
``\sum (\alpha^{\mp}_{nm}\,y_n^m + \beta^{\mp}_{nm}\,Y_n^m)``, with

```math
\alpha^-_{nm} = b^{(k)}_{nm} , \qquad
\beta^-_{nm} = \sum_{n' \le n,\,m'} \mathcal S^{(k)}_{nm,n'm'}\,c^{(k)}_{n'm'} , \qquad
\alpha^+_{nm} = \sum_{n' \ge n,\,m'} \mathcal R^{(k)}_{nm,n'm'}\,b^{(k+1)}_{n'm'} , \qquad
\beta^+_{nm} = c^{(k+1)}_{nm} ,
```

``\mathcal S^{(k)}`` and ``\mathcal R^{(k)}`` being the matrices of the two
theorems for the centers ``k-1 \to k`` and ``k+1 \to k``. On the sphere
``y_n^m`` and ``Y_n^m`` are the same surface harmonic, with the radial factors
``r^n`` and ``r^{-(n+1)}``. Each harmonic therefore carries the state of the
[layered sphere](@ref th-layered-sphere-interfaces), its temperature and its
outward flux,

```math
\hat T = \alpha\,\frac{r_k^n}{(n+m)!} + \beta\,\frac{(n-m)!}{r_k^{n+1}} , \qquad
\hat q = -\frac{k}{r_k}\Bigl[n\,\alpha\,\frac{r_k^n}{(n+m)!} - (n+1)\,\beta\,\frac{(n-m)!}{r_k^{n+1}}\Bigr] ,
```

and the interface relates the two sides by the same matrix as there:
``(\hat T, \hat q)^+ = \boldsymbol J_n\cdot(\hat T, \hat q)^-``, with
``\boldsymbol J_n`` the identity for a perfect interface,
``\hat T^+ = \hat T^- - \rho\,\hat q`` for a Kapitza resistance ``\rho`` and
``\hat q^+ = \hat q^- - n(n+1)\,k^{\mathrm s}\,\hat T/r_k^2`` for a surface
conductance ``k^{\mathrm s}``. An imperfect interface costs nothing more than
a perfect one: it is diagonal in the harmonics about its own center.

Truncated at the degree ``n_{\max}``, the two conditions of the ``N``
interfaces are ``2N(n_{\max}+1)^2`` equations for as many coefficients. The
degree 0 stays in the system: the constants of the layers are fixed by the
continuity of the temperature, and the sources ``c^{(k)}_{00}`` vanish with the
net flux through each sphere.

**Normalization.** The raw coefficients are not fit for a computation: the
radial factors go from ``r^n/(n+m)!`` to ``(n-m)!/r^{n+1}``, and the surface
harmonic ``\chi_n^m`` itself has the mean square ``(n+m)!/[(2n+1)(n-m)!]``. The
unknowns are therefore the coefficients times the size of their harmonic on the
sphere it is centered on, ``r^n/N_{nm}`` and ``N_{nm}/r^{n+1}`` with
``N_{nm} = \sqrt{(n-m)!\,(n+m)!}``. Every entry of the system is then of order
one. Without it the solution loses every digit beyond a dozen degrees.

## 4. What a scheme reads

A scheme needs the average gradient and the average flux of the whole
particle. Both are read on the matrix side of the outer sphere, where the
temperature is the remote field plus the decaying series ``c^{(N+1)}``; of the
latter only the degree 1 has a moment, the field of a dipole
``\underline D\cdot\underline x/\|\underline x\|^3`` about ``\underline O_N``.
By the divergence theorem, ``V`` being the volume of the outer ball and
``\underline n`` its normal,

```math
\langle\underline{\operatorname{grad}}\,T\rangle = \frac1V\oint T\,\underline n\,\mathrm dS
   = \underline G + \frac{\underline D}{r_N^3} ,
\qquad
\langle -\underline q\rangle = -\frac1V\oint (\underline q\cdot\underline n)\,\underline x\,\mathrm dS
   = k_0\Bigl(\underline G - \frac{2\,\underline D}{r_N^3}\Bigr) ,
```

the uniform gradient and the dipole being the only harmonics with a first
moment on the sphere. Taken on the matrix side, the two averages count what the
interfaces add: the temperature jumps of the Kapitza resistances in the first,
the flux carried along the conducting interfaces in the second, as for the
[layered sphere](@ref th-layered-sphere-jumps). With
``\underline D = r_N^3\,\boldsymbol D\cdot\underline G``, the tensors of the
particle are

```math
\boldsymbol A = \boldsymbol 1 + \boldsymbol D , \qquad
\boldsymbol B = k_0\,(\boldsymbol 1 - 2\,\boldsymbol D) , \qquad
\boldsymbol N = \boldsymbol B - k_0\,\boldsymbol A = -3\,k_0\,\boldsymbol D .
```

``\boldsymbol D`` is symmetric, by reciprocity, but no longer isotropic: the
line of the centers is a direction of the particle. For a homogeneous sphere
``\boldsymbol D = -(k_1 - k_0)/(k_1 + 2k_0)\,\boldsymbol 1`` and the three
tensors are those of the sphere.

[`excentered_dipole`](@ref) returns ``\boldsymbol D``, and
`gradient_gradient_concentration`, `flux_gradient_concentration` and
`property_contribution` the three tensors. A core of conductivity 10 in a
coating of conductivity 2, behind a Kapitza resistance, moved off the center
along ``\underline e_3``:

```@example excentered
K(k) = TensISO{3}(k)
particle(d) = ExcenteredSphere((0.5, 1.0), ((0.0, 0.0, d), (0.0, 0.0, 0.0)), (K(10.0), K(2.0));
    interfaces = (KapitzaInterface(0.1), PerfectInterface{Float64}()))
[(d, Tuple(round.(diag(excentered_dipole(particle(d), 1.0; nmax = 16)); digits = 6))) for d in (0.0, 0.2, 0.4)]
```

The dipole is even in the offset, so the first effect of the eccentricity is of
the second order; here it is small, and larger along the line of the centers
than across it.

## 5. Convergence and checks

The error decreases geometrically with ``n_{\max}``. With the particle above at
``d = 0.4`` and the solution at 30 degrees as the reference:

```@example excentered
reference = excentered_dipole(particle(0.4), 1.0; nmax = 30)
[(n, round(norm(excentered_dipole(particle(0.4), 1.0; nmax = n) - reference) / norm(reference); sigdigits = 2))
    for n in (2, 4, 8, 12, 16)]
```

The default is ``n_{\max} = 12``. Three references hold whatever the offsets:

- with equal centers the solution is that of the [layered sphere](@ref th-layered-sphere),
  interfaces included;
- with one conductivity in every layer and perfect interfaces the inner spheres
  are immaterial, and the particle is the homogeneous sphere, in closed form;
- the fields rebuilt from their series satisfy the conditions of each interface
  at any of its points. This check uses no addition theorem: each family is
  evaluated about its own center.

```@example excentered
ball = LayeredSphere((0.5, 1.0), (K(10.0), K(2.0)); interfaces = (KapitzaInterface(0.1), PerfectInterface{Float64}()))
plain = ExcenteredSphere((0.5, 1.0), ((0.1, 0.2, 0.3), (0.0, 0.0, 0.0)), (K(7.0), K(7.0)))
(canonical_components(flux_gradient_concentration(particle(0.0), K(1.0), K(1.0))) ≈
    canonical_components(flux_gradient_concentration(ball, K(1.0), K(1.0))),
 canonical_components(flux_gradient_concentration(plain, K(7.0), K(1.0))) ≈ 3 * 7 / (7 + 2) * I)
```

The number type is that of the data: dual numbers in the radii, the centers,
the conductivities and the interface parameters, nested or not, and extended
precision, to which the series converges if ``n_{\max}`` is raised with it.

## [6. Elasticity](@id th-excentered-elasticity)

Nothing changes in the construction; the harmonic function gives way to the
displacement, and each harmonic to the three solutions of the Lamé equation
that [the multipole expansion method](@ref th-mem-elasticity) builds on it,
regular ``\underline u^{(j)}_{nm}`` and decaying ``\underline U^{(i)}_{nm}``.

**The fields.** In layer ``k``, of shear modulus ``\mu_k`` and Poisson ratio
``\nu_k``,

```math
\underline u_k(\underline x) = \sum_{j,n,m} b^{(k)j}_{nm}\;\underline u^{(j)}_{nm}(\underline x - \underline O_k)
   + \sum_{i,n,m} c^{(k)i}_{nm}\;\underline U^{(i)}_{nm}(\underline x - \underline O_{k-1}) ,
```

the regular part of the matrix being the remote strain
``\boldsymbol E\cdot\underline x``. The degree 0 holds one regular solution, the
dilatation, and one decaying one, the center of dilatation. At the degree 1 the
regular solutions are the rigid motions of a layer, which the continuity of the
displacement fixes, and the decaying ones a force and a torque, which
equilibrium sets to zero without their being removed.

**From one center to the next.** The two expansions of section 2 hold for the
solutions of the Lamé equation, a solution of the family ``i`` bringing in those
of the families ``j \le i``
([`lame_solution_translation`](@extref TensND TensND.lame_solution_translation)).
The third family depends on the Poisson ratio: the coefficient is
``a + 4(1-\nu)\,b``, with ``\nu`` that of the layer the solutions live in. It also
reaches two degrees above its own, so that the regular-to-regular expansion,
still a finite sum, is cut at ``n_{\max}`` like the other one.

**The conditions of an interface.** On the sphere ``k`` the displacement and
the traction of a solution about ``\underline O_k`` are combinations of the three
vector surface harmonics of its degree and order, the tangential gradient, the
tangential rotation and the normal: a state of six components, three of
displacement and three of traction, which the
[layered sphere](@ref th-layered-sphere-interfaces) already carries from one
side of an interface to the other. A spring adds its compliances times the
traction to the displacement; a membrane adds the surface divergence of its
stress to the traction, which on the harmonic of degree ``n`` is algebraic.
Both are again diagonal about the center of their own sphere. The unknowns are
scaled as in conduction, each solution by its size on the sphere it is centered
on.

**What a scheme reads.** The stress polarization of the particle,
``\boldsymbol\sigma - \mathbb C_0:\boldsymbol\varepsilon`` averaged over its
volume, is carried by the dipoles of the decaying series of the matrix: the
center of dilatation and the five solutions of the third family at the degree
2, by the formulas of [the multipole expansion method](@ref th-mem-elasticity).
It is the stiffness contribution tensor ``\mathbb N``, the stress of the
membranes included. The average strain is the moment
``\tfrac1V\oint \underline u\stackrel{s}{\otimes}\underline n\,\mathrm dS`` of the
displacement on the matrix side of the outer sphere, which counts the openings
of the springs; of the decaying series only the degrees 0 and 2 have one. Hence
``\mathbb A`` and ``\mathbb B = \mathbb N + \mathbb C_0:\mathbb A``.
[`excentered_strain_and_polarization`](@ref) returns ``\mathbb A`` and
``\mathbb N`` as Kelvin–Mandel matrices.

A stiff core behind a spring, in a coating bounded by a membrane, moved off the
center in a direction of no symmetry; the contribution tensor is major-symmetric
by reciprocity, which the solve does not impose, and it converges geometrically:

```@example excentered
iso(k, μ) = TensISO{3}(3k, 2μ)
C₀ = iso(1.0, 0.6)
grain = ExcenteredSphere((0.5, 1.0), ((0.12, -0.2, 0.3), (0.0, 0.0, 0.0)), (iso(5.0, 2.0), iso(2.0, 1.5));
    interfaces = (SpringInterface(3.0, 2.0), MembraneInterface(0.2, 0.5)))
reference = last(excentered_strain_and_polarization(grain, C₀; nmax = 12))
[(n, (N = last(excentered_strain_and_polarization(grain, C₀; nmax = n));
        (error = round(norm(N - reference) / norm(reference); sigdigits = 2),
         asymmetry = round(norm(N - N') / norm(N); sigdigits = 2)))) for n in (3, 5, 8)]
```

The default is ``n_{\max} = 8`` in elasticity, the system being nine times as
costly to factor as in conduction. The references of section 5 hold here too:
the [layered sphere](@ref th-layered-sphere) with its springs and membranes
when the centers coincide, Eshelby's sphere when the layers have one stiffness,
and the conditions of the interfaces checked point by point on the fields
rebuilt from their series. A fourth one is independent of any series: the
finite-element inclusion [`FEExcenteredSphere`](@ref) agrees with the tensors
above to its own accuracy.

```@example excentered
C₁, C₂ = iso(5.0, 2.0), iso(2.0, 1.5)
springs = (SpringInterface(3.0, 2.0), PerfectInterface{Float64}())
centered = ExcenteredSphere((0.5, 1.0), ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0)), (C₁, C₂); interfaces = springs)
plain = ExcenteredSphere((0.5, 1.0), ((0.1, 0.2, 0.3), (0.0, 0.0, 0.0)), (C₁, C₁))
canon(t) = mandel(t, CanonicalBasis{3, Float64}())
(canon(property_contribution(centered, C₁, C₀)) ≈ canon(property_contribution(LayeredSphere((0.5, 1.0), (C₁, C₂); interfaces = springs), C₁, C₀)),
 canon(property_contribution(plain, C₁, C₀)) ≈ canon(property_contribution(Sphere(), C₁, C₀)))
```

## 7. Scope

The layers and the matrix are isotropic. Each
sphere is strictly inside the next; as two of them come close, the harmonics of
high degree are needed in the thin gap and ``n_{\max}`` has to grow: with the
particle of section 4, 16 degrees give ``2\times10^{-16}`` for a gap of 0.2,
``2\times10^{-11}`` for 0.05 and ``8\times10^{-10}`` for 0.01. The
finite-element inclusion
[`FEExcenteredSphere`](@ref) covers a core in a shell whose constituents are
transversely isotropic about the line of the centers.

## Where to go next

The next page, [Layered cylinder](@ref th-layered-cylinder), returns to
concentric layers, for a coated fiber.
[The multipole expansion method](@ref th-mem) uses the third addition theorem,
from decaying to regular harmonics, between particles that lie outside one
another.

- [Layered inclusions](@ref man-layered), the syntax.

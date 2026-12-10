# [Layered spheroid — confocal harmonic series](@id th-layered-spheroid)

!!! info "Before this page"
    [Layered sphere](@ref th-layered-sphere), whose transfer-matrix recurrence
    and interface models are extended here to confocal spheroids, and
    [The Eshelby inclusion problem](@ref th-eshelby-problem) §3 for the
    conduction form of the inclusion problem.

[`LayeredSpheroid`](@ref) is an ``N``-layer confocal spheroidal composite
inclusion — a core plus concentric confocal shells — embedded in an infinite
isotropic matrix, in **conduction** (thermal, electric, Darcy). It follows
[barthelemyBignonnetIJES2020](@cite), which extends the layered-sphere
recurrence of [herve1993](@citet) to spheroids.

**On a sphere an imperfect interface acts on each harmonic degree
independently; on a spheroid it couples them.** The sphere's ``2\times 2``
transfer per mode therefore becomes a truncated series with a
``2\mathcal{N}\times 2\mathcal{N}`` transfer matrix per interface.

!!! note "The elastic problem is on its own page"
    The axisymmetric elastic case is solved in
    [The elastic confocal spheroid](@ref th-spheroid-elasticity), on the same
    chart and reusing the same Legendre machinery. It was never barred by the
    method being tied to the scalar Laplace equation — [barthelemyBignonnetIJES2020](@citet)
    say the opposite, that they imported the transfer-matrix formalism *from*
    elasticity, following [herve1993](@citet) and [herveLuanco2014](@citet).

    What does not carry over is geometric, and it changes the shape
    of the answer. Concentric spheres are homothetic, so one harmonic degree
    never talks to another; confocal spheroids are not, and the metric
    ``h^2 = 1/(c^2(q^2-p^2))`` leaves factors ``p, p^2`` behind once the
    denominators are cleared, shifting ``n \to n\pm1, n\pm2``. In conduction
    that coupling appears only at an imperfect interface — which is why the
    blocks below are diagonal in the perfect case. In elasticity it appears at
    every interface, perfect ones included, so there is no per-interface
    transfer matrix to chain at all: the elastic solver assembles one global
    system instead.

## 1. Confocal spheroidal coordinates

Prolate spheroidal coordinates ``(\varphi, p, q)`` about the revolution axis
``\underline{n}``, with half focal distance ``c > 0``:

```math
x_1 = c\sqrt{1-p^{2}}\sqrt{q^{2}-1}\,\cos\varphi,
\qquad
x_2 = c\sqrt{1-p^{2}}\sqrt{q^{2}-1}\,\sin\varphi,
\qquad
x_3 = c\,p\,q,
```

with ``-1\le p\le 1`` and ``q\ge 1``. Surfaces of constant ``q`` are **confocal**
spheroids — they share the same focal ring, which is what makes the layer
geometry consistent — with axial and transverse semi-axes

![The N-layer confocal geometry: domains Ω₁ … Ω_{N+1} separated by interfaces 𝓘₁ … 𝓘_N](../assets/geometry/layered_ellipsoid.svg)

Confocality is a real constraint, and it has a visible consequence: since
``\rho_a^2 - \rho_t^2 = c^2`` is the same for every layer, the **inner shells are
more elongated than the outer ones**. A confocal stack cannot be a set of
homothetic shells, and asking for one raises an error at construction. The
interactive view in [The inclusion zoo](@ref man-inclusion-gallery) shows the
effect on a three-layer prolate stack.

```math
\rho_a = c\,q,
\qquad
\rho_t = c\sqrt{q^{2}-1},
\qquad
\text{aspect ratio}\quad
\omega = \frac{\rho_a}{\rho_t} = \frac{q}{\sqrt{q^{2}-1}} > 1 .
```

**Oblate spheroids** (``\omega < 1``) follow by the formal substitution
``c \to -\mathrm{i}\,\bar{c}``, ``q \to \mathrm{i}\,\tau`` with
``\bar{c}, \tau`` real, giving
``\rho_a = \bar{c}\,\tau`` and ``\rho_t = \bar{c}\sqrt{\tau^{2}+1}``. Every
prolate formula then carries over unchanged, evaluated in complex arithmetic.

`LayeredSpheroid` exploits this directly: the confocal parameter ``q`` is stored
as `T` for a prolate spheroid and `Complex{T}` for an oblate one, and every
downstream routine — Legendre recurrences, coupling integrals, transfer
matrices — is written generically over `Q <: Number`. **No branch is ever taken
on prolate versus oblate.**

## [2. The chart, checked rather than quoted](@id th-spheroid-chart)

Everything above is Appendix A of [barthelemyBignonnetIJES2020](@citet). Rather
than transcribe it, the block below rebuilds it: `TensND` ships the prolate
spheroidal chart as a symbolic coordinate system, so the metric, the frame and
the harmonicity of the series are **derived at documentation-build time** from
the position map alone.

```@example spheroidal
using TensND, SymPyPythonCall
Spheroidal = coorsys_spheroidal()
ϕ, p, q = coordinates(Spheroidal)
c = symbols("c", positive = true)
position_vector(Spheroidal)            # the position map (A.1)
```

The Lamé coefficients `(χ_ϕ, χ_p, χ_q)` come out of the chart, not out of the
paper:

```@example spheroidal
lame_coefficients(Spheroidal)
```

and they are (A.6). The check compares the **squares** — `SymPy` will not
recombine ``\sqrt{A/B}`` with ``\sqrt A/\sqrt B`` unless it is told the signs,
so the difference of the radicals themselves does not reduce to zero even
though they are equal on the domain:

```@example spheroidal
χ = lame_coefficients(Spheroidal)
χ_ref = (
    c * sqrt(1 - p^2) * sqrt(q^2 - 1),
    c * sqrt((q^2 - p^2) / (1 - p^2)),
    c * sqrt((q^2 - p^2) / (q^2 - 1)),
)
simplify.(χ .^ 2 .- χ_ref .^ 2)
```

The volume element (A.7), `dΩ = χ_ϕ χ_p χ_q dϕ dp dq = c³ (q² − p²) dϕ dp dq`,
follows immediately and *does* reduce:

```@example spheroidal
simplify(prod(χ) - c^3 * (q^2 - p^2))
```

and the orthonormal frame `(e_ϕ, e_p, e_q)` of (A.6) is the chart's own:

```@example spheroidal
normalized_basis(Spheroidal)
```

### Why the series is a series of harmonics

The whole construction rests on one fact: the products
``P_n^m(p)\,P_n^m(q)\,\cos m\varphi`` are harmonic. That is what makes a
truncated sum of them an admissible temperature field, and it is checked here
directly, by applying the chart's Laplacian:

```@example spheroidal
Δ = [
    (n, m, simplify(laplacian(
        sympy.assoc_legendre(n, m, p) * sympy.assoc_legendre(n, m, q) * cos(m * ϕ),
        Spheroidal,
    )))
    for (n, m) in ((1, 0), (2, 0), (3, 0), (1, 1), (2, 1), (3, 1), (2, 2), (3, 2))
]
```

!!! tip "Orders 0 and 1 are what conduction uses — order 2 is for later"
    A remote gradient excites only ``m = 0`` (axial) and ``m = 1``
    (transverse), which is why `legendre.jl` implements exactly those two.
    ``m = 2`` is verified above because the **elastic** counterpart will need
    it: a remote transverse shear carries a ``\cos 2\varphi`` dependence, and
    Papkovich–Neuber expands each of its potentials in the very same spheroidal
    harmonics [duanRSPA2005](@cite). Adding order 2 to `legendre.jl` is then
    three seed tables — the stability machinery below is order-generic and
    comes at no extra cost. See [the roadmap's checklist](@ref dev-elastic-spheroid).

## 3. Boundary value problem

``N`` confocal layers of isotropic conductivity ``k_\ell``, separated by
interfaces ``\mathcal{I}_\ell`` at ``q = q_\ell`` for ``\ell = 1,\dots,N``, are
embedded in a matrix of conductivity ``k_{N+1}`` occupying ``q > q_N``, under a
remote uniform gradient ``\underline{H}``. The temperature in layer ``\ell``
expands on spheroidal harmonics,

```math
T_\ell = c \sum_{m=0}^{\infty}\sum_{n=m}^{\infty}
P_n^m(p)\Bigl[a_{\ell,n}^m\,P_n^m(q) + b_{\ell,n}^m\,Q_n^m(q)\Bigr]\cos(m\varphi)
\;+\;(\sin\text{-terms}),
```

where ``P_n^m`` and ``Q_n^m`` are the associated Legendre functions of the first
and second kind. By symmetry the problem splits into two independent ones,
solved by identical machinery:

| problem | remote gradient | order | degrees |
| :------ | :-------------- | :---- | :------ |
| **axial** | ``\underline{H} = H_3\,\underline{e}_3`` | ``m = 0`` | odd only |
| **transverse** | ``\underline{H} = H_1\,\underline{e}_1`` | ``m = 1`` | odd only |

An arbitrary remote gradient follows by rotation, the geometry being
axisymmetric.

## 4. Interface conditions and the coupling matrices

Three interface types are available. Writing ``[\![\cdot]\!]`` for the jump
across the interface, outer side minus inner side, and
``q_n = \underline q\cdot\underline n`` for the normal flux, ``\underline q = -k\,\underline{\operatorname{grad}}\,T`` and
``\underline n`` pointing outward:

| type | condition | `MeanFieldHomogenization` | effect on degrees |
| :--- | :-------- | :------------- | :---------------- |
| **perfect** | ``[\![T]\!]=0``, ``[\![q_n]\!]=0`` | [`PerfectInterface`](@ref) | diagonal |
| **LC** (low-conducting) | ``[\![T]\!] = -\rho\,q_n``, flux continuous | [`KapitzaInterface`](@ref)`(ρ)` | couples all degrees |
| **HC** (highly-conducting) | ``[\![q_n]\!] = k^{\mathrm s}\,\operatorname{div}_S(\underline{\operatorname{grad}}_S\,T)``, temperature continuous | [`SurfaceConductiveInterface`](@ref)`(kₛ)` | couples all degrees |

The LC model is the Kapitza thermal contact resistance [kapitza1941, benveniste1986](@cite); the HC model is a highly conducting surface layer
[miloh1999](@cite). Both are the imperfect-interface models used by
[kushch2015](@citet) and [barthelemyBignonnetIJES2020](@citet).

!!! warning "Sign convention"
    ``\rho`` is a genuine thermal **resistance** and ``k^{\mathrm s}`` a genuine surface
    **conductance**. This is *not* the inverse convention carried by some raw
    `echoes` `interf_prop` values for the low-conducting case.

The coupling arises because a non-spherical interface mixes harmonic degrees.
Four matrices carry it, defined as integrals over the interface
[barthelemyBignonnetIJES2020](@cite):

```math
I_{ij}(q) = \int_{-1}^{1}\frac{P_i(x)\,P_j(x)}{\sqrt{q^{2}-x^{2}}}\,\mathrm{d}x,
\qquad
J_{ij}(q) = \int_{-1}^{1}\frac{P_i^{1}(x)\,P_j^{1}(x)}{\sqrt{q^{2}-x^{2}}}\,\mathrm{d}x,
```

and similarly ``K_{ij}``, ``L_{ij}`` for the transverse HC case. The LC
interface couples through ``I_{ij}`` (axial) or ``J_{ij}`` (transverse); the HC
interface through ``J_{ij}`` (axial) or
``K_{ij} + L_{ij}/(q^{2}-1)`` (transverse). They are assembled by
[`coupling_matrices`](@ref MeanFieldHomogenization.LayeredSpheroids.coupling_matrices).

## 5. Transfer matrices

Truncating at ``\mathcal{N}`` terms — odd degrees ``1, 3, \dots, 2\mathcal{N}-1``
— the interface condition becomes a linear map between the coefficient vectors
``X_\ell = [A_\ell; B_\ell]`` of consecutive layers,
``X_{\ell+1} = R_\ell X_\ell``, with

```math
R_\ell = \mathcal{J}(k_{\ell+1}, q_\ell)^{-1}
         \Bigl(\mathcal{J}(k_\ell, q_\ell) + \delta\mathcal{J}\Bigr),
\qquad
\mathcal{J}(k,q) =
\begin{pmatrix}
\mathcal{J}_P(q) & \mathcal{J}_Q(q)\\
k\,\mathcal{J}_{P'}(q) & k\,\mathcal{J}_{Q'}(q)
\end{pmatrix},
```

where ``\mathcal{J}_R(q) = \mathrm{diag}\bigl(R_1(q), R_3(q), \dots,
R_{2\mathcal{N}-1}(q)\bigr)`` is diagonal for each of
``R \in \{P, Q, P', Q'\}``, and ``\delta\mathcal{J}`` is the interface
perturbation: **full** ``\mathcal{N}\times\mathcal{N}`` blocks built from the
coupling matrices above, perturbing the temperature half of ``\mathcal{J}`` for
an LC interface and the flux half for an HC one. A perfect interface has
``\delta\mathcal{J} = 0``, and only then is ``R_\ell`` diagonal.

Accumulating ``S_\ell = R_\ell\cdots R_1``, imposing regularity at the core
(``B_1 = 0``) and the unit remote field
(``A_{N+1} = (\pm 1, 0, \dots, 0)``, ``+`` axial, ``-`` transverse) determines
every layer's coefficients. This is what
[`spheroid_state_sequence`](@ref MeanFieldHomogenization.LayeredSpheroids.spheroid_state_sequence)
computes, and what
[`local_temperature`](@ref MeanFieldHomogenization.LayeredSpheres.local_temperature),
[`local_gradient`](@ref MeanFieldHomogenization.LayeredSpheres.local_gradient) and
[`local_flux`](@ref MeanFieldHomogenization.LayeredSpheres.local_flux) reconstruct
pointwise from.

## 6. Volume-averaged concentration tensors

For homogenization only two order-2 tensors are needed. They are defined by the
volume averages over the whole particle ``\Omega`` of the gradient and of the
flux, under a remote gradient ``\underline{H}``:

```math
\boxed{\;
\bigl\langle \underline{\operatorname{grad}}\,T \bigr\rangle_\Omega
= \boldsymbol{A}_\Omega\cdot\underline{H},
\qquad
\bigl\langle \boldsymbol{K}\cdot\underline{\operatorname{grad}}\,T \bigr\rangle_\Omega
= \boldsymbol{B}_\Omega\cdot\underline{H}.
\;}
```

``\boldsymbol{A}_\Omega`` is the **concentration tensor** — how much of the
remote gradient the particle actually sees — and ``\boldsymbol{B}_\Omega`` the
corresponding **flux** average. Note which flux: the averaged quantity is
``\boldsymbol{K}\cdot\underline{\operatorname{grad}}\,T = \boldsymbol{\sigma} \equiv -\underline{q}``, the
stress analog of the package (see
[Elasticity and transport: one set of formulas](@ref th-notation-sigma-q)), so
``\boldsymbol{B}_\Omega`` is the exact twin of the elastic
``\mathbb{B}_\Omega`` with no sign to remember. Both are transversely
isotropic, diagonal in the spheroid's own frame, and returned as
`TensND.TensTI{2,3}`.

Remarkably, they depend on the whole layered structure only through the single
ratio ``(b/a) = b^{0/1}_{N+1,1}/a^{0/1}_{N+1,1}`` of the leading coefficients at
the **outer** boundary ``q_N``, together with four shape functions
[barthelemyBignonnetIJES2020](@cite):

```math
\mathcal{T}_a(q) = \frac{Q_1(q)}{q} = \operatorname{arccoth}q - \frac{1}{q},
\qquad
\mathcal{T}_t(q) = \frac{Q_1^{1}(q)}{\sqrt{q^{2}-1}} = \operatorname{arccoth}q - \frac{q}{q^{2}-1},
```

```math
\mathcal{U}_a(q) = Q_1'(q) = \operatorname{arccoth}q - \frac{q}{q^{2}-1} = \mathcal{T}_t(q),
\qquad
\mathcal{U}_t(q) = \operatorname{arccoth}q + \frac{2-q^{2}}{q\,(q^{2}-1)} .
```

The coincidence ``\mathcal{U}_a = \mathcal{T}_t`` is genuine, not a typo: both
equal ``Q_1'(q)``. Writing ``\alpha`` for the axial and ``t`` for the transverse
component, and ``(b/a)|_a``, ``(b/a)|_t`` for the corresponding coefficient
ratios,

```math
\boldsymbol{A}_\Omega = \mathrm{diag}\Bigl(
  1 + \tfrac{b}{a}\big|_t\,\mathcal{T}_t(q_N),\;
  1 + \tfrac{b}{a}\big|_t\,\mathcal{T}_t(q_N),\;
  1 + \tfrac{b}{a}\big|_a\,\mathcal{T}_a(q_N)\Bigr),
```

```math
\boldsymbol{B}_\Omega = k_{N+1}\,\mathrm{diag}\Bigl(
  1 + \tfrac{b}{a}\big|_t\,\mathcal{U}_t(q_N),\;
  1 + \tfrac{b}{a}\big|_t\,\mathcal{U}_t(q_N),\;
  1 + \tfrac{b}{a}\big|_a\,\mathcal{U}_a(q_N)\Bigr).
```

These are [`gradient_gradient_concentration`](@ref) and [`flux_gradient_concentration`](@ref).

Like [`LayeredSphere`](@ref), a layered spheroid has **no Hill tensor** — it is
not a homogeneous ellipsoid, so ``\mathbb{P}`` does not exist for it. It plugs
into the mean-field schemes through ``\boldsymbol{A}_\Omega`` and
``\boldsymbol{B}_\Omega`` directly, and satisfies the same invariant as the
sphere for the size-independent contribution,
``\boldsymbol{N}_K = \boldsymbol{B}_\Omega - \boldsymbol{K}_0\cdot\boldsymbol{A}_\Omega``.

### Equivalent particle

[barthelemyBignonnetIJES2020](@citet) (§4) define the **equivalent particle**: the
homogeneous, perfectly bonded spheroid of the same shape that homogenizes
identically. Its conductivity is

```math
\boxed{\;
\boldsymbol{k}^{\mathrm{eq}} = \boldsymbol{B}_\Omega\cdot\boldsymbol{A}_\Omega^{-1}
\;}
```

with ``\boldsymbol{A}_\Omega`` and ``\boldsymbol{B}_\Omega`` as defined just
above. Unlike a homogeneous perfect-interface spheroid — whose response depends
on shape only — ``\boldsymbol{k}^{\mathrm{eq}}`` is **size-dependent**, because an
imperfect interface introduces a length scale (``\rho`` and ``k^{\mathrm s}`` are not
dimensionless). Demonstrated in
`scripts/32_spheroid_effective_conductivity.jl`.

When every interface is perfect, only degree 1 survives, the coupling matrices
drop out, and ``\boldsymbol{k}^{\mathrm{eq}}`` reduces to the closed-form nested
recursion of the paper's §3 — built from the classical conduction
depolarization factors already available through [`tens_IA`](@ref) and
[`hill_tensor`](@ref) for a single spheroid. That closed form is used as an
exact reference in `test/LayeredSpheroids/test_conductivity.jl`.

## [7. Numerical precision: quadrature, not the monomial series](@id th-spheroid-precision)

The reference implementation of [barthelemyBignonnetIJES2020](@citet) computes
``I``, ``J``, ``K``, ``L`` by expanding the products ``P_i(x)P_j(x)`` into
monomials, with coefficients ``\gamma, \eta, \delta`` built by the recursions of
the paper's appendix, and summing against

```math
W_k(q) = \int_{-1}^{1}\frac{x^{2k}}{\sqrt{q^{2}-x^{2}}}\,\mathrm{d}x
```

(closed form via ``{}_2F_1``). This is **numerically ill-conditioned**: the
monomial coefficients of a degree-``n`` Legendre polynomial grow like
``10^{0.8n}``, while ``I_{ii}(q) = O(1/n)``. The summation
``I_{ij} = \sum_k \gamma_{2k}\,W_k(q)`` must therefore cancel terms of size
``10^{0.8n}`` down to a result of size ``O(1/n)``. The paper's own rule of
thumb — a working precision of about ``0.8\,(2\mathcal{N}-1)`` decimal digits —
is exactly this cancellation bound, and is why the reference implementation
needs `mpmath` arbitrary precision once ``\mathcal{N}\gtrsim 10``.

`MeanFieldHomogenization` integrates the definitions above directly by an
adaptive Gauss–Kronrod quadrature (`QuadGK`), evaluating ``P_i(x)``,
``P_i^{1}(x)`` and their derivatives through the **stable three-term
recurrence**, never through the monomial expansion. The integrand is smooth and
bounded on ``[-1,1]`` for a prolate ``q``, and complex-analytic with no real
singularity for an oblate ``q = \mathrm{i}\tau``: no sum alternates, so the
result keeps the precision of the data, whatever ``\mathcal{N}``.

The monomial series is kept as an independent reference,
`method = :series`. It is carried at the precision of ``q`` plus the
``0.8\,(2\mathcal{N}-1)`` digits the cancellation costs. The two routes are
compared here for ``\mathcal{N} = 6`` on the matrix ``I``, the reference being
the series at 512 bits:

```@example precision
using MeanFieldHomogenization, LinearAlgebra
using MeanFieldHomogenization.LayeredSpheroids: coupling_matrices

relerr(A, B) = Float64(norm(A - B) / norm(B))
𝒩, q = 6, big"1.3"
Iref = setprecision(() -> coupling_matrices(q, 𝒩; method = :series)[1], BigFloat, 512)
I64 = coupling_matrices(1.3, 𝒩)[1]                                    # Float64
I256 = setprecision(() -> coupling_matrices(q, 𝒩)[1], BigFloat, 256)  # 77 digits
(Float64 = relerr(I64, Iref), BigFloat256 = relerr(I256, Iref))
```

In `Float64` the quadrature is at machine precision without any extended
arithmetic. With `BigFloat` data the nodes of the rule are computed in
`BigFloat` too, and its order grows with the precision, so the extra digits are
obtained. Under dual numbers the nodes stay plain floats, since they are
constants of the rule, and the derivative goes through the integrand:

```@example precision
import ForwardDiff
I₁₁(q) = coupling_matrices(q, 𝒩)[1][1, 1]           # ∫ x² / √(q² − x²) dx
dI₁₁(q) = 2q * asin(1 / q) - 2q / sqrt(q^2 - 1)     # its derivative, closed form
ForwardDiff.derivative(I₁₁, 1.3) / dI₁₁(1.3) - 1
```

Since the coupling matrices keep the precision of the data, the truncation
``\mathcal{N}`` (`Nseries`) is limited only by the convergence of the series.
On a prolate core of aspect ratio 3 with a Kapitza resistance ``0.2``, in a
confocal coating, the concentration tensor converges geometrically, by a factor
of 30 to 40 per unit of ``\mathcal{N}``, against a reference computed at
``\mathcal{N} = 40`` with 256 bits:

| ``\mathcal{N}`` | 2 | 6 | 10 | 14 | 16 | 30 |
|:--|:--|:--|:--|:--|:--|:--|
| `Float64` | ``2.4\times10^{-5}`` | ``2.5\times10^{-9}`` | ``1.9\times10^{-12}`` | ``2.7\times10^{-15}`` | ``1.4\times10^{-16}`` | ``4.4\times10^{-16}`` |
| `BigFloat`, 256 bits | ``2.4\times10^{-5}`` | ``2.5\times10^{-9}`` | ``1.9\times10^{-12}`` | ``2.5\times10^{-15}`` | ``1.0\times10^{-16}`` | ``5.6\times10^{-26}`` |

`Float64` reaches rounding at ``\mathcal{N} \approx 16`` and stays there beyond:
a larger truncation costs time but no accuracy. Below rounding, the extended
precision follows the same geometric decrease. The elastic solver stops
earlier, at about ``\mathcal{N} = 12`` in `Float64`, because its least-squares
system is wider (see [`spheroid_elastic_coefficients`](@ref)).

## 8. Integration with the schemes

`LayeredSpheroid` enters the schemes exactly like `LayeredSphere` (see
[Layered sphere](@ref th-layered-sphere) and
`src/LayeredSpheres/scheme_integration.jl` for the elastic and conduction
analogues): it declares `is_homogeneous_inclusion = false` and overrides
[`gradient_gradient_concentration`](@ref), [`flux_gradient_concentration`](@ref) and
`property_contribution`. Every dilute, Mori–Tanaka, self-consistent, Maxwell
and differential kernel then approaches through the confocal transfer-matrix
solution with no change to `src/Schemes/`.

## Where to go next

The elastic problem on the same chart is solved on the next page,
[The elastic confocal spheroid](@ref th-spheroid-elasticity), where the coupling
between degrees appears at every interface and the transfer matrices of §5 give
way to one global system. The conduction solution of this page is put to work
in three tutorials.

- [The n-layer confocal spheroid: geometry and effective conductivity](@ref tut-layered-spheroid-effective)
  — building a spheroid and the effective conductivity of a composite.
- [Imperfect interfaces: what they do to the local fields](@ref tut-layered-spheroid-interfaces)
  — the temperature and the flux reconstructed pointwise across a Kapitza and a
  highly conducting interface.
- [Highly conducting interfaces: equivalent conductivity vs. aspect ratio](@ref tut-layered-spheroid-hc)
  — the equivalent conductivity swept over the aspect ratio.

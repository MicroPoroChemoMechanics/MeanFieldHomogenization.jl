# [The cluster model](@id th-cluster)

!!! info "Before this page"
    [Two-inclusion interaction tensors](@ref th-interaction), where the
    interaction tensor ``\mathbb{T}^{IJ}``, its sign convention and the cluster
    truncation used below are set out, and
    [Mori–Tanaka](@ref th-scheme-mori-tanaka), onto which the model falls back
    when the interaction is switched off.

Every scheme of the previous pages sees one inclusion in a reference medium. The
cluster model of [molinari1996](@citet) is an N-body scheme instead: the mean
strain of every inclusion is solved for, accounting for the pairwise interaction
with each neighbor inside a cluster, on top of the interaction with the matrix.
It acts on a [`ParticleAssembly`](@ref), which carries the positions an `RVE`
does not.

![The positions enter, through the interaction tensor of every pair.](../assets/schemes/scheme_cluster.svg)

Notation as in the [Nomenclature](@ref nomenclature); the interaction tensor
``\mathbb{T}^{IJ}`` and the Green operator are defined on
[the interaction page](@ref th-interaction).

## 1. From the integral equation to a linear system

Take the matrix, of stiffness ``\mathbb{C}_0`` and volume fraction ``f_0``, as
reference, write ``\Delta\mathbb{C}_J = \mathbb{C}_J - \mathbb{C}_0`` for the stiffness
contrast of inclusion ``J``, and assume the strain
uniform in each inclusion. Averaging the Lippmann-Schwinger equation over inclusion
``I`` gives

```math
\boldsymbol{\varepsilon}_I = \boldsymbol{E}^0
  - \sum_J \mathbb{T}^{IJ} : \Delta\mathbb{C}_J : \boldsymbol{\varepsilon}_J ,
\qquad \Delta\mathbb{C}_J = \mathbb{C}_J - \mathbb{C}_0 ,
```

and relating ``\boldsymbol{E}^0`` to the macroscopic strain
``\boldsymbol{E}`` through the average of the same equation yields

```math
\boldsymbol{\varepsilon}_I = \boldsymbol{E}
  - \sum_J \mathbb{T}^{IJ} : \Delta\mathbb{C}_J : \boldsymbol{\varepsilon}_J
  + \mathbb{E}^0 : \sum_K f_K\, \Delta\mathbb{C}_K : \boldsymbol{\varepsilon}_K .
```

!!! warning "The paper's own sign is the opposite one"
    [molinari1996](@citet) writes these two equations with a ``+`` in front of the
    interaction sum, because their ``\Gamma^{IJ}`` is the opposite of this package's
    ``\mathbb{T}^{IJ}`` (their self term is ``\Gamma^{II} = -\mathbb{P}_0``). The
    equations above are theirs with that single flip applied — see the
    [convention note](@ref th-interaction). Nothing else in this page or in the
    implementation carries a compensating sign.

Two identities connect this to the rest of the package:

```math
\mathbb{T}^{II} = +\,\mathbb{P}_0 , \qquad \mathbb{E}^0 = +\,\mathbb{P}_{\mathcal{B}} ,
```

the self term of the interaction family **being** the Hill tensor of the inclusion,
and the far-field operator the Hill tensor of the region ``\mathcal{B}`` that the
cluster fills. In a periodic medium the strain reads
``\boldsymbol{\varepsilon} = \boldsymbol{E} - \boldsymbol{\Gamma}^\infty * (\boldsymbol{\tau} - \langle\boldsymbol{\tau}\rangle)``
with ``\boldsymbol{\tau} = \Delta\mathbb{C}:\boldsymbol{\varepsilon}`` the polarization and
``\boldsymbol{\Gamma}^\infty`` the Green operator of the infinite matrix: the source of
a cell has a zero mean, so the sum over the cells converges absolutely. Truncated to
the cells within a ball ``\mathcal{B}`` centered on the receiver, it leaves the sum of
the interactions with the images and the mean polarization contracted with

```math
\int_{\mathcal{B}} \boldsymbol{\Gamma}^\infty\,\mathrm{d}V = \mathbb{P}_{\mathcal{B}} ,
```

the Hill tensor of the ball in the matrix, whatever the shape of the inclusions. A
[`PeriodicBox`](@ref) sums the images in a ball and takes this operator. For spheres
in an isotropic matrix it is also their own Hill tensor ``\mathbb{P}_0``, the case of
[molinari1996](@citet). For an isotropic matrix and spherical inclusions,

```math
\mathbb{P}_0 = \frac{1}{3k_0+4\mu_0}\,\mathbb{J}
  + \frac{3\,(k_0+2\mu_0)}{5\,\mu_0\,(3k_0+4\mu_0)}\,\mathbb{K} .
```

## 2. Families and the cluster

An infinite array is reduced to ``N`` unknowns by taking a periodic elementary
representative volume containing ``N`` inclusions. Each inclusion of the cell carries a
**family** of periodic images, all subjected to the same fields, and the sums are
truncated to the images lying within a cluster radius ``R_c`` of the receiver:

```math
\bar{\mathbb{T}}^{IK} = \sum_{J \in \mathcal{C}_I \cap \mathcal{F}_K,\; J \ne I}
   \mathbb{T}^{IJ} ,
```

``\mathcal{C}_I`` being the cluster attached to ``I`` and ``\mathcal{F}_K`` the family
``K``. Convergence as ``R_c \to \infty`` is proved in their Appendix B — see the
cutoff discussion of [Two-inclusion interaction tensors](@ref th-interaction) §7.

## 3. The block system

Splitting ``\mathbb{T}^{II}`` out of the sum and writing
``\boldsymbol{\varepsilon}_K = \mathbb{A}_K : \boldsymbol{E}`` turns the above into a
linear system whose unknowns are order-4 tensors:

```math
\sum_K \mathbb{M}_{IK} : \mathbb{A}_K = \mathbb{I} ,
\qquad
\boxed{\;\mathbb{M}_{IK} = \delta_{IK}\,\mathbb{I}
  + \big[\bar{\mathbb{T}}^{IK} + \delta_{IK}\,\mathbb{P}_0 - f_K\,\mathbb{E}^0\big]
    : \Delta\mathbb{C}_K \;}
```

with ``\mathbb{P}_0`` the Hill tensor of inclusion ``I``; for spheres
``\mathbb{E}^0 = \mathbb{P}_0`` and the bracket is
``\bar{\mathbb{T}}^{IK} + (\delta_{IK} - f_K)\,\mathbb{P}_0``.

A **single** expression covers both the diagonal and the off-diagonal block, which is
the practical dividend of the convention adopted here: in the opposite one the
two cases carry opposite signs and have to be written separately.

The matrix concentration follows from the strain average rule and the effective
stiffness from the stress one:

```math
f_0\, \mathbb{A}_0 = \mathbb{I} - \sum_I f_I\, \mathbb{A}_I ,
\qquad
\mathbb{C}^{\mathrm{hom}} = f_0\, \mathbb{C}_0 : \mathbb{A}_0
  + \sum_I f_I\, \mathbb{C}_I : \mathbb{A}_I .
```

The implementation flattens the system onto the Kelvin-Mandel basis — where ``:``
becomes an ordinary matrix product — and solves it with one dense factorization, rather
than reproducing the tensorial Gauss elimination of the paper.

The unknowns of the system are therefore the concentration tensors themselves,
and [`concentration_tensors`](@ref) returns them in the form of
[the overview](@ref th-estimate-concentration): one strain tensor
``\mathbb A_I`` per family, keyed `:family_<label>`, with
``\mathbb A_{\sigma\varepsilon,I} = \mathbb C_I:\mathbb A_I``, and the matrix
closing both averages as above.

## 4. The Mori–Tanaka limit

Reduce the cluster to its own receiver. Every ``\bar{\mathbb{T}}`` vanishes and,
for spheres,

```math
\mathbb{M}_{II} = \mathbb{I} + (1-f_I)\,\mathbb{P}_0 : \Delta\mathbb{C}_I ,
\qquad
\mathbb{M}_{IK} = -f_K\, \mathbb{P}_0 : \Delta\mathbb{C}_K ,
```

which is the Mori–Tanaka system term by term.

!!! note "An exact degeneracy, not an approximation"
    With `cluster_radius = 0` the cluster model **is** [`MoriTanaka`](@ref), as an
    algebraic identity — Appendix C of [molinari1996](@citet).
    The test suite checks it to machine precision, for one family and for two, in
    elasticity and in conduction. It is the sharpest available statement that the
    assembly of ``\mathbb{M}`` is right.

## 5. What the cluster provides

Since ``\bar{\mathbb{T}}`` has no isotropic part
([Two-inclusion interaction tensors](@ref th-interaction) §4), the correction is
purely deviatoric:

* the effective **bulk** modulus of a cubic array equals the Mori–Tanaka one exactly;
* the effective **shear** moduli do not, and the array is *cubic*, not isotropic — the
  two shear constants differ;
* for a statistically isotropic arrangement the orientation average of
  ``\bar{\mathbb{T}}`` vanishes and the model collapses back onto Mori–Tanaka. The
  cluster model is therefore a statement about *anisotropic or specific* arrangements,
  which is why it needs a [`ParticleAssembly`](@ref) rather than an `RVE`.

Their own results, reproduced in `scripts/91`: the estimate is flat beyond
``R_c \approx 2`` periods; Mori–Tanaka *overestimates* the shear modulus of a
simple-cubic array of stiff spheres, so it is not a bound for that distribution; and at
equal volume fraction the SC, BCC and FCC arrangements differ, the simple-cubic one
being the softest.

## Where to go next

The next page, [The equivalent inclusion method](@ref th-eim), poses the same
problem as a Galerkin discretization, which reduces to the system of §3 under
periodic boundary conditions and adds a rigorous bound to the estimate. The
results of [molinari1996](@citet) quoted in §5 are reproduced in
[The cluster model on cubic arrays](@ref app-cluster-model), and the
construction of a [`ParticleAssembly`](@ref) is described in
[Particle assemblies and N-body schemes](@ref man-assemblies). The API entries
are in [API — Particle assemblies](@ref api-assemblies).

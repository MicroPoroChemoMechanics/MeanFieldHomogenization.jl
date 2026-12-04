# [The equivalent inclusion method](@id th-eim)

!!! info "Before this page"
    [Two-inclusion interaction tensors](@ref th-interaction), where
    ``\mathbb{T}^{ab}`` and the Green operator are defined, and
    [The cluster model](@ref th-cluster), to which §3 relates the method.

The equivalent inclusion method of [brisard2014](@citet) is a Galerkin
discretization of the weak form of the Lippmann-Schwinger equation, with the polarization taken piecewise
polynomial over the inclusions. Unlike every other scheme of the package it also
delivers a **rigorous bound** on the apparent stiffness.

![A polarization per inclusion, in a periodic cell and its images.](../assets/schemes/scheme_eim.svg)

Where [moschovidis1975](@citet) discretized the *strong* form by
Taylor expansion and collocation, the variational form discretizes the *weak* one — and
inherits the extremum property of the Hashin–Shtrikman principle.

Notation as in the [Nomenclature](@ref nomenclature); the interaction tensor
``\mathbb{T}^{ab}`` and the Green operator ``\mathbb{G}^0`` are defined on
[the interaction page](@ref th-interaction).

## 1. Variational form

The modified Lippmann-Schwinger equation of
[brisard2013bc](@cite), posed on an **ellipsoidal** statistical
volume element ``\Omega`` embedded in an infinite medium of the matrix stiffness, has
the weak form: find ``\boldsymbol{\tau} \in \mathcal{V}`` such that
``a(\boldsymbol{\tau},\boldsymbol{\varpi}) = \ell(\boldsymbol{\varpi})`` for every
``\boldsymbol{\varpi} \in \mathcal{V}``, with

```math
a(\boldsymbol{\tau},\boldsymbol{\varpi})
  = \big\langle \boldsymbol{\varpi} : (\mathbb{C}-\mathbb{C}_0)^{-1}
      : \boldsymbol{\tau} \big\rangle
  + \big\langle \boldsymbol{\varpi} : \mathbb{G}^0 * \boldsymbol{\tau} \big\rangle
  - \langle\boldsymbol{\varpi}\rangle : \mathbb{P}_\Omega
      : \langle\boldsymbol{\tau}\rangle ,
```

```math
\ell(\boldsymbol{\varpi}) = \boldsymbol{E} : \langle\boldsymbol{\varpi}\rangle .
```

The last term of ``a`` comes from Eshelby's theorem applied to the SVE *itself* —
legitimate because ``\Omega`` is an ellipsoid — and ``\mathbb{P}_\Omega`` is its Hill
tensor. It is what implements the mixed boundary conditions: a uniform strain at
infinity plus a uniform surface traction chosen so that the loading parameter coincides
with the macroscopic strain.

## 2. Galerkin discretization

Take the polarization piecewise polynomial of degree ``p`` over each inclusion,

```math
\boldsymbol{\tau}_p(\underline{x}) = \sum_{a=1}^{N} \sum_{k \in \mathcal{I}_p}
   \chi_a(\underline{x})\,
   (\underline{x}-\underline{x}_a)^k_\bullet\, \boldsymbol{\tau}^k_a ,
```

with ``\chi_a`` the indicator function of ``\Omega_a``. This is their discrete problem. At ``p = 0`` — one constant polarization per inclusion — dividing by
``|\Omega_a|`` gives

```math
\Big[(\mathbb{C}_a-\mathbb{C}_0)^{-1} + \mathbb{P}_a
     - f_a\, \mathbb{P}_\Omega\Big] : \boldsymbol{\tau}_a
 \;+\; \sum_{b \ne a}\Big[\mathbb{T}^{ab}(\underline{r}_{ab})
     - f_b\, \mathbb{P}_\Omega\Big] : \boldsymbol{\tau}_b
 \;=\; \boldsymbol{E} ,
```

```math
\mathbb{C}^{\mathrm{app}} : \boldsymbol{E}
  = \mathbb{C}_0 : \boldsymbol{E} + \sum_a f_a\, \boldsymbol{\tau}_a .
```

Local fields follow at no extra cost:
``\boldsymbol{\varepsilon}_a = (\mathbb{C}_a-\mathbb{C}_0)^{-1}:\boldsymbol{\tau}_a``
and
``\boldsymbol{\sigma}_a = \mathbb{C}_0 : \boldsymbol{\varepsilon}_a +
\boldsymbol{\tau}_a``. Solving the system for a unit macroscopic strain, the
polarization of each particle is a fourth-order tensor applied to
``\boldsymbol E``, and so is its mean strain: these are the concentration tensors
``\mathbb A_a`` that [`concentration_tensors`](@ref) returns, one per particle, in
the form of [the overview](@ref th-estimate-concentration), the matrix closing
both averages.

!!! note "Transcribed verbatim"
    The package shares the sign convention of [brisard2023](@citet) (see the
    [convention note](@ref th-interaction)), so the system above is transcribed with
    nothing flipped: the self term ``|\Omega_a|^{-1}S^{00}_a`` is ``+\mathbb{P}_a``,
    which is ``\mathbb{T}^{aa}``, and every block carries a plus. It is the *cluster
    model* page that has a flip to declare.

## 3. Relation to the cluster model

[brisard2014](@citet) observes that at ``k = l = 0`` the influence
pseudotensors *coincide* with the interaction tensors of
[berveiller1987](@citet) and
[molinari1996](@citet). The two schemes of this package
accordingly share [`interaction_tensor`](@ref), and differ only in how the far field is
closed:

| | far-field term | boundary treatment |
| :-- | :-- | :-- |
| [`EquivalentInclusion`](@ref) | ``\mathbb{P}_\Omega``, Hill tensor of the SVE | [`MixedBC`](@ref) — no periodization |
| [`ClusterModel`](@ref) | ``\mathbb{P}_{\mathcal{B}}``, Hill tensor of the ball of summation of the images ([derivation](@ref th-cluster)) | [`PeriodicBox`](@ref) — cluster cutoff |

Under a `PeriodicBox` the first reduces to the second, and the two agree to machine
precision — the acceptance criterion of the implementation.

Two further exact degeneracies:

* a single spherical particle concentric in a spherical SVE gives
  ``\mathbb{P}_\Omega = \mathbb{P}``, the self block becomes
  ``(\mathbb{C}_1-\mathbb{C}_0)^{-1} + (1-f)\,\mathbb{P}``, and the scheme **is**
  Mori–Tanaka — at every volume fraction, not only in the dilute limit;
* as ``f \to 0`` both collapse onto [`Dilute`](@ref).

## 4. Bounds

Introducing
``\mathcal{H}(\boldsymbol{\varpi}) = \ell(\boldsymbol{\varpi}) -
\tfrac{1}{2}\,a(\boldsymbol{\varpi},\boldsymbol{\varpi})``, the exact solution
satisfies

```math
\mathcal{H}(\boldsymbol{\tau}) = \tfrac{1}{2}\,\boldsymbol{E} :
   \big(\mathbb{C}^{\mathrm{app}} - \mathbb{C}_0\big) : \boldsymbol{E} ,
```

and the discrete one the same identity with ``\mathbb{C}^{\mathrm{app},p}``. Since
``\mathcal{H}`` is minimum (resp. maximum) at ``\boldsymbol{\tau}`` when
``\mathbb{C}_a \le \mathbb{C}_0`` (resp. ``\ge``) for every ``a``:

```math
\mathbb{C}_a \le \mathbb{C}_0 \;\;\forall a
  \;\Longrightarrow\;
  \mathbb{C}^{\mathrm{app}} \le \mathbb{C}^{\mathrm{app},p} ,
```

an **upper** bound, and a **lower** one in the opposite case. Two consequences: the
estimate improves monotonically as ``p`` grows (the trial space only gets larger), and
mixed contrasts give no bound at all. [`eim_bound_type`](@ref) reports which case holds.

Taking the polarization constant *and equal* across all inclusions instead recovers the
classical bounds of [hashin1962](@citet); letting it vary from one
inclusion to the next is what sharpens them.

## 5. Reference results

[brisard2014](@citet), Table 1 — plane strain, ``N = 160`` circular
pores of radius ``a`` in a circular SVE of radius ``R = 20a``, porosity ``\varphi = 0.4``,
``\nu_0 = 0.3``, 1000 realizations; the bounds, read from the package's
literature file:

```@example eim_reference
using MeanFieldHomogenization, JSON
paper = JSON.parsefile(joinpath(pkgdir(MeanFieldHomogenization), "data", "literature", "brisard2014.json"))
[(order = r["p"], bound_μ_over_μ₀ = r["bound_mu_over_mu0"], dofs = r["dofs"]) for r in paper["tables"]["table1_plane_strain"]]
```

```@example eim_reference
Main.show_literature("brisard2014") # hide
```

Their finite-element reference is ``0.244\,\mu_0`` and the Hashin–Shtrikman upper
bound ``0.349\,\mu_0``: the order-zero estimate already improves on the latter by 11 %.
Their Table 2, in 3D with polydisperse spherical pores (``N = 20/40/140`` of radii
``\rho_1``, ``0.7\rho_1``, ``0.4\rho_1``, ``\varphi = 0.45``, ``R = 4.56\,\rho_1``) gives
``0.381\,\mu_0`` at ``p = 0``. `scripts/93` reproduces the ``p = 0`` row of Table 1.

!!! note "Only order = 0 is implemented"
    Orders ``p \ge 1`` require the influence *pseudotensors* of the paper (its §4 and Appendices B and C).
    These are not tensors — they need their own change-of-basis machinery — and were
    generated by the authors with a computer algebra system. Requesting a higher order
    raises an `ArgumentError` rather than silently returning the order-zero answer.

## 6. Slender fibers in conduction

[martin2023](@citet) specialize the method to slender cylinders in
steady conduction, taking the polarization polynomial in the *axial* coordinate and
constant across the section. Their interaction coefficients reduce, after a multipole
step, to nested one-dimensional integrals along the two axes, and their self-influence
coefficients are precomputed by finite elements. The `:quadrature` back-end of
[`interaction_tensor`](@ref) evaluates the same integrals directly; the axial
polynomial enrichment is not implemented.

## Where to go next

Beyond the schemes, [Levin's theorem](@ref th-levin) draws from the
concentration tensors of any of these schemes the response of the composite to
free strains and prestresses of its phases. The table of §5 is reproduced in
[The equivalent inclusion method, against a published table](@ref app-eim-assembly).
The construction of a [`ParticleAssembly`](@ref) is in
[Particle assemblies and N-body schemes](@ref man-assemblies), and the API
entries are in [API — Particle assemblies](@ref api-assemblies).

Next in this chapter: [The multipole expansion method](@ref th-mem) — the whole field around each sphere, as a series of harmonics carried from one center to the next [kushch2013](@cite).

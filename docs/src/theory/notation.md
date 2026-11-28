# [Conventions](@id th-notation)

This page fixes the conventions that the formulas of the documentation take for
granted: the sign under which elasticity and conduction share one set of
formulas, the sign of the Green operator, the bases in which isotropic and
transversely isotropic tensors are written, the norm of a deviator, the geometry
of an ellipsoid and the storage of tensors. The typeface of each kind of object, the operators and the
list of the symbols are in the [Nomenclature](@ref nomenclature).

## [Elasticity and transport: one set of formulas](@id th-notation-sigma-q)

Hooke's law carries no minus sign; Fourier's and Fick's do. That single
asymmetry — ``\boldsymbol{\sigma} = \mathbb{C}:\boldsymbol{\varepsilon}``
against ``\underline{q} = -\boldsymbol{K}\cdot\underline{\operatorname{grad}}\,T`` — is the only reason
order-2 and order-4 mean-field formulas ever look as though they disagreed on a
sign. The documentation and the code remove it by taking as the stress
analog **minus** the flux:

```math
\boxed{\;\boldsymbol{\sigma} \;\equiv\; -\,\underline{q}
   \;=\; \boldsymbol{K}\cdot\underline{\operatorname{grad}}\,T\;}
```

This is not bookkeeping. Take a surface of outward normal ``\underline{n}``:

- in mechanics, ``\boldsymbol{\sigma}\cdot\underline{n}`` is the traction — the
  force the material **outside** exerts on the material **inside**;
- in conduction, ``-\underline{q}\cdot\underline{n}`` is the flux **entering**
  the domain — what the outside delivers to the inside.

With ``\boldsymbol{\sigma} \equiv -\underline{q}``, the quantity
``\boldsymbol{\sigma}\cdot\underline{n}`` is, in *both* theories, what the
exterior transmits to the interior across that surface. The two objects are the
same physical thing, and the analogy is structural rather than notational —
which is why every formula of this documentation comes out identical, symbol
for symbol:

| elasticity (order 4) | transport (order 2) |
| :------------------- | :------------------ |
| ``\boldsymbol{\varepsilon}`` | ``\underline{\operatorname{grad}}\,T`` |
| ``\boldsymbol{\sigma} = \mathbb{C}:\boldsymbol{\varepsilon} + \boldsymbol{\tau}`` | ``-\underline{q} = \boldsymbol{K}\cdot\underline{\operatorname{grad}}\,T + \underline{\tau}_q`` |
| ``\mathbb{C}`` | ``\boldsymbol{K}`` |
| ``\mathbb{P}``, ``\mathbb{A}``, ``\mathbb{T}^{ab}``, ``\mathbb{G}^0`` | ``\boldsymbol{P}``, ``\boldsymbol{A}``, ``\boldsymbol{T}^{ab}``, ``\boldsymbol{G}^0`` |
| ``\boldsymbol{\varepsilon} = -\mathbb{P}:\boldsymbol{\tau}`` | ``\underline{\operatorname{grad}}\,T = -\boldsymbol{P}\cdot\underline{\tau}_q`` |

Two consequences worth keeping in mind while reading the code:

- the concentration tensors named `flux_gradient_concentration`, `flux_flux_concentration`,
  `gradient_flux_concentration` carry ``\boldsymbol{\sigma} = -\underline{q}``, not
  ``\underline{q}``. One function serves both physics under these names; the
  sign is the one stated here.
- a conductivity ``\boldsymbol{K}`` and a stiffness ``\mathbb{C}`` are then
  interchangeable in every scheme, which is exactly why one implementation
  serves both physics.

## [The Green operator maps a polarization onto minus the field](@id th-notation-green-sign)

The second convention that must be fixed once is the sign of the Green
operator, since two incompatible ones are current in the literature. This
documentation follows [brisard2023](@citet):

```math
\boldsymbol{\varepsilon}(\underline{x}) = \boldsymbol{E}
  - \int \mathbb{G}^0(\underline{x}-\underline{y}):
      \boldsymbol{\tau}(\underline{y})\,\mathrm{d}V_{\underline{y}},
\qquad
\mathbb{G}^0_{ijkl}
  = -\Big[\frac{\partial^2 G_{ik}}{\partial x_j\partial x_l}\Big]_{(ij)(kl)} .
```

The leading minus makes the Fourier symbol of ``\mathbb{G}^0`` positive
semi-definite and its interior average **plus** the Hill tensor,
``\mathbb{T}^{aa} = +\mathbb{P}``, so the one-inclusion case is the
``\boldsymbol{\varepsilon} = -\mathbb{P}:\boldsymbol{\tau}`` used on every page
of this section. [Interaction tensors](@ref th-interaction) develops the
consequences and names the references that use the opposite sign.

## [Isotropic and transversely isotropic bases](@id th-notation-bases)

Any isotropic order-4 tensor is a combination of the spherical and deviatoric
projectors, with ``\mathbb{I}`` the order-4 identity:

```math
\mathbb{J} = \tfrac{1}{3}\,\boldsymbol{1}\otimes\boldsymbol{1},
\qquad
\mathbb{K} = \mathbb{I} - \mathbb{J},
\qquad
\mathbb{C}^{\mathrm{iso}} = 3k\,\mathbb{J} + 2\mu\,\mathbb{K}.
```

A transversely isotropic order-4 tensor needs five coefficients. The
documentation uses the **Walpole basis** ``(\mathbb{W}_1,\dots,\mathbb{W}_6)``,
in which a *major-symmetric* tensor has ``\mathbb{W}_3`` and ``\mathbb{W}_4``
sharing a single coefficient — hence five independent numbers written
``(P_1, P_2, P_3, P_5, P_6)``, with no ``P_4``:

```math
\mathbb{P} = P_1\,\mathbb{W}_1 + P_2\,\mathbb{W}_2
           + P_3\,(\mathbb{W}_3+\mathbb{W}_4)
           + P_5\,\mathbb{W}_5 + P_6\,\mathbb{W}_6 .
```

This is the storage used by `TensND.TensTI{4}` and by
[`hill_tensor`](@ref) on a transversely isotropic matrix
[walpole1981, barthelemyIJES2020_hilltrans](@cite).

## [Mean and deviatoric parts, and the deviatoric norm](@id th-notation-deviatoric)

A stress splits into a mean part and a deviator, and the deviator is measured by
its norm:

```math
\sigma_m = \tfrac{1}{3}\,\mathrm{tr}\,\boldsymbol{\sigma},
\qquad
\boldsymbol{\sigma}^d = \boldsymbol{\sigma} - \sigma_m\,\boldsymbol{1} = \mathbb{K}:\boldsymbol{\sigma},
\qquad
\sigma_d = \sqrt{\boldsymbol{\sigma}^d:\boldsymbol{\sigma}^d}.
```

The same holds for a macroscopic stress, with ``\Sigma_m``, ``\boldsymbol{\Sigma}^d``
and ``\Sigma_d``, and for a strain, with
``\varepsilon_d = \sqrt{\boldsymbol{\varepsilon}^d:\boldsymbol{\varepsilon}^d}``. The norm
carries no factor, as in [barthelemyThesis2005](@cite). Other references put
``\tfrac{1}{2}`` under the root, which makes ``\sigma_d`` the square root of the
second invariant ``J_2``, or ``\tfrac{3}{2}``, which makes it the von Mises
equivalent stress. With the norm above, an isotropic solid gives
``\sigma_d = 2\mu\,\varepsilon_d``, and a uniaxial stress
``\sigma\,\underline{e}_1\otimes\underline{e}_1`` gives ``\sigma_d = \sqrt{2/3}\,|\sigma|``:
a von Mises solid of tensile strength ``\sigma_t`` obeys
``\sigma_d \le \sqrt{2/3}\,\sigma_t``.

A page that reproduces the analytical results of an article keeps the
normalization of that article, so that its formulas and figures can be compared
with it. Such a page says so where it defines ``\sigma_d``, and gives the
conversion to the norm above.

## [Ellipsoid geometry](@id th-notation-ellipsoid)

An ellipsoid is described by an invertible order-2 **shape tensor**
``\boldsymbol{A}`` such that ``\boldsymbol{A}^{\!T}\!\cdot\boldsymbol{A}`` is
symmetric positive definite, with eigenvalues the squared semi-axes:

```math
\underline{x}\in\mathcal{E}_{\boldsymbol{A}}
\iff
\underline{x}\cdot(\boldsymbol{A}^{\!T}\!\cdot\boldsymbol{A})^{-1}
\cdot\underline{x}\le 1,
\qquad
\boldsymbol{A}^{\!T}\!\cdot\boldsymbol{A}
= \sum_{i=1}^{3}\rho_i^{2}\,
  \underline{e}^{\boldsymbol{A}}_i\otimes\underline{e}^{\boldsymbol{A}}_i .
```

Semi-axes are ordered ``a = \rho_1 \ge b = \rho_2 \ge c = \rho_3``, with
``(\underline{e}^{\boldsymbol{A}}_i)`` the orthonormal eigenvectors. Two aspect
ratios recur:

- ``\eta = b/a`` — in-plane aspect ratio (of a crack, in particular);
- ``\omega`` — the *flatness* ``c/a``, or the axial-to-transverse ratio of a
  spheroid, depending on the page. **It is always redefined locally**, because
  the two usages differ.

The figure below is drawn from an actual [`Ellipsoid`](@ref) instance, so the
guides are the stored ``\rho_i`` in the stored frame — the same ones every
closed form on the following pages is written in. Semi-axes
``(a, b, c) = (3, 1.5, 0.8)``, hence ``\eta = 0.5`` and ``\omega \approx 0.27``.

```@example notation
using MeanFieldHomogenization
include(joinpath(pkgdir(MeanFieldHomogenization), "scripts", "common", "docviz.jl"));
nothing # hide
```

```@example notation
plotly_scene(shape_traces(Ellipsoid(3.0, 1.5, 0.8)); uid = "notation-ellipsoid",
    height = 430, title = "Semi-axes a ≥ b ≥ c and the principal frame")
```

## [Storage: Kelvin–Mandel](@id th-notation-storage)

Order-2 and order-4 tensors are stored in the **Kelvin–Mandel** convention
(orthonormal 6-dimensional basis, off-diagonal components carrying
``\sqrt{2}`` and ``2`` factors), not in the engineering Voigt convention. This
makes a double contraction an ordinary matrix product and a tensor inverse an
ordinary matrix inverse. The practical consequences when reading printed
components are spelled out in
[A storage convention worth knowing](@ref tut-first-estimate-storage).

``\mathrm{Mat}(\mathbb{C})`` denotes the ``6\times 6`` Kelvin–Mandel matrix of an
order-4 tensor, and
``\mathrm{Mat}\bigl(\mathbb{C}, \underline{e}^{\boldsymbol{A}}_i\bigr)`` the same
matrix expressed in the ellipsoid's principal frame.

## [Two rules this documentation follows](@id th-notation-rules)

**Every symbol is defined where it is used.** A page never relies on a symbol
introduced only on another page, even at the cost of repeating a definition.

!!! warning "No formula without a traceable source"
    Every expression in this documentation is either (i) accompanied by a
    citation to published work, or (ii) derived explicitly on the page from
    expressions that are. Where a convention differs between references — the
    crack opening displacement tensor ``\boldsymbol{B}`` is the notable case,
    see [Crack opening displacement](@ref th-cod-tensors) — the competing
    conventions are named and the one implemented by `MeanFieldHomogenization` is stated.

## Where to go next

The next page, [Problems of the plane](@ref th-plane-problems), fixes what a
tensor of the plane stands for in a cell of dimension 2. The conventions are
then put to work on
[The Eshelby inclusion problem](@ref th-eshelby-problem), the first page of the
foundations, where the Hill tensor ``\mathbb{P}`` is defined from the uniformity
of the strain inside an ellipsoid. Its closed forms follow in
[Hill polarization tensors](@ref th-hill-tensors), written in the Walpole basis
and with the shape tensor defined above.

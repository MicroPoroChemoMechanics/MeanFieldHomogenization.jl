# [Aging linear Volterra behavior (ALV)](@id th-viscoelasticity)

!!! info "Before this page"
    [The Laplace-Carson approach](@ref th-laplace-carson), which treats the
    non-aging case contrasted below, and the elastic chain transposed on this
    page: [The Eshelby inclusion problem](@ref th-eshelby-problem),
    [Concentration and contribution tensors](@ref th-concentration) and
    [Homogenization schemes](@ref th-homogenization).

!!! tip "If the material does not age, there is a cheaper approach"
    Everything on this page treats a kernel ``\mathbb{C}(t, t')`` in which ``t``
    and ``t'`` enter **independently**, which is what forces the Volterra
    operators to be discretized directly. When the kernel depends on ``t - t'``
    alone the constitutive law is a convolution, a transform turns it into a
    product, and the whole problem reduces to an elastic one at each Carson
    variable — see [the Laplace-Carson approach](@ref th-laplace-carson).

    The two algebras differ. Creep and relaxation are
    related by ``\int_0^t \mathbb{C}(t-s):\mathrm{d}\mathbb{L}(s) =
    \mathbb{I}`` here, with ``\mathbb{C}`` the relaxation kernel and
    ``\mathbb{L}`` the creep kernel — a convolution, discretized below into the inverse of a
    block-triangular matrix — and by the pointwise reciprocal
    ``\mathbb{L}^{*}(p) : \mathbb{C}^{*}(p) = \mathbb{I}`` there. That single
    difference is the whole cost and the whole benefit of each approach.

ALV stands for **aging linear Volterra**: a linear behavior whose response at
time ``t`` depends on the whole history through a two-time kernel, the kernel
being free to age. In mechanics it is aging linear viscoelasticity, the subject
of most of this page. The same algebra holds at order 2 for a hereditary
conductivity, diffusivity or permittivity, whose kernel ``\boldsymbol{K}(t, t')``
maps the history of the gradient to the flux analog
``\boldsymbol{\sigma}\equiv-\underline{q}`` of [Conventions](@ref th-notation-sigma-q); every
statement below transposes to it by the dictionary of that page.

Everything in the elastic part of this documentation — the Eshelby problem, the
Hill polarization tensor, the concentration and contribution tensors, the
schemes built on them — carries over to **aging linear viscoelasticity**
essentially unchanged, provided two substitutions are made systematically:

| Elastic | Aging viscoelastic |
| :------ | :------------------ |
| tensor ``\mathbb{C}`` | two-time **kernel** ``\mathbb{C}(t,t')`` |
| product ``F\,X`` of scalars | Volterra product ``F\circ X`` of scalar kernels |
| double contraction ``\mathbb{A}:\mathbb{B}`` | Volterra double contraction ``\mathbb{A}\stackrel{\circ}{:}\mathbb{B}`` |
| contraction ``\boldsymbol{K}\cdot\underline{u}`` | Volterra contraction ``\boldsymbol{K}\stackrel{\circ}{\cdot}\underline{u}`` |
| tensor inverse ``\mathbb{A}^{-1}`` | Volterra inverse ``\mathbb{A}^{-1^{\circ}}`` |
| identity ``\mathbb{I}`` | ``H\,\mathbb{I}``, ``H`` the Heaviside function |

This page follows that substitution from the constitutive law to the
homogenization schemes. The derivations are those of [barthelemyIJSS2016](@citet)
(the Eshelby problem and the Hill kernel) and [barthelemyIJES2019](@citet)
(the schemes); the time discretization is the trapezoidal rule of
[bazant1972](@citet), as [sanahuja2013](@citet) applies it to homogenization.

!!! note "Notation used on this page"
    A kernel is a function of two times ``(t, t')`` — observation time and
    loading time — and is written in the same typeface as its elastic
    counterpart. As in [barthelemyIJSS2016](@citet), the Volterra product
    defined in the next section carries the contraction it replaces under a
    circle: ``\circ`` between scalar kernels (and between a scalar kernel and a
    tensor one, component by component), ``\stackrel{\circ}{:}`` for a double
    contraction, ``\stackrel{\circ}{\cdot}`` for a simple one;
    ``\bullet^{-1^{\circ}}`` is the Volterra inverse, never the ordinary inverse.
    In `MeanFieldHomogenization` these operations are
    [`volterra_product`](@ref) and [`volterra_inverse`](@ref).

## [1. The aging linear viscoelastic behavior](@id th-visco-behavior)

The strain and stress histories are related by a **Stieltjes integral**
[barthelemyIJSS2016](@cite):

```math
\boldsymbol{\varepsilon}(t)
= \int_{t'=-\infty}^{t}\mathbb{L}(t,t'):\mathrm{d}\boldsymbol{\sigma}(t'),
\qquad
\boldsymbol{\sigma}(t)
= \int_{t'=-\infty}^{t}\mathbb{C}(t,t'):\mathrm{d}\boldsymbol{\varepsilon}(t'),
```

with ``\mathbb{L}`` the creep compliance kernel and ``\mathbb{C}`` the
relaxation kernel. Causality imposes ``\mathbb{C}(t,t') = 0`` for ``t < t'``.

The **non-aging** case is the special one where the kernels depend on ``t`` and
``t'`` only through their difference ``t-t'``. There, and only there, the
Laplace–Carson correspondence principle applies and the problem reduces to an
elastic one with complex moduli — the approach taken in
[Viscoelastic composites](@ref tut-viscoelasticity) and cross-checked
against the present one in
[Frequency or time?](@ref tut-freq-vs-time). When a phase
*ages* — its properties evolve with its own maturity, as a hydrating cement
paste does — ``t`` and ``t'`` enter independently, there is no convolution to
transform, and the time domain is the only available approach.

### Volterra algebra

For scalar functions the Volterra operator ``\circ`` reads
``Y = F\circ X \Leftrightarrow Y(t) = \int_{t'=-\infty}^{t}F(t,t')\,\mathrm{d}X(t')``.
The relation above extends it to tensors, the circle being set over the
contraction: ``\boldsymbol{\varepsilon} = \mathbb{L}\stackrel{\circ}{:}\boldsymbol{\sigma}``,
that is ``\varepsilon_{ij} = L_{ijkl}\circ\sigma_{kl}`` [barthelemyIJSS2016](@cite).
Between two kernels of order 4 the same symbol denotes

```math
(\mathbb{A}\stackrel{\circ}{:}\mathbb{B})(t,t')
= \int_{\tau=-\infty}^{t}\mathbb{A}(t,\tau):
  \frac{\partial\mathbb{B}}{\partial\tau}(\tau,t')\,\mathrm{d}\tau .
```

and ``\stackrel{\circ}{\cdot}`` likewise replaces a simple contraction, between
the second-order kernels of conduction for instance. These products are
associative and distributive over addition, but **not commutative**: commutativity holds only for non-aging kernels
[barthelemyIJSS2016; after Maghous and Creus](@cite). Every formula below
therefore keeps its factors in order, including the apparently scalar ones.

The Heaviside function acts as the identity, ``H\circ X = X``, so the identity
elements are ``H\,\mathbb{I}`` for 4-tensor kernels and ``H\,\boldsymbol{1}``
for 2-tensor kernels. The **Volterra inverse** ``\mathbb{A}^{-1^{\circ}}`` is
defined by ``\mathbb{A}\stackrel{\circ}{:}\mathbb{A}^{-1^{\circ}} =
\mathbb{A}^{-1^{\circ}}\stackrel{\circ}{:}\mathbb{A} = H\,\mathbb{I}``; relaxation and creep
kernels are Volterra inverses of one another, ``\mathbb{C} =
\mathbb{L}^{-1^{\circ}}``.

### Discretization: kernels become block matrices

On a time grid ``t_0 < t_1 < \dots < t_n`` the Stieltjes integral is
approximated by the trapezoidal rule of [bazant1972](@citet). Strain and stress
histories become block column vectors, and each kernel a **lower
block-triangular** matrix ``\widetilde{\mathbb{C}}`` of size
``6(n+1)\times 6(n+1)``, that is ``6n\times 6n`` when ``n`` counts the
instants, as in the rest of this page, whose blocks are

```math
\bigl[\widetilde{\mathbb{C}}\bigr]_{ik} =
\begin{cases}
\mathbb{C}(t_0,t_0), & i = k = 0,\\[4pt]
\tfrac{1}{2}\bigl[\mathbb{C}(t_i,t_{i-1}) + \mathbb{C}(t_i,t_i)\bigr], & i = k > 0,\\[4pt]
\tfrac{1}{2}\bigl[\mathbb{C}(t_i,t_0) - \mathbb{C}(t_i,t_1)\bigr], & i > 0,\ k = 0,\\[4pt]
\tfrac{1}{2}\bigl[\mathbb{C}(t_i,t_{k-1}) - \mathbb{C}(t_i,t_{k+1})\bigr], & i > k > 0.
\end{cases}
```

The history is null before ``t_0``, the first instant of the grid;
[sanahuja2013](@citet), Eq. (51), writes the same rule for a history that starts
at ``t = 0``, which is the case ``t_0 = 0``.

!!! warning "A block is not a kernel value"
    ``[\widetilde{\mathbb{C}}]_{ik}`` is a *weighted combination* of kernel
    values at neighboring times, not ``\mathbb{C}(t_i,t_k)``. Reading a
    relaxation function off a column of the matrix therefore gives the wrong
    answer; the physical extraction is to apply the matrix to a unit strain
    step, which for a step at ``t_0`` amounts to summing each block row. The
    lower-triangular structure encodes causality.

This representation has the advantage that the Volterra product becomes an
ordinary matrix product and the Volterra inverse an ordinary matrix inverse
[sanahuja2013](@cite), as in the appendix of [barthelemyIJES2019](@citet). In
`MeanFieldHomogenization` the discretization is [`trapezoidal_matrix`](@ref) and the
inverse [`volterra_inverse`](@ref).

### [Jumps: an instant given twice](@id th-visco-jumps)

A stress applied at ``t'`` and held, or a phase that precipitates at ``t_s``, makes a
history or a kernel **jump**. On a grid where that instant appears once, the history,
linear between two instants, rises over the interval before it. The instant is
therefore given twice, ``t_{k-1} = t_k``: the node ``k-1`` stands for the left limit
``t_k^-`` and the node ``k`` for the right limit ``t_k^+``, and a function is evaluated
just before ``t_k`` on the first. The grid becomes ``t_0 \le t_1 \le \dots \le t_n``,
in increasing order.

With ``\boldsymbol{\varepsilon}`` linear between two distinct instants, the integral is a
sum over the intervals ``[t_{k-1}, t_k]``, with
``\Delta\boldsymbol{\varepsilon}_k = \boldsymbol{\varepsilon}(t_k) - \boldsymbol{\varepsilon}(t_{k-1})``
and ``\boldsymbol{\varepsilon}(t_{-1}) = 0``:

```math
\begin{gathered}
\boldsymbol{\sigma}(t_i) = \sum_{k=0}^{i} \mathbb{W}_{ik} : \Delta\boldsymbol{\varepsilon}_k,\\[4pt]
\mathbb{W}_{ik} =
\begin{cases}
\tfrac{1}{2}\bigl[\mathbb{C}(t_i,t_{k-1}) + \mathbb{C}(t_i,t_k)\bigr], & t_{k-1} < t_k,\\[4pt]
\mathbb{C}(t_i,t_k), & k = 0 \text{ or } t_{k-1} = t_k.
\end{cases}
\end{gathered}
```

The first line is the trapezoidal rule. The second is the Stieltjes integral of a jump,
which reads the kernel at the instant of the jump, its right limit: a phase that
precipitates at ``t_s``, of kernel ``H(t' - t_s)\,\mathbb{C}(t, t')`` with ``H(0) = 1``,
carries a strain jump at ``t_s`` whole, where the mean of the two limits would load half
of it. Gathering the terms in ``\boldsymbol{\varepsilon}(t_k)``
gives the blocks

```math
\bigl[\widetilde{\mathbb{C}}\bigr]_{ik} = \mathbb{W}_{ik} - \mathbb{W}_{i,k+1}\ (k < i),
\qquad
\bigl[\widetilde{\mathbb{C}}\bigr]_{ii} = \mathbb{W}_{ii},
```

which are those above when no instant is doubled. Composition and inversion are matrix
operations, unchanged.

### [The kernel between the instants](@id th-visco-kernel-between)

A row of the matrix gives its kernel back. Summing the blocks of row ``i`` from ``k`` on
telescopes:

```math
\sum_{j \ge k} \bigl[\widetilde{\mathbb{C}}\bigr]_{ij} = \mathbb{W}_{ik},
```

so that ``\mathbb{C}_{i0} = \mathbb{W}_{i0}``, then ``\mathbb{C}_{ik} = \mathbb{W}_{ik}`` at a
jump and ``\mathbb{C}_{ik} = 2\,\mathbb{W}_{ik} - \mathbb{C}_{i,k-1}`` otherwise, with
``\mathbb{C}_{ik} = \mathbb{C}(t_i, t_k)``. Any lower block-triangular matrix is thereby the
trapezoidal matrix of exactly one set of samples, an inverse or a composition included:
this is [`operator_law`](@ref).

Between the instants, the matrix itself says what the kernel is in ``t'``. On
``[t_{k-1}, t_k]``, a kernel linear in ``\tau`` against a history linear in ``\tau`` gives

```math
\int_{t_{k-1}}^{t_k} \mathbb{C}(t_i,\tau) : \dot{\boldsymbol{\varepsilon}}(\tau)\,\mathrm{d}\tau
= \tfrac{1}{2}\bigl[\mathbb{C}_{i,k-1} + \mathbb{C}_{ik}\bigr] : \Delta\boldsymbol{\varepsilon}_k,
```

which is the trapezoidal weight. The matrix therefore integrates exactly the kernel
``\widehat{\mathbb{C}}(t_i, \cdot)`` linear between the samples, right-continuous at a
doubled instant, against the history linear between the instants: ``\widehat{\mathbb{C}}``
is the kernel the operator holds. Between two rows the matrix holds nothing; the kernel is
taken linear in ``t`` as well. With ``a`` and ``b`` the cells of ``t`` and ``t'``
(``t_a \le t < t_{a+1}``, ``t_a`` the right limit of a doubled instant),
``\theta = (t - t_a)/(t_{a+1} - t_a)`` and ``\varphi = (t' - t_b)/(t_{b+1} - t_b)``:

```math
\widehat{\mathbb{C}}(t,t') =
\begin{cases}
(1-\theta)(1-\varphi)\,\mathbb{C}_{ab} + (1-\theta)\varphi\,\mathbb{C}_{a,b+1} & \\
\quad + \theta(1-\varphi)\,\mathbb{C}_{a+1,b} + \theta\varphi\,\mathbb{C}_{a+1,b+1}, & a > b,\\[4pt]
(1-\theta)\,\mathbb{C}_{aa} + (\theta - \varphi)\,\mathbb{C}_{a+1,a} + \varphi\,\mathbb{C}_{a+1,a+1}, & a = b,\ t' \le t,\\[4pt]
0, & t' > t.
\end{cases}
```

Below the diagonal the interpolation is bilinear; on a cell the diagonal cuts, the fourth
corner ``(a, a+1)`` lies above it, and the interpolation is linear on the triangle
``t' \le t``. The two agree on the edges of the cells. A history is read the same way,
linearly between the instants.

The cell is found by a binary search over the instants, ``O(\log n)``, and the value
takes four samples. Recovering the samples of a computed operator costs ``O(n^2)`` once
([`operator_law`](@ref)) or ``O(n)`` for the two rows of a single evaluation; an operator
built from a law evaluates the law instead.

## 2. The Eshelby problem in ALV

Consider an ellipsoid ``\mathcal{E}`` of shape tensor ``\boldsymbol{A}``
embedded in an infinite medium of relaxation kernel ``\mathbb{C}``, carrying a
uniform polarization history ``\boldsymbol{\tau}(t)``:

```math
\boldsymbol{\sigma}(\underline{x})
= \mathbb{C}\stackrel{\circ}{:}\boldsymbol{\varepsilon}(\underline{x})
+ \boldsymbol{\tau}\,\chi_{\mathcal{E}}(\underline{x}),
```

with ``\chi_{\mathcal{E}}`` the characteristic function of ``\mathcal{E}``.
Momentum balance and the decay condition at infinity give
[barthelemyIJSS2016](@cite)

```math
\underline{\operatorname{div}}\bigl(\mathbb{C}\stackrel{\circ}{:}\boldsymbol{\varepsilon}(\underline{u})\bigr)
- \boldsymbol{\tau}\cdot\underline{n}\,\delta_{\partial\mathcal{E}} = \underline{0},
\qquad
\lim_{\|\underline{x}\|\to\infty}\underline{u}(\underline{x}) = \underline{0},
```

where ``\delta_{\partial\mathcal{E}}`` is the surface Dirac distribution on the
boundary of ``\mathcal{E}`` and ``\underline{n}`` its outward normal. **This is
the elastic problem** with ``:`` replaced by ``\stackrel{\circ}{:}``.

Solving it through the ALV Green kernel yields the central result: the strain is
**uniform inside the ellipsoid**, exactly as in elasticity, and

```math
\forall\,\underline{x}\in\mathcal{E}\quad
\boldsymbol{\varepsilon}(\underline{x}) = -\,\mathbb{P}\stackrel{\circ}{:}\boldsymbol{\tau},
\qquad
\boldsymbol{\sigma}(\underline{x}) = \boldsymbol{\tau} - \mathbb{C}\stackrel{\circ}{:}\mathbb{P}\stackrel{\circ}{:}\boldsymbol{\tau},
```

the second following from the constitutive law above with ``\chi_{\mathcal{E}} = 1``.

## 3. The Hill polarization kernel

The kernel ``\mathbb{P}`` appearing above is the ALV counterpart of the elastic
Hill polarization tensor [barthelemyIJSS2016](@cite):

```math
\mathbb{P}
= \frac{\det\boldsymbol{A}}{4\pi}
  \int_{\|\underline{\xi}\|=1}
  \frac{\underline{\xi}\stackrel{s}{\otimes}
        (\underline{\xi}\cdot\mathbb{C}\cdot\underline{\xi})^{-1^{\circ}}
        \stackrel{s}{\otimes}\underline{\xi}}
       {\|\boldsymbol{A}\cdot\underline{\xi}\|^{3}}\,
  \mathrm{d}S_{\underline{\xi}} .
```

It differs from the [elastic Hill tensor](@ref th-hill-tensors) in exactly one place:
the inverse of the acoustic tensor
``\underline{\xi}\cdot\mathbb{C}\cdot\underline{\xi}`` is a **Volterra** inverse.
Like its elastic counterpart it depends only on the shape and orientation of the
ellipsoid and on the reference kernel.

The **Eshelby kernel** follows by the same definition as in elasticity,
``\mathbb{S}^{\mathrm{E}} = \mathbb{P}\stackrel{\circ}{:}\mathbb{C}``, and relates the uniform strain inside
``\mathcal{E}`` to a uniform eigenstrain history ``\boldsymbol{\varepsilon}^{\star}``:

```math
\forall\,\underline{x}\in\mathcal{E}\quad
\boldsymbol{\varepsilon}(\underline{x})
= \mathbb{S}^{\mathrm{E}}\stackrel{\circ}{:}\boldsymbol{\varepsilon}^{\star}
= \mathbb{P}\stackrel{\circ}{:}\mathbb{C}\stackrel{\circ}{:}\boldsymbol{\varepsilon}^{\star} .
```

### Isotropic matrix: time and space decouple

If the reference kernel is isotropic,
``\mathbb{C}(t,t') = 3k(t,t')\,\mathbb{J} + 2\mu(t,t')\,\mathbb{K}``, the
acoustic tensor is diagonal in the
``(\underline{\xi}\otimes\underline{\xi},\ \boldsymbol{1}-\underline{\xi}\otimes\underline{\xi})`` decomposition and can be
inverted in the Volterra sense analytically. The Hill kernel then **factorizes**
[barthelemyIJSS2016, barthelemyIJES2019](@cite):

```math
\mathbb{P}
= \bigl(k + \tfrac{4}{3}\mu\bigr)^{-1^{\circ}}\,\mathbb{U}^{\boldsymbol{A}}
+ \mu^{-1^{\circ}}\,
  \bigl(\mathbb{V}^{\boldsymbol{A}} - \mathbb{U}^{\boldsymbol{A}}\bigr),
```

where ``\mathbb{U}^{\boldsymbol{A}}`` and ``\mathbb{V}^{\boldsymbol{A}}`` are the
purely **geometric** tensors of the elastic theory
([Hill polarization tensors](@ref th-hill-tensors)):

```math
\mathbb{U}^{\boldsymbol{A}} = \frac{\det\boldsymbol{A}}{4\pi}
\int_{\|\underline{\xi}\|=1}
\frac{\underline{\xi}\otimes\underline{\xi}\otimes\underline{\xi}\otimes\underline{\xi}}
     {\|\boldsymbol{A}\cdot\underline{\xi}\|^{3}}\,\mathrm{d}S_{\underline{\xi}},
\qquad
\mathbb{V}^{\boldsymbol{A}} = \frac{\det\boldsymbol{A}}{4\pi}
\int_{\|\underline{\xi}\|=1}
\frac{\underline{\xi}\stackrel{s}{\otimes}\boldsymbol{1}
      \stackrel{s}{\otimes}\underline{\xi}}
     {\|\boldsymbol{A}\cdot\underline{\xi}\|^{3}}\,\mathrm{d}S_{\underline{\xi}} .
```

This is what makes ALV tractable: the geometry sits entirely in
``\mathbb{U}^{\boldsymbol{A}}`` and ``\mathbb{V}^{\boldsymbol{A}}`` — **the
elastic ones**, computed once per shape — and the time dependence in two
*scalar* Volterra inverses, so a ``6n \times 6n`` tensor-kernel inversion
becomes two ``n \times n`` scalar ones. [`hill_kernel`](@ref) discretizes the
matrix law, extracts ``(3k, 2\mu)``, inverts ``k+\tfrac{4}{3}\mu`` and ``\mu``
in the Volterra sense, and assembles against [`tens_UA`](@ref) and
[`tens_VA`](@ref). An anisotropic reference kernel is treated
[below](@ref th-visco-hill-aniso).

**Why the longitudinal modulus, and not the bulk one.** The Hill tensor inverts
the acoustic tensor of the reference. For an isotropic one,
``\underline{\xi}\cdot\mathbb{C}_0\cdot\underline{\xi}
= \bigl(k + \tfrac{4}{3}\mu\bigr)\,\underline{\xi}\otimes\underline{\xi} +
\mu\,\bigl(\boldsymbol{1} - \underline{\xi}\otimes\underline{\xi}\bigr)``
for a unit ``\underline{\xi}``: its two eigenvalues are the *longitudinal*
(P-wave) modulus ``k + \tfrac{4}{3}\mu`` and the shear modulus ``\mu``. These two,
not the bulk modulus alone, are the scalars the formula above inverts, which is
why the code works with the pair

```math
M_{\mathrm{long}} = k + \tfrac{4}{3}\mu = \frac{\alpha + 2\beta}{3},
\qquad
M_{\mathrm{shear}} = \mu = \frac{\beta}{2},
```

with ``(\alpha, \beta) = (3k, 2\mu)`` the coefficients of ``\mathbb{J}`` and
``\mathbb{K}``, and with their Volterra inverses
``J_{\mathrm{long}} = M_{\mathrm{long}}^{-1^{\circ}}`` and
``J_{\mathrm{shear}} = M_{\mathrm{shear}}^{-1^{\circ}}``, so that
``\widetilde{\mathbb{P}} = J_{\mathrm{long}}\,\mathbb{U}^{\boldsymbol{A}} +
J_{\mathrm{shear}}\,\bigl(\mathbb{V}^{\boldsymbol{A}} - \mathbb{U}^{\boldsymbol{A}}\bigr)``,
block by block in time.

Going back to bulk and shear is linear on the relaxation kernels:

```math
\begin{aligned}
k &= M_{\mathrm{long}} - \tfrac{4}{3}\,M_{\mathrm{shear}},
& \mu &= M_{\mathrm{shear}},
\\
\alpha &= 3\,M_{\mathrm{long}} - 4\,M_{\mathrm{shear}},
& \beta &= 2\,M_{\mathrm{shear}} .
\end{aligned}
```

It is not linear on their inverses: ``J_{\mathrm{long}}`` is the Volterra inverse
of the longitudinal kernel, not a combination of the bulk and shear creep
functions. Those are ``k^{-1^{\circ}}`` and ``\mu^{-1^{\circ}}``, one Volterra inversion
each of the kernels above; in the elastic limit
``J_{\mathrm{long}} = 1/(k + \tfrac{4}{3}\mu) \neq 1/k``.

The example below follows these steps on a Maxwell law discretized on five
instants. [`trapezoidal_matrix`](@ref) gives the ``6n \times 6n`` block matrix of
the relaxation kernel, [`iso_params_from_blocks`](@ref) its ``n \times n`` kernels
``\alpha`` and ``\beta``, and [`volterra_inverse`](@ref) the discrete Volterra
inverse of a scalar kernel (`block_size = 1`).

```@example alv_long_shear
using MeanFieldHomogenization, TensND

law = maxwell_iso(10.0, 4.0, 1.0, 0.5)   # k, μ and their relaxation times
times = collect(range(0.0, 2.0; length = 5))
α, β = iso_params_from_blocks(trapezoidal_matrix(law, times))   # 3k and 2μ

# longitudinal and shear kernels, the pair the Hill kernel inverts
M_long, M_shear = (α .+ 2 .* β) ./ 3, β ./ 2

# back to bulk and shear: linear on the relaxation kernels
k, μ = M_long .- (4 / 3) .* M_shear, M_shear
(k ≈ α ./ 3, μ ≈ β ./ 2)
```

The inverses do not convert this way: the longitudinal creep kernel differs from
the bulk one, already at the first instant, where both reduce to the elastic
values ``1/(k + \tfrac{4}{3}\mu)`` and ``1/k``.

```@example alv_long_shear
J_long = volterra_inverse(M_long; block_size = 1)
J_shear = volterra_inverse(M_shear; block_size = 1)
J_bulk = volterra_inverse(k; block_size = 1)
(J_long[1, 1], J_bulk[1, 1], 1 / (10.0 + 4 / 3 * 4.0), 1 / 10.0)
```

Assembling ``J_{\mathrm{long}}\,\mathbb{U}^{\boldsymbol{A}} +
J_{\mathrm{shear}}\,(\mathbb{V}^{\boldsymbol{A}} - \mathbb{U}^{\boldsymbol{A}})``
by hand, in Kelvin–Mandel components, gives the Hill kernel that
[`hill_kernel`](@ref) returns:

```@example alv_long_shear
ell = Ellipsoid(3.0, 1.0, 1.0)
U = TensND.mandel(TensND.canonical_components(tens_UA(ell)); symmetrize = true)
D = TensND.mandel(TensND.canonical_components(tens_VA(ell)); symmetrize = true) - U
kron(J_long, U) + kron(J_shear, D) ≈ hill_kernel(ell, law, times)
```

For a **sphere** the geometric tensors are
``\mathbb{U}^{\boldsymbol{A}} = \tfrac{1}{3}\mathbb{J} + \tfrac{2}{15}\mathbb{K}``
and ``\mathbb{V}^{\boldsymbol{A}} = \tfrac{1}{3}\mathbb{I}``, giving the closed
form [barthelemyIJSS2016](@cite)

```math
\begin{aligned}
\mathbb{P}^{\mathrm{sphere}}
&= (3k+4\mu)^{-1^{\circ}}\circ
  \Bigl(H\,\mathbb{J}
      + \tfrac{3}{5}\,(k+2\mu)\circ\mu^{-1^{\circ}}\,\mathbb{K}\Bigr),
\\
\mathbb{S}^{\mathrm{sphere}}
&= 3\,(3k+4\mu)^{-1^{\circ}}\circ
  \Bigl(k\,\mathbb{J} + \tfrac{2}{5}(k+2\mu)\,\mathbb{K}\Bigr).
\end{aligned}
```

### [Anisotropic reference: the mean over the directions](@id th-visco-hill-aniso)

Let the reference ``\mathbb{C}`` be any tensor of kernels with the minor
symmetries, whose instantaneous moduli ``\mathbb{C}(t,t)`` are positive
definite. This section establishes the formula of the Hill kernel in that case,
states which symmetries it keeps, and gives the way it is computed.

**The formula.** The Volterra operators act on time and the Fourier transform
on space, so that they commute. With
``\hat{f}(\underline{\xi}) = \int f(\underline{x})\,\mathrm{e}^{-\mathrm{i}\underline{\xi}\cdot\underline{x}}\,\mathrm{d}V_x``,
the equilibrium equation of §2 becomes, at each ``\underline{\xi}``,

```math
\boldsymbol{K}(\underline{\xi})\stackrel{\circ}{\cdot}\underline{\hat{u}}(\underline{\xi})
= \mathrm{i}\,\hat{\chi}_{\mathcal{E}}(\underline{\xi})\,\boldsymbol{\tau}\cdot\underline{\xi},
\qquad
\boldsymbol{K}(\underline{\xi}) = \underline{\xi}\cdot\mathbb{C}\cdot\underline{\xi},
```

where the acoustic tensor ``\boldsymbol{K}(\underline{\xi})`` is a second-order
tensor of kernels, ``K_{jk}(t,t') = \xi_i\,C_{ijkl}(t,t')\,\xi_l``. Its
instantaneous value ``\boldsymbol{K}(\underline{\xi})(t,t)`` is the acoustic
tensor of the instantaneous moduli, positive definite for
``\underline{\xi}\neq\underline{0}``: this is the condition for
``\boldsymbol{K}(\underline{\xi})`` to have a Volterra inverse. The strain
``\boldsymbol{\hat{\varepsilon}} = \mathrm{i}\,\underline{\xi}\stackrel{s}{\otimes}\underline{\hat{u}}``
follows:

```math
\boldsymbol{\hat{\varepsilon}}(\underline{\xi})
= -\,\hat{\chi}_{\mathcal{E}}(\underline{\xi})\,
  \boldsymbol{\Gamma}(\underline{\xi})\stackrel{\circ}{:}\boldsymbol{\tau},
\qquad
\boldsymbol{\Gamma}(\underline{\xi})
= \underline{\xi}\stackrel{s}{\otimes}
  \boldsymbol{K}(\underline{\xi})^{-1^{\circ}}
  \stackrel{s}{\otimes}\underline{\xi} .
```

For each pair ``(t,t')`` the components of ``\boldsymbol{\Gamma}`` are
functions of ``\underline{\xi}`` homogeneous of degree zero and even. For such
a function ``g``, the inverse transform of ``\hat{\chi}_{\mathcal{E}}\,g`` is
uniform inside the ellipsoid
``\mathcal{E} = \{\|\boldsymbol{A}^{-1}\cdot\underline{x}\|\le 1\}``, where it
equals the mean of ``g(\boldsymbol{A}^{-1}\cdot\underline{\zeta})`` over the
unit sphere of ``\underline{\zeta}``: this is the geometric result behind the
[elastic Hill tensor](@ref th-hill-tensors), which involves neither the moduli
nor time. Applied to every component of ``\boldsymbol{\Gamma}`` at every
``(t,t')``, it gives the uniform strain
``\boldsymbol{\varepsilon} = -\mathbb{P}\stackrel{\circ}{:}\boldsymbol{\tau}``
with

```math
\mathbb{P}
= \frac{1}{4\pi}\int_{\|\underline{\zeta}\|=1}
  \boldsymbol{\Gamma}(\boldsymbol{A}^{-1}\cdot\underline{\zeta})\,\mathrm{d}S_{\zeta},
```

which is the integral at the top of this section after the change of variable
``\underline{\zeta} = \boldsymbol{A}\cdot\underline{\xi}/\|\boldsymbol{A}\cdot\underline{\xi}\|``.

**Symmetries.** ``\boldsymbol{\Gamma}``, hence ``\mathbb{P}``, has the minor
symmetries by construction. If the reference has the major symmetry as a tensor
of kernels, ``C_{ijkl}(t,t') = C_{klij}(t,t')``, the acoustic tensor is
symmetric, ``K_{jk} = K_{kj}``, but its Volterra inverse is not: the inverse of
a symmetric matrix whose entries do not commute is not symmetric. For two
components,

```math
\begin{pmatrix} a & b \\ b & d \end{pmatrix}^{-1^{\circ}}
= \begin{pmatrix}
    s^{-1^{\circ}} & -\,s^{-1^{\circ}}\circ b\circ d^{-1^{\circ}} \\
    -\,d^{-1^{\circ}}\circ b\circ s^{-1^{\circ}} & \bullet
  \end{pmatrix},
\qquad
s = a - b\circ d^{-1^{\circ}}\circ b ,
```

and the two off-diagonal kernels differ unless ``b``, ``d`` and ``s`` commute.
**The Hill kernel against an anisotropic aging reference has therefore no major
symmetry**, ``P_{ijkl}(t,t') \neq P_{klij}(t,t')`` in general. It recovers it in
three cases: at ``t = t'``, where ``\mathbb{P}(t,t)`` is the elastic Hill
tensor of the instantaneous moduli; for a separable law
``\mathbb{C}(t,t') = r(t,t')\,\mathbb{C}_{\mathrm{el}}``, for which
``\mathbb{P} = r^{-1^{\circ}}\,\mathbb{P}_{\mathrm{el}}``
([barthelemyIJSS2016](@cite), §5.3); and for an isotropic
reference, whose acoustic tensor is a combination of the two projectors
``\underline{\xi}\otimes\underline{\xi}`` and
``\boldsymbol{1}-\underline{\xi}\otimes\underline{\xi}``.

The same lack of commutation is why the elastic closed forms do not carry over.
The [residue sums](@ref th-hill-residue-groups) and the
[coaxial transversely isotropic formulas](@ref th-hill-ti-coaxial) write the
inverse of the acoustic tensor as its adjugate over its determinant and
integrate the resulting rational function; neither exists for a matrix of
kernels. The mean over the directions is taken numerically.

**Discretization.** On ``n`` instants the reference is the
``6n\times 6n`` matrix ``\widetilde{\mathbb{C}}`` of §1, of blocks
``\mathbb{C}_{pq}`` in Kelvin–Mandel components. Let
``\boldsymbol{B}(\underline{\xi})`` be the ``6\times 3`` matrix of
``\underline{u}\mapsto\underline{\xi}\stackrel{s}{\otimes}\underline{u}`` in
these components; it is linear in ``\underline{\xi}``,
``\boldsymbol{B}(\underline{\xi}) = \sum_i \xi_i\,\boldsymbol{B}_i``. Then, block
by block in time,

```math
\begin{aligned}
\widetilde{\boldsymbol{K}}(\underline{\xi})_{pq}
&= \boldsymbol{B}(\underline{\xi})^{\mathsf{T}}\,\mathbb{C}_{pq}\,\boldsymbol{B}(\underline{\xi})
= \sum_{i,l}\xi_i\,\xi_l\,\bigl(\boldsymbol{B}_i^{\mathsf{T}}\,\mathbb{C}_{pq}\,\boldsymbol{B}_l\bigr),
\\
\widetilde{\boldsymbol{\Gamma}}(\underline{\xi})_{pq}
&= \boldsymbol{B}(\underline{\xi})\,
  \bigl[\widetilde{\boldsymbol{K}}(\underline{\xi})^{-1}\bigr]_{pq}\,
  \boldsymbol{B}(\underline{\xi})^{\mathsf{T}} ,
\end{aligned}
```

where ``\widetilde{\boldsymbol{K}}(\underline{\xi})`` is a ``3n\times 3n``
block-triangular matrix and its inverse the discrete Volterra inverse. The
matrices ``\boldsymbol{B}_i^{\mathsf{T}}\,\mathbb{C}_{pq}\,\boldsymbol{B}_l`` do not
depend on the direction and are assembled once; each direction then costs one
Volterra inverse of ``3n\times 3n``, and the Hill kernel is

```math
\widetilde{\mathbb{P}}_{pq}
= \sum_{i,l}\boldsymbol{B}_i\,
  \bigl\langle \xi_i\,\xi_l\,\widetilde{\boldsymbol{K}}(\underline{\xi})^{-1}\bigr\rangle_{pq}\,
  \boldsymbol{B}_l^{\mathsf{T}},
\qquad
\underline{\xi} = \boldsymbol{A}^{-1}\cdot\underline{\zeta},
```

``\langle\bullet\rangle`` being the mean over the unit sphere of
``\underline{\zeta}``. Nothing here assumes the blocks ``\mathbb{C}_{pq}``
symmetric, so that the reference may itself be the estimate of a scheme. The
same lines hold at order 2 with ``\boldsymbol{B}(\underline{\xi})`` the column
``\underline{\xi}`` and a scalar acoustic kernel
``\underline{\xi}\cdot\boldsymbol{K}\cdot\underline{\xi}``, in the plane with
the mean over the unit circle (``\boldsymbol{B}`` of size ``3\times 2``), and
for an infinite cylinder in a medium of space with the mean over the unit
circle of its section.

**The rule over the directions.** The integrand is even: the mean is taken on a
half sphere, in the frame of the ellipsoid, by a product rule. In the azimuth
the integrand is periodic and analytic, and the trapezoidal rule converges
geometrically. In ``z = \cos\theta`` the direction
``\boldsymbol{A}^{-1}\cdot\underline{\zeta}`` of a flat shape of aspect ratio
``\omega`` turns from the axis to the equatorial plane within the layer
``z\lesssim\omega`` (and within a cap around the pole for an elongated one),
which a Gauss–Legendre rule in ``z`` resolves only with a number of nodes of
order ``1/\omega``. The rule is therefore applied after the change of variable
``z = \omega\sinh(L\,u)``, which spreads the layer over the interval of ``u``:
the number of nodes then grows like ``\log(1/\omega)``. A similar periodic
change of variable in the azimuth handles a section far from circular.

The number of nodes is chosen on the instantaneous blocks alone: the diagonal
blocks ``\widetilde{\mathbb{P}}_{pp}`` are the elastic Hill tensors of the
``\mathbb{C}_{pp}``, computed by the same rule with ``3\times 3`` inverses, and
the rule is refined until they meet the relative tolerance `rtol`. The whole
kernel is then computed once with the rule retained (its error follows that of
the diagonal blocks, within a factor measured below 3 on aging laws of contrast
30). The keyword `nodes` imposes the rule instead.

[`hill_kernel`](@ref) takes this path whenever the reference is not isotropic.
On a separable law the result is known exactly, which checks the rule against
the elastic [`hill_tensor`](@ref):

```@example alv_aniso_hill
using MeanFieldHomogenization, TensND, LinearAlgebra

r(t, s) = exp(-(t - s) / (0.5 + s))                          # an aging scalar kernel
ℂ₁ = TensTI{4}(40.0, 6.0, 3.0, 1.5, 2.0, (0.0, 0.0, 1.0))    # transversely isotropic moduli
times = collect(range(0.0, 2.0; length = 6))
ell = Ellipsoid(1.0, 0.5, 0.2)

P = hill_kernel(ell, ViscoLaw((t, s) -> r(t, s) * ℂ₁), times)
P_el = TensND.mandel(TensND.canonical_components(hill_tensor(ell, ℂ₁; reltol = 1.0e-12, abstol = 1.0e-13)))
r̃ = trapezoidal_matrix(ViscoLaw(r), times)
norm(P - kron(volterra_inverse(r̃; block_size = 1), P_el)) / norm(P)
```

A law with two tensor terms, ``r_1\,\mathbb{C}_1 + r_2\,\mathbb{C}_2`` with
``\mathbb{C}_1`` and ``\mathbb{C}_2`` symmetric positive definite, still gives
a symmetric kernel: the two acoustic tensors
``\boldsymbol{K}_a = \underline{\xi}\cdot\mathbb{C}_a\cdot\underline{\xi}`` are
diagonalized by one congruence,
``\boldsymbol{K}_a = \boldsymbol{W}^{\mathsf{T}}\cdot\boldsymbol{D}_a\cdot\boldsymbol{W}``,
so that the inverse is
``\boldsymbol{W}^{-1}\cdot(r_1\boldsymbol{D}_1+r_2\boldsymbol{D}_2)^{-1^{\circ}}\cdot\boldsymbol{W}^{-\mathsf{T}}``
with a diagonal matrix of scalar inverses in the middle. With three terms, the
blocks between two different instants lose their symmetry, while the
instantaneous ones keep it:

```@example alv_aniso_hill
ℂ₂ = TensTI{4}(4.0, 16.0, -1.0, 5.5, 1.0, (0.0, 0.0, 1.0))
ℂ₃ = TensISO{3}(30.0, 2.0)
r₃(t, s) = (1 + 0.5s) / (1 + 0.5s + t - s)
P = hill_kernel(ell, ViscoLaw((t, s) -> r(t, s) * ℂ₁ + r₃(t, s) * ℂ₂ + ℂ₃), times)
block(p, q) = P[(6p - 5):(6p), (6q - 5):(6q)]
asymmetry(M) = norm(M - M') / norm(M)
(asymmetry(block(6, 6)), asymmetry(block(6, 1)))
```

### [Transversely isotropic reference and shape of the same axis](@id th-visco-hill-ti)

When the reference is transversely isotropic about ``\underline{n}`` and the
inclusion is a spheroid, or a circular cylinder, of axis ``\underline{n}``, the
mean over the azimuth is taken in closed form and a single quadrature, over the
polar angle, remains.

Take the direction
``\underline{\xi} = \sin\theta\,\underline{e}_\rho + \cos\theta\,\underline{n}``
and complete ``(\underline{e}_\rho,\underline{n})`` by
``\underline{e}_\varphi = \underline{n}\times\underline{e}_\rho``. The six
symmetric tensors

```math
\begin{aligned}
\boldsymbol{b}_1 &= \underline{n}\otimes\underline{n}, &
\boldsymbol{d}_1 &= \tfrac{1}{\sqrt{2}}\bigl(\underline{e}_\rho\otimes\underline{e}_\rho-\underline{e}_\varphi\otimes\underline{e}_\varphi\bigr), &
\boldsymbol{g}_\rho &= \sqrt{2}\,\underline{n}\stackrel{s}{\otimes}\underline{e}_\rho,
\\
\boldsymbol{b}_2 &= \tfrac{1}{\sqrt{2}}\bigl(\boldsymbol{1}-\underline{n}\otimes\underline{n}\bigr), &
\boldsymbol{d}_2 &= \sqrt{2}\,\underline{e}_\rho\stackrel{s}{\otimes}\underline{e}_\varphi, &
\boldsymbol{g}_\varphi &= \sqrt{2}\,\underline{n}\stackrel{s}{\otimes}\underline{e}_\varphi
\end{aligned}
```

are orthonormal, and a transversely isotropic tensor of kernels reads on them

```math
\mathbb{C} = \sum_{a,b=1}^{2} c_{ab}\,\boldsymbol{b}_a\otimes\boldsymbol{b}_b
+ c_5\,(\boldsymbol{d}_1\otimes\boldsymbol{d}_1+\boldsymbol{d}_2\otimes\boldsymbol{d}_2)
+ c_6\,(\boldsymbol{g}_\rho\otimes\boldsymbol{g}_\rho+\boldsymbol{g}_\varphi\otimes\boldsymbol{g}_\varphi),
```

with six kernels (``c_{12}\neq c_{21}`` when the major symmetry is lost); the
two sums in parentheses do not depend on the choice of
``\underline{e}_\rho``. The strain of a displacement
``\underline{u} = u_\rho\,\underline{e}_\rho+u_\varphi\,\underline{e}_\varphi+u_n\,\underline{n}``
is

```math
\begin{aligned}
\underline{\xi}\stackrel{s}{\otimes}\underline{u}
={}& \cos\theta\,u_n\,\boldsymbol{b}_1
+ \frac{\sin\theta\,u_\rho}{\sqrt{2}}\,(\boldsymbol{b}_2+\boldsymbol{d}_1)
+ \frac{\cos\theta\,u_\rho+\sin\theta\,u_n}{\sqrt{2}}\,\boldsymbol{g}_\rho
\\
&+ \frac{u_\varphi}{\sqrt{2}}\,(\sin\theta\,\boldsymbol{d}_2+\cos\theta\,\boldsymbol{g}_\varphi),
\end{aligned}
```

so that ``(u_\rho,u_n)`` reaches
``(\boldsymbol{b}_1,\boldsymbol{b}_2,\boldsymbol{d}_1,\boldsymbol{g}_\rho)``
only and ``u_\varphi`` reaches ``(\boldsymbol{d}_2,\boldsymbol{g}_\varphi)``
only. The reference does not couple these two families, and the acoustic tensor
splits into a ``2\times 2`` block of kernels and a scalar kernel:

```math
\begin{aligned}
K_{\rho\rho} &= \tfrac12\sin^2\theta\,(c_{22}+c_5)+\tfrac12\cos^2\theta\,c_6, &
K_{\rho n} &= \sin\theta\cos\theta\,\bigl(\tfrac{1}{\sqrt{2}}\,c_{21}+\tfrac12\,c_6\bigr),
\\
K_{nn} &= \cos^2\theta\,c_{11}+\tfrac12\sin^2\theta\,c_6, &
K_{n\rho} &= \sin\theta\cos\theta\,\bigl(\tfrac{1}{\sqrt{2}}\,c_{12}+\tfrac12\,c_6\bigr),
\\
K_{\varphi\varphi} &= \tfrac12\sin^2\theta\,c_5+\tfrac12\cos^2\theta\,c_6 .
\end{aligned}
```

``\boldsymbol{\Gamma}(\underline{\xi})`` has then components
``\Gamma_{\alpha\beta}(\theta)`` on the six tensors that do not depend on the
azimuth ``\varphi`` of ``\underline{e}_\rho``, and none between the two
families. When ``\underline{e}_\rho`` turns about ``\underline{n}``,
``\boldsymbol{b}_1`` and ``\boldsymbol{b}_2`` do not move, the pair
``(\boldsymbol{d}_1,\boldsymbol{d}_2)`` turns by ``2\varphi`` and the pair
``(\boldsymbol{g}_\rho,\boldsymbol{g}_\varphi)`` by ``\varphi``. The weight of
the mean depending on ``\theta`` alone for a shape of axis ``\underline{n}``,
the mean over ``\varphi`` cancels every product of two tensors that turn by
different angles and leaves

```math
\begin{aligned}
\langle\boldsymbol{\Gamma}\rangle_\varphi
={}& \sum_{a,b=1}^{2}\Gamma_{b_a b_b}\,\boldsymbol{b}_a\otimes\boldsymbol{b}_b
+ \frac{\Gamma_{d_1d_1}+\Gamma_{d_2d_2}}{2}\,(\boldsymbol{d}_1\otimes\boldsymbol{d}_1+\boldsymbol{d}_2\otimes\boldsymbol{d}_2)
\\
&+ \frac{\Gamma_{g_\rho g_\rho}+\Gamma_{g_\varphi g_\varphi}}{2}\,(\boldsymbol{g}_\rho\otimes\boldsymbol{g}_\rho+\boldsymbol{g}_\varphi\otimes\boldsymbol{g}_\varphi):
\end{aligned}
```

the Hill kernel is transversely isotropic about ``\underline{n}``, with six
kernels. Each node in ``\theta`` costs one Volterra inverse of ``2n\times 2n``
and one of ``n\times n``, instead of one of ``3n\times 3n`` for each direction
of the half sphere; a circular cylinder of axis ``\underline{n}`` needs the
single direction ``\theta = \pi/2``. At order 2 the acoustic kernel is the
scalar ``\sin^2\theta\,k_t+\cos^2\theta\,k_n`` and the mean of
``\underline{\xi}\otimes\underline{\xi}`` over the azimuth is
``\tfrac12\sin^2\theta\,(\boldsymbol{1}-\underline{n}\otimes\underline{n})+\cos^2\theta\,\underline{n}\otimes\underline{n}``.

The result is stored in the transversely isotropic class of
[§7](@ref th-visco-classes).

## 4. From the inclusion to the inhomogeneity

Replace the polarization by a genuine inhomogeneity: the ellipsoid now has its
own relaxation kernel ``\mathbb{C}^{\mathcal{E}}``, and the medium is loaded by
a remote strain history ``\boldsymbol{E}(t)``. Superposing the remote field and
the response to the fictitious polarization
``(\mathbb{C}^{\mathcal{E}}-\mathbb{C}_0)\stackrel{\circ}{:}\boldsymbol{\varepsilon}``
gives [barthelemyIJSS2016](@cite)

```math
\boldsymbol{\varepsilon}
= \boldsymbol{E}
- \mathbb{P}\stackrel{\circ}{:}(\mathbb{C}^{\mathcal{E}}-\mathbb{C}_0)
  \stackrel{\circ}{:}\boldsymbol{\varepsilon}
\qquad\Longrightarrow\qquad
\boldsymbol{\varepsilon} = \mathbb{A}^{\mathrm{dil}}\stackrel{\circ}{:}\boldsymbol{E},
```

with the **dilute strain concentration kernel**

```math
\mathbb{A}^{\mathrm{dil}}
= \bigl(H\,\mathbb{I}
      + \mathbb{P}\stackrel{\circ}{:}(\mathbb{C}^{\mathcal{E}}-\mathbb{C}_0)\bigr)^{-1^{\circ}} .
```

The strain remains uniform inside ``\mathcal{E}``: it depends on time alone. The
associated **contribution kernel** is

```math
\mathbb{N}
= (\mathbb{C}^{\mathcal{E}}-\mathbb{C}_0)\stackrel{\circ}{:}\mathbb{A}^{\mathrm{dil}}
= \bigl(\mathbb{P}
      + (\mathbb{C}^{\mathcal{E}}-\mathbb{C}_0)^{-1^{\circ}}\bigr)^{-1^{\circ}},
```

the second form following from the identity
``\mathbb{X}\stackrel{\circ}{:}(H\mathbb{I}+\mathbb{Y}\stackrel{\circ}{:}\mathbb{X})^{-1^{\circ}}
= (H\mathbb{I}+\mathbb{X}\stackrel{\circ}{:}\mathbb{Y})^{-1^{\circ}}\stackrel{\circ}{:}\mathbb{X}``, which holds
in any associative algebra and so survives the loss of commutativity.

## 5. Schemes

With concentration kernels in hand, every matrix-based scheme transposes
term by term [barthelemyIJES2019](@cite). Writing ``f_i`` for the volume
fraction of phase ``i``, ``\mathbb{C}_i`` for its relaxation kernel and
``\mathbb{C}_0`` for the reference kernel, the general form is
``\mathbb{C}^{\mathrm{hom}} = \langle\mathbb{C}\stackrel{\circ}{:}\mathbb{A}\rangle``, or equivalently

```math
\mathbb{C}^{\mathrm{hom}}
= \mathbb{C}_0
+ \sum_i f_i\,(\mathbb{C}_i-\mathbb{C}_0)\stackrel{\circ}{:}
  \langle\mathbb{A}\rangle_i ,
```

and the schemes differ only in how ``\langle\mathbb{A}\rangle_i`` is estimated.
Each one is the elastic scheme of the
[chapter on schemes](@ref th-homogenization), with every product a Volterra
product and every inverse a Volterra inverse. With ``\mathbb{N}_i`` and
``\mathbb{A}_i^{\mathrm{dil}}`` the contribution and dilute concentration kernels of
phase ``i``, ``\mathbb{N}_\Sigma = \sum_i f_i\,\mathbb{N}_i``, ``\mathbb{L}_0``
the creep kernel of the matrix and ``H`` the Heaviside kernel, the identity of
the Volterra algebra:

| Scheme | Effective kernel |
| :----- | :--------------- |
| [Voigt, Reuss](@ref th-scheme-bounds) | ``\sum_r f_r\,\mathbb{C}_r`` and ``\bigl(\sum_r f_r\,\mathbb{C}_r^{-1^{\circ}}\bigr)^{-1^{\circ}}`` |
| [Dilute](@ref th-scheme-dilute) | ``\mathbb{C}_0 + \mathbb{N}_\Sigma`` |
| [DiluteDual](@ref th-scheme-dilute) | ``\bigl(\mathbb{L}_0 + \sum_i f_i\,\mathbb{H}_i\bigr)^{-1^{\circ}}``, with ``\mathbb{H}_i = -\,\mathbb{L}_0\stackrel{\circ}{:}\mathbb{N}_i\stackrel{\circ}{:}\mathbb{L}_0`` |
| [Mori–Tanaka](@ref th-scheme-mori-tanaka) | ``\mathbb{C}_0 + \mathbb{N}_\Sigma\stackrel{\circ}{:}\bigl(f_0\,H\,\mathbb{I} + \sum_j f_j\,\mathbb{A}_j^{\mathrm{dil}}\bigr)^{-1^{\circ}}`` |
| [Maxwell](@ref th-scheme-maxwell), [PCW](@ref th-scheme-pcw) | ``\mathbb{C}_0 + \mathbb{N}_\Sigma\stackrel{\circ}{:}\bigl(H\,\mathbb{I} - \mathbb{P}_\Omega\stackrel{\circ}{:}\mathbb{N}_\Sigma\bigr)^{-1^{\circ}}`` |
| [Self-consistent](@ref th-scheme-sc) | ``\bigl(\sum_r f_r\,\mathbb{C}_r\stackrel{\circ}{:}\mathbb{A}_r^{\mathrm{dil}}\bigr)\stackrel{\circ}{:}\bigl(\sum_r f_r\,\mathbb{A}_r^{\mathrm{dil}}\bigr)^{-1^{\circ}}``, the kernels computed in the estimate itself |
| [Asymmetric self-consistent](@ref th-scheme-asc) | ``\mathbb{C}_m + \sum_{i \ne m} f_i\,(\mathbb{C}_i - \mathbb{C}_m)\stackrel{\circ}{:}\mathbb{A}_i^{\mathrm{dil}}``, the kernels computed in the estimate itself |
| [Differential](@ref th-differential-scheme) | the incorporation ODE, integrated on the kernels |

``\mathbb{P}_{\Omega}`` in the Maxwell row is the Hill kernel of the
**distribution shape** ``\Omega``, not of an inclusion. When
``\mathbb{N}_\Sigma`` is invertible the same estimate reads
``\mathbb{C}_0 + \bigl(\mathbb{N}_\Sigma^{-1^{\circ}} - \mathbb{P}_\Omega\bigr)^{-1^{\circ}}``
[barthelemyIJES2019](@cite), by the identity of §4: the far-field argument of the
[elastic derivation](@ref th-scheme-maxwell) carries over unchanged, since
it uses nothing but the linearity of the integral equation. The two
self-consistent schemes and the differential one take the running estimate as
reference: their Hill kernels are those of
[an anisotropic reference](@ref th-visco-hill-aniso) as soon as aligned
inclusions or anisotropic phases take that estimate out of the isotropic class.
The contributions of the cracks ([§8](@ref th-visco-cracks)) and the recurrences
of the layered inclusions are established against an isotropic medium, and
these schemes take them with an isotropic estimate only.

The one new difficulty is bookkeeping: the Volterra products do not commute, so the
order of the factors is prescribed — even in the isotropic case, where every
factor looks scalar. Two kernels commute only on a uniform time grid with
non-aging laws, or when one of them is elastic; an aging law, or a logarithmic
grid, makes the order matter at the percent level. In the Mori–Tanaka row the
inverse stands on the right of ``\sum_i f_i\,\mathbb{N}_i``, because it maps the
average strain to that of the matrix, on which the contributions act. All ten
schemes are implemented by [`homogenize_alv`](@ref), at orders 4 and 2.

## 6. Layered inclusions: the n-layer sphere and the confocal spheroid

The ``n``-layer sphere of [herve1993](@citet) (see
[Layered spheres](@ref th-layered-sphere)) transposes by the same rule. Its elastic
construction propagates a state vector across the shells by a product of
transfer matrices — ``2\times 2`` for the bulk (``Y_0``) harmonic,
``4\times 4`` for the shear (``Y_2``) one — whose entries are rational
expressions in the scalar moduli ``(k_i,\mu_i)`` of each layer and in the
layer radii.

In the ALV setting every scalar modulus becomes its ``n\times n`` trapezoidal
Volterra matrix, every product a matrix product and every reciprocal a Volterra
inverse; the transfer matrices become block matrices of size ``2n\times 2n`` and
``4n\times 4n`` respectively. Both harmonics carry over, together with the
per-layer concentration kernels and the imperfect-interface transfers. The
composite sphere then enters the schemes exactly as in elasticity — through its
volume-averaged concentration kernel, having no Hill tensor of its own.

That the elastic modes of a layer still hold when it ages is what
[Papkovich–Neuber in aging linear viscoelasticity](@ref th-papkovich-neuber-alv)
proves. Of the four ``Y_2`` modes, the two in ``r`` and ``1/r^4`` are gradients
of the harmonic functions ``r^2Y_2`` and ``Y_2/r^3`` and carry no modulus; the two
in ``r^3`` and ``1/r^2`` come from the harmonic vector of the representation and
carry the kernel through the ratio ``\mu^{-1^{\circ}}\circ k``, always taken with the
inverse on the left. With the relations of §5 of that appendix, this ratio is

```math
\mu^{-1^{\circ}}\circ k = \tfrac23\,(H + \nu^R)\circ(H - 2\nu^R)^{-1^{\circ}} ,
```

a function of the single kernel ``\nu^R``: the rational expressions of the
elastic modes in ``k/\mu`` therefore carry over to an aging layer with no
ordering left to choose.

In conduction the temperature of layer ``k`` is
``(A_k\,r + B_k/r^2)\cos\theta`` and, with the flux analog
``\boldsymbol{\sigma}\equiv-\underline{q}``, the radial component is
``\sigma_r = k_k\circ(A_k - 2B_k/r^3)\cos\theta``, the amplitudes ``A_k``, ``B_k`` being
Volterra operators that act on the history of the remote gradient. A jump is the
outer value minus the inner one. A Kapitza interface of resistance ``\rho`` and a
surface-conductive one of conductance ``k^{\mathrm s}`` give, for this
``Y_1`` harmonic,

```math
[\![T]\!] = \rho\,\sigma_r = -\rho\,q_r ,
\qquad
[\![\sigma_r]\!] = \frac{2k^{\mathrm s}}{r^2}\,T ,
```

the minus sign of the Kapitza law being that of the dictionary, and the
amplitudes beyond the interface follow in closed form,

```math
A_b = (3k_b)^{-1^{\circ}}\circ\Bigl(\sigma_r^{+} + \frac{2}{r}\,k_b\circ T^{+}\Bigr),
\qquad
B_b = r^2\,\bigl(T^{+} - r\,A_b\bigr),
```

so that only ``3k_b`` is ever inverted and an impermeable core needs no
inverse. As in elasticity, the concentration of the whole sphere adds to the
material averages ``A_k\circ A_\infty^{-1^{\circ}}`` the temperature jumps
``r_k^2\,[\![T]\!]_k/R^3``, and its flux the surface current
``2k^{\mathrm s}\,T(r_k)\,r_k/R^3`` of the surface-conductive interfaces, the
outer interface counting unless it is left to the matrix.

### [The confocal layered spheroid](@id th-visco-layered-spheroid)

The elastic confocal spheroid of
[The elastic confocal spheroid](@ref th-spheroid-elasticity) is solved with
Papkovich–Neuber potentials, whose aging form is that of
[Papkovich–Neuber in aging linear viscoelasticity](@ref th-papkovich-neuber-alv).
Its layers are isotropic, its interfaces perfect, and its axis is
``\underline{e}_3``.

**How Poisson ratio enters a mode.** With ``2\mu=1``, the displacement of a
mode is ``\underline u=-\underline{\operatorname{grad}}(\varphi+\underline x\cdot\underline\psi)+4(1-\nu)\,\underline\psi``,
affine in ``\nu``, and its stress
``\boldsymbol\sigma=\boldsymbol\varepsilon+\frac{\nu}{1-2\nu}\,(\operatorname{tr}\boldsymbol\varepsilon)\,\boldsymbol 1``,
so that ``(1-2\nu)\,\boldsymbol\sigma`` is a polynomial of degree two in
``\nu``. The symbolic operators of TensND show it on harmonic potentials, here
``\varphi=x^2-y^2`` and ``\underline\psi=xyz\,\underline e_3``: the stress is
in equilibrium for every ``\nu``, and the degrees in ``\nu`` of the
displacement and of ``(1-2\nu)\,\boldsymbol\sigma`` are one and two.

```@example alv_spheroid_symbolic
using TensND, SymPyPythonCall, LinearAlgebra

Cart = coorsys_cartesian()
x, y, z = coordinates(Cart)
ν = symbols("ν", real = true)
φ, ψ = x^2 - y^2, Tens([zero(x), zero(x), x * y * z])        # harmonic potentials
u = -grad(φ + position_vector(Cart) ⋅ ψ, Cart) + 4 * (1 - ν) * ψ
ε = symgrad(u, Cart)
σ = ε + ν / (1 - 2ν) * tr(ε) * tens_Id2(3, Sym)
degree_in_ν(e) = sympy.degree(sympy.expand(e), ν)
(all(iszero, components(tsimplify(divergence(σ, Cart)))), maximum(degree_in_ν, components(u)),
    maximum(degree_in_ν, components(tsimplify((1 - 2ν) * σ))))
```

**The aging form.** In a layer of kernels ``k`` and ``\mu``, the stress is
``\boldsymbol\sigma=2\mu\circ\boldsymbol\varepsilon+\lambda\circ(\operatorname{tr}\boldsymbol\varepsilon)\,\boldsymbol 1``,
``\lambda=k-\frac23\mu``. With the Poisson kernel of the appendix,
``(2\mu)^{-1^{\circ}}=(H+\nu^R)\circ J_E`` and
``3k=J_E^{-1^{\circ}}\circ(H-2\nu^R)^{-1^{\circ}}``, so that
``(2\mu)^{-1^{\circ}}\circ k=\frac13\,(H+\nu^R)\circ(H-2\nu^R)^{-1^{\circ}}`` and

```math
(2\mu)^{-1^{\circ}}\circ\lambda
=\tfrac13\,\bigl[(H+\nu^R)-(H-2\nu^R)\bigr]\circ(H-2\nu^R)^{-1^{\circ}}
=\nu^R\circ(H-2\nu^R)^{-1^{\circ}} ,
```

a function of ``\nu^R`` alone. Writing the displacement of a mode with the
history ``a`` of its amplitude, the elastic expressions carry over with
``\nu^R`` in place of ``\nu``:

```math
\underline u=\mathsf U(\nu^R)\circ a,
\qquad
\boldsymbol\sigma\cdot\underline e_q=2\mu\circ(H-2\nu^R)^{-1^{\circ}}\circ\mathsf Q(\nu^R)\circ a ,
```

``\mathsf U`` affine and ``\mathsf Q`` quadratic, the functions of ``\nu^R``
commuting with one another inside the layer, and ``2\mu`` standing on the left.

**The matching system.** The elastic solver writes, at each interface, the
continuity of the displacement and of the traction, projected on Legendre
polynomials. Its blocks, computed with ``2\mu=1`` at three values of ``\nu``,
give the coefficients of ``\mathsf U`` and ``\mathsf Q`` exactly. Each
coefficient then multiplies an ``n\times n`` Volterra matrix of the layer, a
power of ``\nu^R`` on the displacement rows and the same premultiplied by
``2\mu\circ(H-2\nu^R)^{-1^{\circ}}`` on the traction rows. The remote field,
whose elastic amplitudes with ``2\mu_0=1`` are ``R(\nu_0)/(1-2\nu_0)`` with
``R`` a polynomial, becomes ``(H-2\nu_0^R)^{-1^{\circ}}\circ R(\nu_0^R)``. The
system is lower triangular in time: it is solved by forward substitution, one
least-squares solve of the size of the elastic system per instant, with the
columns of the elastic solver. The mean strain of a layer is a surface moment
of the displacement, affine in ``\nu``, and is evaluated in the same way; the
six elementary loadings give the ``6n\times 6n`` concentration kernel of each
layer and of the whole spheroid, and its stiffness contribution is
``\sum_kf_k\,(\mathbb C_k-\mathbb C_0)\circ\mathbb A_k``.

**What checks it.** Constant kernels return the elastic spheroid at every
instant; one aging layer returns the Eshelby approach of §2 and §3 for a
homogeneous spheroid, prolate or oblate, to rounding; a coating equal to the
matrix leaves its core with the dilute concentration of its own shape; and the
derivatives by dual numbers agree with those of the Eshelby approach. The syntax
is in [Viscoelastic homogenization](@ref man-viscoelasticity).

## [7. Symmetry classes and structured storage](@id th-visco-classes)

ALV operators inherit the symmetry classes of their elastic counterparts, and
those classes are **closed** under Volterra product and inverse. That closure is
what makes compact storage possible:

| Class | Stored components | Full ``6n\times 6n`` | Storage cost | Closure operation |
|:------|:------------------|:---------------------|:-------------|:------------------|
| ISO | ``(\alpha,\beta)`` | ``36n^2`` | **``2n^2``** (18×) | scalar Volterra products / inverses |
| TI | ``(\ell_1,\dots,\ell_6)`` | ``36n^2`` | **``6n^2``** (6×) | ``(2n\times 2n)`` block-Volterra + 2 scalars |
| ORTHO | ``(o_1,\dots,o_{12})`` | ``36n^2`` | **``12n^2``** (3×) | ``(3n\times 3n)`` block-Volterra + 3 scalars |
| Generic | full ``6n\times 6n`` | ``36n^2`` | ``36n^2`` | ``(6n\times 6n)`` block-LU |

with ISO ⊂ TI ⊂ ORTHO ⊂ generic. Each class, in one frame, is a direct sum of
small matrix algebras (the blocks of TensND `symmetry_blocks`): a Volterra
operator of the class is one matrix over the instants for each block, and its
products and inverses are those of these matrices.
[`VolterraOperator`](@ref) stores an operator so, for any axis or frame, as an
`AbstractMatrix` that flows through generic Julia matrix code; its use is shown
in [Aging viscoelastic operators and histories](@ref man-volterra-operators).

## [8. Cracks](@id th-visco-cracks)

A crack is the flat limit of an ellipsoidal void, and in elasticity it enters the
schemes through its crack opening displacement (COD) tensor ``\boldsymbol{B}`` and
its compliance contribution
``\mathbb{H} = \kappa\,\underline{n}\stackrel{s}{\otimes}\boldsymbol{B}\stackrel{s}{\otimes}\underline{n}``,
``\kappa = 3/4`` for an ellipse and ``2/\pi`` for a ribbon
([From B to the compliance H](@ref th-cod-compliance)); a family of density
``\varepsilon`` adds ``\tfrac{4\pi}{3}\varepsilon\,\mathbb{H}`` (ellipse,
``\varepsilon = N\,a\,b^{2}``, [why](@ref th-cod-density)) or
``\pi\,\varepsilon\,\mathbb{H}`` (ribbon, ``\varepsilon = N\,b^{2}`` per unit area)
to the compliance of the matrix. This section transposes these objects to an
isotropic ALV matrix, ``\mathbb{C} = \alpha\,\mathbb{J} + \beta\,\mathbb{K}``
with ``(\alpha, \beta) = (3k, 2\mu)`` as in §3.

### The opening of an elliptic crack

In an isotropic elastic matrix ``\boldsymbol{B}`` is diagonal in the frame of
the crack, ``\underline{\ell}`` along the semi-axis ``a``, ``\underline{m}``
along ``b \le a`` and ``\underline{n}`` the normal, and each component is a
rational function of ``\alpha`` and ``\beta`` with the complete elliptic
integrals ``\mathcal{C}``, ``\mathcal{S}``, ``\mathcal{E}`` of ``\eta = b/a``
as coefficients ([the isotropic matrix](@ref th-cod-iso-derivation)). In ALV
every quotient becomes a Volterra inverse, and since ``\alpha`` and ``\beta``
no longer commute for an aging matrix, the order of the factors has to be
fixed. It is the order of the flat limit of a void ellipsoid, whose Hill kernel
combines ``J_{\mathrm{long}}`` and ``J_{\mathrm{shear}}`` alone (§3):

```math
\begin{aligned}
\widetilde{B}_{\ell} &= \tfrac{8}{3}\,\widetilde{L}_{\ell}^{-1^{\circ}}\circ(\alpha + 2\beta)\circ\beta^{-1^{\circ}},\\
\widetilde{B}_{m} &= \tfrac{8}{3}\,\widetilde{L}_{m}^{-1^{\circ}}\circ(\alpha + 2\beta)\circ\beta^{-1^{\circ}},\\
\widetilde{B}_{n} &= \tfrac{8}{3\,\mathcal{E}}\,(2\alpha + \beta)^{-1^{\circ}}\circ(\alpha + 2\beta)\circ\beta^{-1^{\circ}},
\end{aligned}
```

```math
\widetilde{L}_{\ell} = \mathcal{C}\,(\alpha + 2\beta) + \eta^{2}\mathcal{S}\,(2\alpha + \beta),
\qquad
\widetilde{L}_{m} = \eta^{2}\mathcal{S}\,(\alpha + 2\beta) + \mathcal{C}\,(2\alpha + \beta).
```

With the factor ``\alpha + 2\beta`` between the two inverses, each kernel is in
fact a sum of two inverses. Since ``\alpha + 2\beta`` is a combination with
scalar coefficients of ``\widetilde{L}_{\ell}`` and ``\beta``,
``\alpha + 2\beta = a_{\ell}\,\widetilde{L}_{\ell} + b_{\ell}\,\beta`` with
``a_{\ell} = 1/(\mathcal{C} + 2\eta^{2}\mathcal{S})`` and
``b_{\ell} = 3\eta^{2}\mathcal{S}/(\mathcal{C} + 2\eta^{2}\mathcal{S})``, and likewise for
``\widetilde{L}_{m}`` and for ``2\alpha + \beta``,

```math
\begin{aligned}
\widetilde{B}_{\ell} &= \tfrac{8}{3}\,\bigl(a_{\ell}\,\beta^{-1^{\circ}} + b_{\ell}\,\widetilde{L}_{\ell}^{-1^{\circ}}\bigr),\\
a_{\ell} &= \frac{1}{\mathcal{C} + 2\eta^{2}\mathcal{S}}, \quad b_{\ell} = \frac{3\eta^{2}\mathcal{S}}{\mathcal{C} + 2\eta^{2}\mathcal{S}},\\
\widetilde{B}_{m} &= \tfrac{8}{3}\,\bigl(a_{m}\,\beta^{-1^{\circ}} + b_{m}\,\widetilde{L}_{m}^{-1^{\circ}}\bigr),\\
a_{m} &= \frac{1}{2\mathcal{C} + \eta^{2}\mathcal{S}}, \quad b_{m} = \frac{3\,\mathcal{C}}{2\mathcal{C} + \eta^{2}\mathcal{S}},\\
\widetilde{B}_{n} &= \tfrac{8}{3\,\mathcal{E}}\,\bigl(\tfrac12\,\beta^{-1^{\circ}} + \tfrac32\,(2\alpha + \beta)^{-1^{\circ}}\bigr).
\end{aligned}
```

The kernels therefore do not depend on the order of the two outer factors,
``\widetilde{L}_{\ell}^{-1^{\circ}}\circ(\alpha + 2\beta)\circ\beta^{-1^{\circ}} = \beta^{-1^{\circ}}\circ(\alpha + 2\beta)\circ\widetilde{L}_{\ell}^{-1^{\circ}}``;
what the flat limit of the void ellipsoid prescribes is that ``\alpha + 2\beta``
stands between them, an order such as
``(\alpha + 2\beta)\circ\widetilde{L}_{\ell}^{-1^{\circ}}\circ\beta^{-1^{\circ}}`` giving another
kernel for an aging matrix.

Under a constant (Heaviside) kernel each line is the elastic closed form. The
compliance ``\widetilde{\mathbb{H}}`` is assembled from the three scalar
kernels and stored in the class of the crack: transversely isotropic about
``\underline{n}`` for a penny (``\widetilde{B}_{\ell} = \widetilde{B}_{m}``),
orthotropic in the frame of the crack otherwise ([§7](@ref th-visco-classes)).
[`cod_kernel_alv`](@ref) returns the three kernels and
[`inverse_property_contribution_alv`](@ref) the compliance.

### The ribbon

A ribbon is unbounded along ``\underline{\ell}`` and has the half-width ``b``
along ``\underline{m}``. Its elastic COD,
``B_{\ell\ell} = \pi/(2\mu)`` and ``B_{mm} = B_{nn} = \pi(1-\nu)/(2\mu)``, reads,
with ``1-\nu = (\alpha+2\beta)/(2\alpha+\beta)`` and in the same order of the
factors,

```math
\begin{aligned}
\widetilde{B}_{\ell} &= \pi\,\beta^{-1^{\circ}},\\
\widetilde{B}_{m} = \widetilde{B}_{n} &= \pi\,(2\alpha + \beta)^{-1^{\circ}}\circ(\alpha + 2\beta)\circ\beta^{-1^{\circ}}\\
&= \pi\,\bigl(\tfrac12\,\beta^{-1^{\circ}} + \tfrac32\,(2\alpha + \beta)^{-1^{\circ}}\bigr).
\end{aligned}
```

For an aging matrix, whose kernels ``\alpha`` and ``\beta`` do not commute, the
kernel that the package computes and the sum of inverses coincide:

```@example alv_crack_inverses
using MeanFieldHomogenization, TensND

aging = ViscoLaw((t, t′) -> TensISO{3}(3 * (10.0 + 5t′) * (1 + exp(-(t - t′))) / 2,
    2 * (4.0 + t′) * (1 + exp(-(t - t′) / 2)) / 2))
times = collect(range(0.0, 2.0; length = 6))
α, β = iso_params_from_blocks(trapezoidal_matrix(aging, times))   # 3k and 2μ
J(M) = volterra_inverse(M; block_size = 1)
B = cod_kernel_alv(RibbonCrack(1.0), aging, times)
(commute = α * β ≈ β * α, sum_of_inverses = B.B_m ≈ π .* (J(β) ./ 2 .+ 3 .* J(2α .+ β) ./ 2))
```

It is the limit ``\eta \to 0`` of the elliptic kernels times ``3\pi/8``: as
``\eta \to 0``, ``\mathcal{C} \to 1``, ``\mathcal{E} \to 1`` and
``\eta^{2}\mathcal{S} \to 0``, so that ``\widetilde{L}_{\ell} \to \alpha + 2\beta``
and ``\widetilde{L}_{m} \to 2\alpha + \beta``, and the factor ``3\pi/8`` is the
ratio of the density factors and of the coefficients ``\kappa``. The
compliance of a ribbon is orthotropic in its frame.

### Interfaces

A crack whose faces are held by springs of normal and tangential stiffness
kernels ``\widetilde{k}_n``, ``\widetilde{k}_t`` opens less. The package adds, in each
direction, the compliance of the springs to that of the traction-free crack, as if
the springs saw the average opening; in the Volterra algebra

```math
\widetilde{B}^{\mathrm{int}} = \bigl(\widetilde{B}^{-1^{\circ}} + b\,\widetilde{k}\bigr)^{-1^{\circ}}
= \widetilde{B}\circ\bigl(H + b\,\widetilde{k}\circ\widetilde{B}\bigr)^{-1^{\circ}},
```

``\widetilde{k}_n`` on ``\widetilde{B}_{n}``, ``\widetilde{k}_t`` on
``\widetilde{B}_{\ell}`` and ``\widetilde{B}_{m}``, with ``b`` the half-width
[barthelemyIJES2019](@cite). Rigid springs close the crack, soft ones leave it
traction-free.

!!! warning "An approximation, not a solution of the spring problem"
    This correction is exact in its two limits, traction-free springs and rigid
    ones, and it is the elastic correction of the package under constant kernels.
    It is not derived from the integral equation of a crack with spring-like
    faces, whose opening is not uniform: it is an approximation, and no published
    source is known to the package for it. The same holds for the Kapitza-like
    interface of insulating cracks below.

### Insulating cracks in conduction

In an isotropic conductor of conductivity kernel
``\widetilde{\boldsymbol{K}}_0 = \widetilde{k}_0\,\boldsymbol{1}``, an insulating crack
opens a temperature jump driven by the normal flux alone, so its COD is a scalar
``b`` ([Thermal cracks](@ref th-thermal-cracks)): ``b = 4/(3\,\mathcal{E}\,k_0)``
for an ellipse and ``\pi/(2k_0)`` for a ribbon. There is a single kernel, so no
order to fix:

```math
\widetilde{b} = \frac{4}{3\,\mathcal{E}}\,\widetilde{k}_0^{-1^{\circ}}\ \ (\text{ellipse}),
\qquad
\widetilde{b} = \frac{\pi}{2}\,\widetilde{k}_0^{-1^{\circ}}\ \ (\text{ribbon}),
\qquad
\widetilde{\boldsymbol{R}} = \kappa\,\widetilde{b}\;\underline{n}\otimes\underline{n},
```

the resistivity contribution ``\widetilde{\boldsymbol{R}}`` being transversely
isotropic about ``\underline{n}``, whatever the aspect ratio. A Kapitza-like
interface of conductance kernel ``\widetilde{\alpha}`` corrects ``\widetilde{b}``
as the springs correct ``\widetilde{B}``.

### Cracks in the schemes

A crack family has no volume. The bounds pass it over; the dilute schemes add
its contribution, ``\tfrac{4\pi}{3}\varepsilon\,\widetilde{\mathbb{H}}`` to the
compliance or ``-\tfrac{4\pi}{3}\varepsilon\,\mathbb{C}_0\stackrel{\circ}{:}\widetilde{\mathbb{H}}\stackrel{\circ}{:}\mathbb{C}_0``
to the stiffness, and so do Maxwell and Ponte Castañeda–Willis, as one more
contribution in ``\mathbb{N}_\Sigma``. Mori–Tanaka and the self-consistent
scheme take the form
``\bigl(\sum_r f_r\,\mathbb{C}_r\stackrel{\circ}{:}\mathbb{A}_r^{\mathrm{dil}}\bigr)\stackrel{\circ}{:}\bigl(\sum_r f_r\,\mathbb{A}_r^{\mathrm{dil}}\bigr)^{-1^{\circ}}``
of Echoes (for Mori–Tanaka the matrix counts among the phases, with the dilute
kernel ``H\,\mathbb{I}``), in which
the crack also enters the average strain: with
``\Delta\widetilde{\mathbb{H}} = \tfrac{4\pi}{3}\varepsilon\,\widetilde{\mathbb{H}}`` evaluated
in the reference ``\mathbb{C}_r`` (the matrix for Mori–Tanaka, the estimate for
the self-consistent scheme), the denominator of the table of §5 gains the term
``\Delta\widetilde{\mathbb{H}}\stackrel{\circ}{:}\mathbb{C}_r``, a phase of weight one whose
stress vanishes. The differential scheme integrates the contribution of the
family against the running medium, its density being diluted by the solid
increments as in elasticity. A crack family is transversely isotropic about its
normal: in the schemes whose reference is the running estimate, only an
isotropic orientation average keeps that estimate isotropic, as their Hill
kernels require.

### What checks these formulas

| Reference | What it checks |
| :-------- | :------------- |
| constant kernels | every kernel, compliance, resistivity and scheme against its elastic counterpart, at every instant |
| void ellipsoids ``(a, b, \omega b)`` and elliptic cylinders ``(b, \omega b)`` of flatness ``\omega\to 0`` | the closed forms, the order of the factors and the rotations, in an aging matrix: the error falls by ten at each decade of ``\omega`` |
| ``\eta \to 0`` | the ribbon against ``3\pi/8`` times the ellipse, in an aging matrix |
| Echoes | tilted elliptic cracks with the dilute, Mori–Tanaka and self-consistent schemes in aging matrices (`scripts/bench_echoes/alv_harness`) |

## [9. Solving the self-consistent equation](@id th-visco-sc-solve)

The self-consistent estimate is the fixed point
``\widetilde{\mathbb{C}} = \mathcal{F}(\widetilde{\mathbb{C}})`` of the map of the
table of §5, every concentration being computed in the estimate itself. The map
is **causal**: the estimate at the instant ``t_i`` depends on the estimate at
the instants ``t_j \le t_i`` only, since every product and inverse of the
Volterra algebra is lower triangular. Two solvers use this.

**Picard iteration**, the default, iterates
``\widetilde{\mathbb{C}} \leftarrow \mathcal{F}(\widetilde{\mathbb{C}})`` from the matrix
kernel until two iterates differ by less than the tolerance, optionally with a
relaxation (`damping`).

**Newton's method** marches through the instants. With the rows
``1, \dots, i-1`` of the estimate known, the row ``i`` solves a small system:
``2i`` unknowns in elasticity, the row ``i`` of the bulk and shear kernels
``\alpha`` and ``\beta`` of the isotropic estimate, and ``i`` in conduction. Each
system is solved by Newton's method, its Jacobian by automatic differentiation,
with a backtracking line search and a Picard step when the search fails.

The self-consistent equation may have several roots. Beyond the percolation of a
stiff phase, for instance, the equation of spheres has a second root of
negative stiffness; started from the matrix, Newton's method may reach it,
where the Picard iteration reaches the physical one. The march therefore starts
from the Picard estimate, loosely converged, and refines it; a root with a
negative instantaneous modulus is refused. In the elastic limit both solvers
give the elastic self-consistent estimate at every instant, which, for spheres
in conduction, is the root of [bruggeman1935](@citet),
``\sum_r f_r\,(k_r - k)/(k_r + 2k) = 0``.

`SelfConsistent(algorithm = NewtonDefault())` selects Newton's method in
[`homogenize_alv`](@ref), at both orders; the elastic solvers are described in
[Iterative solvers](@ref man-schemes-iterative).

## [10. Plane strain and plane stress](@id th-visco-plane-states)

A cell of the plane takes the relaxation kernel of the plane. For an isotropic
aging material, the relaxation kernel of space is written with two scalar
kernels ``\lambda`` and ``\mu``,

```math
\boldsymbol{\sigma}=\lambda\circ(\mathrm{tr}\,\boldsymbol{\varepsilon})\,\boldsymbol{1}+2\mu\circ\boldsymbol{\varepsilon},
\qquad
\mathbb{C}=(3\lambda+2\mu)\,\mathbb{J}+2\mu\,\mathbb{K} ,
```

```@raw html
<div class="index-form">
```

```math
\sigma_{ij}=\lambda\circ\varepsilon_{kk}\,\delta_{ij}+2\mu\circ\varepsilon_{ij}
```

```@raw html
</div>
```

and the indices ``\alpha,\beta,\gamma`` run over the plane ``(1,2)``.

**Plane strain**, ``\varepsilon_{i3}=0`` at every instant. The in-plane
stresses keep the same kernels,
``\sigma_{\alpha\beta}=\lambda\circ\varepsilon_{\gamma\gamma}\,\delta_{\alpha\beta}+2\mu\circ\varepsilon_{\alpha\beta}``,
that is the kernel of the plane
``2(\lambda+\mu)\,\mathbb{J}_2+2\mu\,\mathbb{K}_2``, with
``\mathbb{J}_2=\boldsymbol{1}_2\otimes\boldsymbol{1}_2/2``: the in-plane block of
``\mathbb{C}``, kernel by kernel.

**Plane stress**, ``\sigma_{i3}=0`` at every instant. The shear components give
``2\mu\circ\varepsilon_{\alpha3}=0``, hence ``\varepsilon_{\alpha3}=0`` since
``\mu`` has a Volterra inverse. The normal one gives

```math
\sigma_{33}=\lambda\circ\varepsilon_{\gamma\gamma}+(\lambda+2\mu)\circ\varepsilon_{33}=0
\quad\Longrightarrow\quad
\varepsilon_{33}=-(\lambda+2\mu)^{-1^{\circ}}\circ\lambda\circ\varepsilon_{\gamma\gamma} ,
```

the inverse being applied on the left, where ``\lambda+2\mu`` stands. Carried
into ``\sigma_{\alpha\beta}=\lambda\circ(\varepsilon_{\gamma\gamma}+\varepsilon_{33})\,\delta_{\alpha\beta}+2\mu\circ\varepsilon_{\alpha\beta}``,

```math
\sigma_{\alpha\beta}=\lambda^{*}\circ\varepsilon_{\gamma\gamma}\,\delta_{\alpha\beta}+2\mu\circ\varepsilon_{\alpha\beta},
\qquad
\lambda^{*}=\lambda-\lambda\circ(\lambda+2\mu)^{-1^{\circ}}\circ\lambda ,
```

the kernel of the plane ``2(\lambda^{*}+\mu)\,\mathbb{J}_2+2\mu\,\mathbb{K}_2``:
plane stress keeps ``\mu`` and replaces ``\lambda`` by ``\lambda^{*}``.

**The order of the factors.** No step above has exchanged two kernels. Since
``\lambda = \lambda\circ(\lambda+2\mu)^{-1^{\circ}}\circ(\lambda+2\mu)`` in the
Volterra algebra, which is associative, ``\lambda^{*}`` is also, without any
commutation,
``\lambda^{*}=\lambda\circ(\lambda+2\mu)^{-1^{\circ}}\circ\bigl((\lambda+2\mu)-\lambda\bigr)=\lambda\circ(\lambda+2\mu)^{-1^{\circ}}\circ2\mu``.
Exchanging the two outer factors, ``2\mu\circ(\lambda+2\mu)^{-1^{\circ}}\circ\lambda``,
needs the kernels to commute, as non-aging kernels do; the Laplace–Carson
transform of either form is then the elastic ``2\lambda\mu/(\lambda+2\mu)`` of the
transformed moduli: the correspondence principle. For an aging material the
kernels do not commute, the order written above must be kept, and
``\lambda^{*}`` is not the elastic formula applied to ``\lambda(t,t')`` and
``\mu(t,t')`` at each pair of instants. For constant moduli,
``\lambda\circ\mu=\lambda\mu\,H``, and ``\lambda^{*}`` is the elastic
``2\lambda\mu/(\lambda+2\mu)``.

On the grid of instants every kernel is a lower-triangular matrix and the
Volterra product and inverse are those of these matrices
([section 1](@ref th-visco-behavior)), so that ``\lambda^{*}`` is computed as
``\Lambda-\Lambda\,(\Lambda+2M)^{-1}\,\Lambda``. [`plane_strain_stiffness`](@ref MeanFieldHomogenization.Viscoelasticity.plane_strain_stiffness)
and [`plane_stress_stiffness`](@ref MeanFieldHomogenization.Viscoelasticity.plane_stress_stiffness) return the two operators of the plane; the
[manual](@ref man-visco-plane) builds a cell with them.

## Where to go next

The theory closes with its appendices, starting with
[The finite Eshelby cell](@ref th-corrected-cell), the numerical device behind
the finite-element inclusions; the last one,
[Papkovich–Neuber in aging linear viscoelasticity](@ref th-papkovich-neuber-alv),
writes the displacement of an aging solid of this page with harmonic potentials. The laminate of
[Periodic multilayer — the laminate cell](@ref th-laminate) is transposed to
aging viscoelasticity in its §10, by the substitution of this page. The schemes
of §5 are compared on one composite
in the tutorial [Aging viscoelastic schemes side by side](@ref tut-alv-schemes),
and the manual page [Viscoelastic homogenization](@ref man-viscoelasticity)
gives the syntax of [`homogenize_alv`](@ref).


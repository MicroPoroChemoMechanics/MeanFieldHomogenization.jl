# [Papkovich–Neuber in aging linear viscoelasticity](@id th-papkovich-neuber-alv)

!!! info "Before this page"
    [Aging linear Volterra behavior](@ref th-viscoelasticity), §1, for the
    Volterra product ``\circ``, its identity ``H`` and its inverse, and the
    elastic representation of
    [The elastic confocal spheroid](@ref th-spheroid-elasticity).

In elasticity, the displacement of a body without body force can be written
with harmonic potentials: a vector and a scalar, from which the displacement
follows by derivatives and multiplications. This is the representation of
Papkovich (1932) and [neuber1934](@citet), on which the
[elastic confocal spheroid](@ref th-spheroid-elasticity) rests. This page shows
that the same representation holds for an isotropic **aging** linear
viscoelastic solid, the constants becoming Volterra kernels, and identifies the
kernel that replaces ``4(1-\nu)``. Nothing in the derivation requires the
kernels to commute: every product below is written in the order in which it
arises.

## 1. The Navier equation in Volterra form

The solid is isotropic, with the relaxation kernels ``\lambda(t,t')`` and
``\mu(t,t')`` of Lamé, which may depend on both instants (aging). Without body
force, equilibrium and the constitutive law read

```math
\underline{\operatorname{div}}\,\boldsymbol\sigma = \underline 0,
\qquad
\boldsymbol\sigma = \lambda\circ\operatorname{tr}\boldsymbol\varepsilon\,\boldsymbol 1
  + 2\mu\circ\boldsymbol\varepsilon
  = \lambda\circ\operatorname{div}\underline u\,\boldsymbol 1
  + \mu\circ\big(\underline{\operatorname{grad}}\,\underline u + (\underline{\operatorname{grad}}\,\underline u)^{\!T}\big) .
```

The kernels do not depend on the position, so that a spatial derivative passes
through a Volterra product: ``\operatorname{div}(\lambda\circ X) = \lambda\circ\operatorname{div}X``,
and likewise for ``\underline{\operatorname{grad}}`` and ``\Delta``. With
``\operatorname{div}\big((\underline{\operatorname{grad}}\,\underline u)^{\!T}\big) = \underline{\operatorname{grad}}\operatorname{div}\underline u``
and ``\operatorname{div}(\underline{\operatorname{grad}}\,\underline u) = \Delta\underline u``,
the equilibrium becomes the Navier equation

```math
(\lambda + \mu)\circ\underline{\operatorname{grad}}\operatorname{div}\underline u
  + \mu\circ\Delta\underline u = \underline 0 .
```

## 2. A first harmonic vector

Let ``f`` be a scalar field solving the Poisson problem

```math
\mu\circ\Delta f = (\lambda + \mu)\circ\operatorname{div}\underline u ,
\qquad\text{that is}\qquad
\Delta f = \mu^{-1^{\circ}}\circ(\lambda + \mu)\circ\operatorname{div}\underline u ,
```

with any data on the boundary (``f = 0``, say): it exists and is unique. Its
gradient carries the first term of the Navier equation,
``(\lambda+\mu)\circ\underline{\operatorname{grad}}\operatorname{div}\underline u = \mu\circ\Delta\,\underline{\operatorname{grad}}\,f``,
so that the equation becomes ``\mu\circ\Delta(\underline{\operatorname{grad}}\,f + \underline u) = \underline 0``
and, ``\mu`` being invertible,
``\Delta(\underline{\operatorname{grad}}\,f + \underline u) = \underline 0``. The vector
``\underline u + \underline{\operatorname{grad}}\,f`` is harmonic. It is written
``\alpha\circ\underline\psi``, with ``\underline\psi`` a harmonic vector and
``\alpha`` an invertible kernel left free for now:

```math
\underline u = -\underline{\operatorname{grad}}\,f + \alpha\circ\underline\psi ,
\qquad \Delta\underline\psi = \underline 0 .
```

## 3. The choice of the kernel

The divergence of this displacement must agree with the definition of ``f``.
On the one hand ``\operatorname{div}\underline u = (\lambda+\mu)^{-1^{\circ}}\circ\mu\circ\Delta f``
(the definition of ``f``, inverted on the left); on the other hand
``\operatorname{div}\underline u = -\Delta f + \alpha\circ\operatorname{div}\underline\psi``.
For a harmonic ``\underline\psi``, the identity
``\Delta(\underline x\cdot\underline\psi) = 2\operatorname{div}\underline\psi + \underline x\cdot\Delta\underline\psi``
gives ``\operatorname{div}\underline\psi = \tfrac12\Delta(\underline x\cdot\underline\psi)``. Equating the
two divergences,

```math
\big[(\lambda+\mu)^{-1^{\circ}}\circ\mu + H\big]\circ\Delta f
  = \tfrac12\,\alpha\circ\Delta(\underline x\cdot\underline\psi) .
```

The bracket is ``(\lambda+\mu)^{-1^{\circ}}\circ\mu + (\lambda+\mu)^{-1^{\circ}}\circ(\lambda+\mu) = (\lambda+\mu)^{-1^{\circ}}\circ(\lambda + 2\mu)``,
the identity ``H`` being written ``(\lambda+\mu)^{-1^{\circ}}\circ(\lambda+\mu)``
on the same side as the other term. The kernel is chosen so that the two sides
carry the same kernel:

```math
\alpha = 2\,(\lambda+\mu)^{-1^{\circ}}\circ(\lambda + 2\mu) .
```

The equality then reads ``\tfrac12\alpha\circ\Delta(f - \underline x\cdot\underline\psi) = 0``,
and, ``\alpha`` being invertible, ``f - \underline x\cdot\underline\psi`` is a
harmonic scalar ``\varphi``.

## 4. The representation

With ``f = \underline x\cdot\underline\psi + \varphi`` and
``\underline{\operatorname{grad}}(\underline x\cdot\underline\psi) = \underline\psi + \underline x\cdot\underline{\operatorname{grad}}\,\underline\psi``
(``(\underline{\operatorname{grad}}\,\underline\psi)_{ij} = \partial_j\psi_i``), the displacement takes two
equivalent forms,

```math
\begin{aligned}
\underline u &= -\underline{\operatorname{grad}}(\varphi + \underline x\cdot\underline\psi)
  + 2\,(\lambda+\mu)^{-1^{\circ}}\circ(\lambda+2\mu)\circ\underline\psi ,\\
\underline u &= -\underline{\operatorname{grad}}\,\varphi - \underline x\cdot\underline{\operatorname{grad}}\,\underline\psi
+ (\lambda+\mu)^{-1^{\circ}}\circ(\lambda+3\mu)\circ\underline\psi ,
\end{aligned}
```

with ``\Delta\varphi = 0`` and ``\Delta\underline\psi = \underline 0``; the second follows from the
first since ``2(\lambda+\mu)^{-1^{\circ}}\circ(\lambda+2\mu) - H = (\lambda+\mu)^{-1^{\circ}}\circ(\lambda+3\mu)``.
The position ``\underline x`` does not depend on time and multiplies the
potentials as in elasticity: ``\underline x\cdot\underline{\operatorname{grad}}\,\underline\psi`` is an ordinary
contraction.

## 5. The kernel with a Poisson kernel

In elasticity the factor is ``4(1-\nu)``. Its viscoelastic counterpart appears
when the creep kernel is written with the uniaxial creep function ``J_E`` and a
Poisson kernel ``\nu^R``. With the projectors ``\mathbb J`` and ``\mathbb K``
of [Isotropic tensors](@extref TensND th-isotropic), let

```math
\mathbb S = \big[(H - 2\nu^R)\,\mathbb J + (H + \nu^R)\,\mathbb K\big]\circ J_E ,
```

which reduces to ``J_E(t,t')\,[(1 - 2\nu)\,\mathbb J + (1 + \nu)\,\mathbb K]`` for a constant
Poisson ratio. A creep kernel measured as
``J_E(t,t')\,[(1-2\nu^\ell(t,t'))\,\mathbb J + (1+\nu^\ell(t,t'))\,\mathbb K]``, with a
Poisson function ``\nu^\ell`` multiplying ``J_E`` pointwise, has this form with
``\nu^R`` defined by ``\nu^\ell J_E = \nu^R\circ J_E``, that is
``\nu^R = (\nu^\ell J_E)\circ J_E^{-1^{\circ}}``. Every isotropic creep kernel
``\mathbb S = (3k)^{-1^{\circ}}\mathbb J + (2\mu)^{-1^{\circ}}\mathbb K`` has this form, with

```math
J_E = \tfrac13\big[(3k)^{-1^{\circ}} + 2\,(2\mu)^{-1^{\circ}}\big] ,
\qquad
\nu^R = (2\mu)^{-1^{\circ}}\circ J_E^{-1^{\circ}} - H ,
```

as the ``\mathbb J`` and ``\mathbb K`` parts of the expression above confirm:
``(H+\nu^R)\circ J_E = (2\mu)^{-1^{\circ}}`` by construction, and
``(H-2\nu^R)\circ J_E = 3J_E - 2\,(2\mu)^{-1^{\circ}} = (3k)^{-1^{\circ}}``.

The relaxation kernel is the Volterra inverse of ``\mathbb S``,
``\mathbb C = 3k\,\mathbb J + 2\mu\,\mathbb K``, with ``k = \lambda + \tfrac23\mu``. Since
``\mathbb J`` and ``\mathbb K`` are orthogonal projectors, the inverse is taken on each:

```math
3k = J_E^{-1^{\circ}}\circ(H - 2\nu^R)^{-1^{\circ}} ,
\qquad
2\mu = J_E^{-1^{\circ}}\circ(H + \nu^R)^{-1^{\circ}} .
```

The kernel of §3 is ``2(\lambda+\mu)^{-1^{\circ}}\circ(\lambda+2\mu) = 2(3k+\mu)^{-1^{\circ}}\circ(3k+4\mu)``.
Both sums start with ``J_E^{-1^{\circ}}``, followed by functions of the single kernel
``\nu^R``, which commute with one another even when ``\nu^R`` ages (they are
series in its Volterra powers). Factoring
``J_E^{-1^{\circ}}\circ(H-2\nu^R)^{-1^{\circ}}\circ(H+\nu^R)^{-1^{\circ}}`` on the left,

```math
\begin{aligned}
3k + \mu &= J_E^{-1^{\circ}}\circ(H-2\nu^R)^{-1^{\circ}}\circ(H+\nu^R)^{-1^{\circ}}\circ\tfrac32\,H ,\\
3k + 4\mu &= J_E^{-1^{\circ}}\circ(H-2\nu^R)^{-1^{\circ}}\circ(H+\nu^R)^{-1^{\circ}}\circ 3\,(H - \nu^R) ,
\end{aligned}
```

and the common left factor cancels in ``(3k+\mu)^{-1^{\circ}}\circ(3k+4\mu)``:

```math
\begin{gathered}
\boxed{
\begin{aligned}
\underline u &= -\underline{\operatorname{grad}}(\varphi + \underline x\cdot\underline\psi) + 4\,(H - \nu^R)\circ\underline\psi
\quad\text{or}\\
\underline u &= -\underline{\operatorname{grad}}\,\varphi - \underline x\cdot\underline{\operatorname{grad}}\,\underline\psi + (3H - 4\nu^R)\circ\underline\psi ,
\end{aligned}
}\\
\Delta\varphi = 0,\quad \Delta\underline\psi = \underline 0 .
\end{gathered}
```

## 6. The elastic case

For an elastic solid the kernels are constants times the Heaviside function,
``\lambda(t,t') = \lambda\,H(t-t')`` and ``\mu(t,t') = \mu\,H(t-t')``, the Volterra products
are ordinary products and the inverses ordinary inverses. The kernel of §3 is
the number

```math
\alpha = \frac{2(\lambda + 2\mu)}{\lambda + \mu} = 4(1 - \nu) ,
\qquad
\frac{\lambda + 3\mu}{\lambda + \mu} = 3 - 4\nu ,
```

with ``\nu = \lambda/(2(\lambda+\mu))``, and the two forms of the representation are those
of Papkovich and Neuber:

```math
\underline u = -\underline{\operatorname{grad}}(\varphi + \underline x\cdot\underline\psi) + 4(1-\nu)\,\underline\psi ,
\qquad
\underline u = -\underline{\operatorname{grad}}\,\varphi - \underline x\cdot\underline{\operatorname{grad}}\,\underline\psi + (3-4\nu)\,\underline\psi .
```

In the notation of §5 the Poisson kernel is ``\nu^R = \nu\,H`` and the factors
``4(H - \nu^R)`` and ``3H - 4\nu^R`` are these numbers times ``H``. With the potentials
``\underline\varphi_{\mathrm e} = -2\mu\,\underline\psi`` and ``\varphi_0 = -2\mu\,\varphi`` the first form reads

```math
2\mu\,\underline u = \underline{\operatorname{grad}}(\varphi_0 + \underline x\cdot\underline\varphi_{\mathrm e}) - 4(1-\nu)\,\underline\varphi_{\mathrm e} ,
```

the representation used by [the elastic confocal spheroid](@ref th-spheroid-elasticity).

## 7. What the derivation uses

- The kernels do not depend on the position: the spatial derivatives pass
  through the Volterra products.
- ``\mu`` and ``\alpha`` are invertible, and the products keep their order; no
  two kernels are exchanged, except functions of the single kernel ``\nu^R`` in §5.
  The representation is therefore that of an **aging** solid. Without aging
  every product commutes, and the order no longer matters.

## Where to go next

The representation reduces a viscoelastic problem to harmonic potentials whose
coefficients are Volterra kernels, as [The elastic confocal spheroid](@ref th-spheroid-elasticity)
does with numbers. The Volterra algebra and its discretization are in
[Aging linear Volterra behavior](@ref th-viscoelasticity), whose §6 relies on
this representation to carry the shear modes of the
[layered sphere](@ref th-layered-sphere) over to aging layers, and to solve the
[confocal layered spheroid](@ref th-visco-layered-spheroid) with aging layers.

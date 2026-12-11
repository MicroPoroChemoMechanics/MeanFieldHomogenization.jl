# [The Hill tensor outside an ellipsoid](@id th-hill-exterior)

!!! info "Before this page"
    [Hill polarization tensors](@ref th-hill-tensors), whose uniform tensor this
    page continues outside the inclusion, the Green operator of
    [Two-inclusion interaction tensors](@ref th-interaction) §1 with its
    [sign](@ref th-notation-green-sign), and the
    [ellipsoid geometry](@ref th-notation-ellipsoid) of the Conventions.

An ellipsoid ``\Omega`` carrying a uniform polarization ``\boldsymbol{\tau}`` in an
infinite matrix ``\mathbb{C}`` strains the matrix around it. By the
Lippmann-Schwinger equation, the strain at any point is

```math
\boldsymbol{\varepsilon}(\underline{x}) = -\,\mathbb{P}(\underline{x}):\boldsymbol{\tau} ,
\qquad
\mathbb{P}(\underline{x}) = \int_{\Omega}\mathbb{G}^0(\underline{x}-\underline{y})\,\mathrm{d}V_{\underline{y}} .
```

Inside ``\Omega`` the tensor ``\mathbb{P}(\underline{x})`` is the uniform Hill
tensor ``\mathbb{P}(\boldsymbol{A},\mathbb{C})`` of the
[previous pages](@ref th-hill-tensors). This page gives it **outside**: the
field around an inclusion, and the exact interaction of an ellipsoid with a
point. Three results are derived, from the most general to the most explicit.

| Matrix | Result | Section |
| :-- | :-- | :-- |
| any stiffness, any conductivity | an integral over a band of directions | §2 |
| any conductivity | closed form: the confocal ellipsoid through the point | §3 |
| isotropic stiffness | closed form: the same, plus one term | §4 |

Everything holds in space and in the plane (ellipse, plane strain), and is read
in conduction with the [usual dictionary](@ref th-notation-sigma-q):
``\boldsymbol{P}(\underline{x})`` of order 2, built on the scalar Green function.

Notation. The ellipsoid is ``\underline{x}\cdot\boldsymbol{B}^{-1}\cdot\underline{x}\le 1``
with ``\boldsymbol{B} = \boldsymbol{A}^{\!T}\!\cdot\boldsymbol{A}``, of squared
semi-axes ``a_i^2``; ``\boldsymbol{A}`` is taken symmetric. The integrand of
the Hill tensor in the direction ``\underline{\xi}`` is

```math
\boldsymbol{\Gamma}(\underline{\xi}) = \underline{\xi}\stackrel{s}{\otimes}
\boldsymbol{K}(\underline{\xi})^{-1}\stackrel{s}{\otimes}\underline{\xi} ,
\qquad
\boldsymbol{K}(\underline{\xi}) = \underline{\xi}\cdot\mathbb{C}\cdot\underline{\xi} ,
```

and, in conduction,
``\boldsymbol{\Gamma}(\underline{\xi}) = \underline{\xi}\otimes\underline{\xi}/(\underline{\xi}\cdot\boldsymbol{K}\cdot\underline{\xi})``.
It is homogeneous of degree 0: only the direction of ``\underline{\xi}`` matters.

## 1. Two limits

Two properties hold for any matrix and frame every formula below.

**Far from the inclusion** the ellipsoid acts as a point: for
``\|\underline{x}\|`` large against the semi-axes,

```math
\mathbb{P}(\underline{x}) = |\Omega|\,\mathbb{G}^0(\underline{x})
\left[1 + O\!\left(\frac{a^2}{\|\underline{x}\|^2}\right)\right] ,
```

which decays as ``\|\underline{x}\|^{-d}`` in dimension ``d``.

**Across the boundary** the strain is discontinuous although the displacement
and the traction are not. With ``\underline{n}`` the unit normal at a point of
the boundary, the displacement gradient jumps by
``\underline{a}\otimes\underline{n}`` (continuity of the displacement along the
surface), and the continuity of the traction
``(\mathbb{C}:\boldsymbol{\varepsilon}+\boldsymbol{\tau}\chi_\Omega)\cdot\underline{n}``
gives ``\boldsymbol{K}(\underline{n})\cdot\underline{a} = \boldsymbol{\tau}\cdot\underline{n}``,
the polarization being present inside only. Hence

```math
\mathbb{P}(\underline{x}^{+}) - \mathbb{P}(\underline{x}^{-}) = -\,\boldsymbol{\Gamma}(\underline{n}) ,
```

from the inside (``-``) to the outside (``+``). The exterior tensor starts from
``\mathbb{P}(\boldsymbol{A},\mathbb{C}) - \boldsymbol{\Gamma}(\underline{n})`` on the
boundary and ends on the dipole.

[`hill_tensor`](@ref) takes the point as a third argument, counted from the
center of the ellipsoid:

```@example hillext
using MeanFieldHomogenization, TensND, LinearAlgebra, Printf
ell = Ellipsoid(3.0, 2.0, 1.0)
C = TensISO{3}(30.0, 8.0)                       # 3k and 2μ
P(x) = hill_tensor(ell, C, x)
n = Tens([0.0, 0.0, 1.0])                       # the normal at the pole of the short axis
norm(P(0.999n) - hill_tensor(ell, C))           # inside: the uniform tensor
```

```@example hillext
Γ = n ⊗ˢ inv(n ⋅ C ⋅ n) ⊗ˢ n
norm(P((1 + 1e-10)n) - P(0.999n) + Γ) / norm(Γ)        # the jump is −Γ(n)
```

```@example hillext
x = 400n
V = 4π / 3 * prod(ell.semi_axes)
norm(P(x) - V * green_operator(C, x)) / norm(P(x))     # the dipole, to O(a²/‖x‖²)
```

## 2. Any matrix: a band of directions

### The Green function as a sum of plane waves

The Green function of the matrix is the Fourier integral
``\boldsymbol{G}(\underline{x}) = (2\pi)^{-3}\int\boldsymbol{K}(\underline{k})^{-1}
\mathrm{e}^{\mathrm{i}\underline{k}\cdot\underline{x}}\,\mathrm{d}V_k``. With
``\underline{k} = \kappa\,\underline{\xi}``, ``\|\underline{\xi}\| = 1``, the
acoustic tensor is ``\kappa^2\boldsymbol{K}(\underline{\xi})``, the volume
element ``\kappa^2\mathrm{d}\kappa\,\mathrm{d}S_\xi``, and the radial integral
``\int_0^\infty\cos(\kappa p)\,\mathrm{d}\kappa = \pi\,\delta(p)`` (the directions
``\underline{\xi}`` and ``-\underline{\xi}`` taken together) leaves

```math
\boldsymbol{G}(\underline{x}) = \frac{1}{8\pi^2}\int_{\|\underline{\xi}\|=1}
\boldsymbol{K}(\underline{\xi})^{-1}\,\delta(\underline{\xi}\cdot\underline{x})\,\mathrm{d}S_\xi :
```

a superposition of plane waves, each concentrated on the plane through the
origin normal to its direction.

### The ellipsoid seen by a plane wave

Integrated over ``\Omega``, the wave of direction ``\underline{\xi}`` measures the
area ``s`` of the section of the ellipsoid by the plane
``\underline{\xi}\cdot\underline{y} = p``, with ``p = \underline{\xi}\cdot\underline{x}``:

```math
\int_\Omega \boldsymbol{G}(\underline{x}-\underline{y})\,\mathrm{d}V_{\underline{y}}
= \frac{1}{8\pi^2}\int_{\|\underline{\xi}\|=1}\boldsymbol{K}(\underline{\xi})^{-1}\,
s(\underline{\xi},\underline{\xi}\cdot\underline{x})\,\mathrm{d}S_\xi .
```

The map ``\underline{y} = \boldsymbol{A}\cdot\underline{w}`` sends the unit ball
onto ``\Omega`` and the plane onto
``(\boldsymbol{A}\cdot\underline{\xi})\cdot\underline{w} = p``, at the distance
``|p|/h`` of the center, ``h(\underline{\xi}) = \|\boldsymbol{A}\cdot\underline{\xi}\|``.
The section of the ball is a disc of area ``\pi(1-p^2/h^2)``, and the areas of
the plane are scaled by ``\det\boldsymbol{A}/h``:

```math
s(\underline{\xi},p) = \pi\det\boldsymbol{A}\;\frac{h^2-p^2}{h^3}\quad (|p|\le h) ,
\qquad s = 0 \quad (|p| > h) .
```

The profile is a parabola on its support. The Green operator takes two
derivatives, which act on ``p`` and bring
``\underline{\xi}\otimes\underline{\xi}`` out:
``\mathbb{P}(\underline{x}) = -\frac{1}{8\pi^2}\int\boldsymbol{\Gamma}(\underline{\xi})\,
\partial_p^2 s\,\mathrm{d}S_\xi``. The second derivative of the parabola is the
constant ``-2\pi\det\boldsymbol{A}/h^3`` inside the support; at each end the
slope jumps from ``\mp 2\pi\det\boldsymbol{A}/h^2`` to zero, a Dirac mass
``2\pi\det\boldsymbol{A}/h^2``. Therefore

```math
\mathbb{P}(\underline{x}) = \frac{\det\boldsymbol{A}}{4\pi}\left[
\int_{|\underline{\xi}\cdot\underline{x}|<h}\frac{\boldsymbol{\Gamma}(\underline{\xi})}{h^3}\,\mathrm{d}S_\xi
-\int_{\|\underline{\xi}\|=1}\frac{\boldsymbol{\Gamma}(\underline{\xi})}{h^2}
\big[\delta(\underline{\xi}\cdot\underline{x}-h)+\delta(\underline{\xi}\cdot\underline{x}+h)\big]\mathrm{d}S_\xi\right] .
```

A point inside ``\Omega`` satisfies ``|\underline{\xi}\cdot\underline{x}| < h`` for
every direction: the first integral runs over the whole sphere and is the
[interior Hill tensor](@ref th-hill-tensors), the second vanishes. A point
outside is not reached by the waves whose planes miss the ellipsoid.

### The band

As for the interior tensor, the change of direction
``\underline{\zeta} = \boldsymbol{A}\cdot\underline{\xi}/h`` removes the shape
from the measure, ``\mathrm{d}S_\xi/h^3 = \mathrm{d}S_\zeta/\det\boldsymbol{A}``,
with ``\underline{\xi}`` along ``\boldsymbol{A}^{-1}\cdot\underline{\zeta}`` and
``\underline{\xi}\cdot\underline{x} = h\,\underline{\zeta}\cdot\underline{u}``, where

```math
\underline{u} = \boldsymbol{A}^{-1}\cdot\underline{x} , \qquad
\rho = \|\underline{u}\| , \qquad \underline{\hat u} = \underline{u}/\rho .
```

The point is outside when ``\rho > 1``. The waves that reach it are those of the
**band** ``|\underline{\zeta}\cdot\underline{\hat u}| < 1/\rho`` of the unit sphere,
around the great circle normal to ``\underline{\hat u}``, and the Dirac masses sit
on its two edges. With ``t = \underline{\zeta}\cdot\underline{\hat u}`` and the
mean of the integrand over a parallel,

```math
F(t) = \frac{1}{2\pi}\int_0^{2\pi}\boldsymbol{\Gamma}\big(\boldsymbol{A}^{-1}\cdot\underline{\zeta}(t,\varphi)\big)\,\mathrm{d}\varphi ,
\qquad
\underline{\zeta}(t,\varphi) = t\,\underline{\hat u} + \sqrt{1-t^2}\,(\cos\varphi\,\underline{e}_1+\sin\varphi\,\underline{e}_2) ,
```

(``\underline{e}_1,\underline{e}_2`` completing ``\underline{\hat u}`` into an
orthonormal frame; ``F`` is even), ``\mathrm{d}S_\zeta = \mathrm{d}t\,\mathrm{d}\varphi``
and ``\delta(\rho t\mp 1) = \delta(t\mp 1/\rho)/\rho`` give

```math
\boxed{\;
\mathbb{P}(\underline{x}) = \int_0^{1/\rho}\big[F(t)-F(1/\rho)\big]\,\mathrm{d}t .
\;}
```

The two limits of §1 are read on it. At ``\rho = 1`` the band is the sphere,
``\int_0^1 F = \mathbb{P}(\boldsymbol{A},\mathbb{C})``, and ``F(1)`` is the
integrand at ``\underline{\zeta} = \underline{\hat u}``, that is at
``\underline{\xi}`` along ``\boldsymbol{B}^{-1}\cdot\underline{x}``, the normal:
the jump ``-\boldsymbol{\Gamma}(\underline{n})``. For ``\rho`` large,
``F(t)-F(1/\rho) \simeq \tfrac12F''(0)(t^2-\rho^{-2})`` and
``\mathbb{P} \simeq -F''(0)/(3\rho^3)``: the decay of the dipole. The integrand
is written as the difference, of order ``\rho^{-2}``, and not as two means of
order 1: the accuracy asked of the quadrature then bears on
``\mathbb{P}(\underline{x})`` itself, however far the point.

### In the plane

The Green function of a plane medium is
``\boldsymbol{G}(\underline{x}) = -\frac{1}{4\pi^2}\int_{\|\underline{\xi}\|=1}
\boldsymbol{K}(\underline{\xi})^{-1}\ln|\underline{\xi}\cdot\underline{x}|\,\mathrm{d}\theta_\xi``,
up to a constant, and a line ``\underline{\xi}\cdot\underline{y} = q`` cuts the
ellipse along a chord of length
``c(\underline{\xi},q) = 2\det\boldsymbol{A}\sqrt{h^2-q^2}/h^2``. The two
derivatives now act on ``L(p) = \int\ln|p-q|\,c(q)\,\mathrm{d}q``, whose first
derivative is the principal value ``\int c(q)/(p-q)\,\mathrm{d}q``. For a
half-ellipse,

```math
\frac{1}{\pi}\,\mathrm{p.v.}\!\!\int_{-1}^{1}\frac{\sqrt{1-q^2}}{s-q}\,\mathrm{d}q = W(s) ,
\qquad
W(s) = s \;\;(|s|\le 1) , \quad W(s) = s-\operatorname{sgn}(s)\sqrt{s^2-1}\;\;(|s|>1) ,
```

so that ``L''(p) = 2\pi\det\boldsymbol{A}\,W'(p/h)/h^2`` and, after the same
change of direction (``\mathrm{d}\theta_\xi/h^2 = \mathrm{d}\theta_\zeta/\det\boldsymbol{A}``,
``\theta`` the angle of ``\underline{\zeta}`` from ``\underline{\hat u}``),

```math
\mathbb{P}(\underline{x}) = \frac{1}{2\pi}\int_0^{2\pi}
\boldsymbol{\Gamma}\big(\boldsymbol{A}^{-1}\cdot\underline{\zeta}(\theta)\big)\,W'(\rho\cos\theta)\,\mathrm{d}\theta ,
\qquad W'(s) = 1-\frac{|s|}{\sqrt{s^2-1}}\;\;(|s|>1) .
```

Instead of Dirac masses on the edges of the band, the plane has an inverse
square root on the two arcs ``\rho|\cos\theta| > 1`` that look toward the point.
On the arc around ``\underline{\hat u}``, the substitution
``\sin\theta = \sqrt{1-\rho^{-2}}\,\sin\psi`` turns
``\rho\cos\theta\,\mathrm{d}\theta/\sqrt{\rho^2\cos^2\theta-1}`` into
``\mathrm{d}\psi``, ``\psi\in[-\pi/2,\pi/2]``; the other arc contributes as much
(``\boldsymbol{\Gamma}`` is even). The part ``W' = 1`` of the whole circle being
the interior tensor, itself the mean of ``\boldsymbol{\Gamma}`` over a half
circle,

```math
\boxed{\;
\mathbb{P}(\underline{x}) = \frac{1}{\pi}\int_{-\pi/2}^{\pi/2}\Big[
\boldsymbol{\Gamma}\big(\boldsymbol{A}^{-1}\cdot\underline{\zeta}(\psi)\big)
-\boldsymbol{\Gamma}\big(\boldsymbol{A}^{-1}\cdot\underline{\zeta}(\theta(\psi))\big)\Big]\mathrm{d}\psi ,
\qquad \sin\theta = \sqrt{1-\rho^{-2}}\,\sin\psi :
\;}
```

the interior tensor minus the mean of ``\boldsymbol{\Gamma}`` over directions
drawn toward ``\underline{\hat u}``. At ``\rho = 1`` all of them are
``\underline{\hat u}`` (the jump); as ``\rho\to\infty``, ``\theta\to\psi`` and the
difference vanishes.

### Evaluation

In space the band integral is computed by nested adaptive quadratures, on
``\alpha`` with ``t = \sin\alpha`` and on ``\varphi``; in the plane by one. It is
the route of every stiffness that is not isotropic:

```@example hillext
Cti = TensTI{4}(10.0, 4.0, 3.0, 9.0, 2.5, (0.0, 0.6, 0.8))      # transversely isotropic, tilted axis
x = [2.0, 3.0, 1.5]
Pti = hill_tensor(ell, Cti, x)
V * norm(green_operator(Cti, 100x)) / norm(hill_tensor(ell, Cti, 100x)) - 1
```

An isotropic stiffness handed over as a plain tensor takes this route too, and
gives the closed form of §4:

```@example hillext
Cd = Tens(canonical_components(C))                    # the same stiffness, its class forgotten
norm(hill_tensor(ell, Cd, x; reltol = 1e-10) - P(x)) / norm(P(x))
```

## 3. Conduction: the confocal ellipsoid

### Isotropic conductor

In a conductor ``k_0\boldsymbol{1}`` the Green function is the Newtonian kernel
``g/k_0``, ``g(\underline{x}) = 1/(4\pi\|\underline{x}\|)``, and
``\boldsymbol{P}(\underline{x}) = -\underline{\operatorname{grad}}\,\underline{\operatorname{grad}}\,\Phi/k_0``
with ``\Phi(\underline{x}) = \int_\Omega g(\underline{x}-\underline{y})\,\mathrm{d}V_{\underline{y}}``
the potential of the homogeneous ellipsoid. Outside, this potential is the
classical integral [kellogg1929](@cite)

```math
\Phi(\underline{x}) = \frac{\det\boldsymbol{A}}{4}\int_\lambda^\infty
\frac{1-\underline{x}\cdot\boldsymbol{M}(s)\cdot\underline{x}}{\Delta(s)}\,\mathrm{d}s ,
\qquad \boldsymbol{M}(s) = (\boldsymbol{B}+s\boldsymbol{1})^{-1} , \quad
\Delta(s) = \sqrt{\det(\boldsymbol{B}+s\boldsymbol{1})} ,
```

where ``\lambda(\underline{x}) > 0`` is the **confocal parameter** of the point,
the largest root of

```math
\underline{x}\cdot(\boldsymbol{B}+\lambda\boldsymbol{1})^{-1}\cdot\underline{x} = 1 :
```

the ellipsoid ``\Omega_\lambda`` of shape ``\boldsymbol{B}_\lambda = \boldsymbol{B}+\lambda\boldsymbol{1}``,
of squared semi-axes ``a_i^2+\lambda``, is the one of the confocal family that
passes through ``\underline{x}``. The integrand vanishes at ``s = \lambda``, so
the dependence of the bound on ``\underline{x}`` does not enter the gradient:

```math
\underline{\operatorname{grad}}\,\Phi = -\frac{\det\boldsymbol{A}}{2}\int_\lambda^\infty
\frac{\boldsymbol{M}(s)\cdot\underline{x}}{\Delta(s)}\,\mathrm{d}s .
```

It enters the second gradient. Differentiating the equation of ``\lambda``,
``2\underline{m} - (\underline{m}\cdot\underline{m})\,\underline{\operatorname{grad}}\,\lambda = \underline{0}``
with ``\underline{m} = \boldsymbol{M}(\lambda)\cdot\underline{x}``, a vector along
the normal ``\underline{n}`` of ``\Omega_\lambda`` at ``\underline{x}``. Hence

```math
\underline{\operatorname{grad}}\,\underline{\operatorname{grad}}\,\Phi
= -\frac{\det\boldsymbol{A}}{2}\int_\lambda^\infty\frac{\boldsymbol{M}(s)}{\Delta(s)}\,\mathrm{d}s
+\frac{\det\boldsymbol{A}}{\Delta(\lambda)}\,\underline{n}\otimes\underline{n} .
```

Both terms are known. The interior Hill tensor of an ellipsoid ``\boldsymbol{B}``
is ``\frac{\det\boldsymbol{A}}{2k_0}\int_0^\infty\boldsymbol{M}(s)/\Delta(s)\,\mathrm{d}s``
(the same computation with ``\lambda = 0`` and no boundary term); shifting
``s`` by ``\lambda``, the first term is that of ``\Omega_\lambda``, in the ratio of
the volumes ``\sigma = |\Omega|/|\Omega_\lambda| = \det\boldsymbol{A}/\Delta(\lambda)``:

```math
\boxed{\;
\boldsymbol{P}(\underline{x}) = \sigma\left[\boldsymbol{P}(\Omega_\lambda)
-\frac{\underline{n}\otimes\underline{n}}{k_0}\right] ,
\qquad \sigma = \frac{|\Omega|}{|\Omega_\lambda|} .
\;}
```

The bracket is the exterior limit, by the jump of §1, of the Hill tensor of the
confocal ellipsoid through the point. It is Maclaurin's theorem: outside both,
two confocal ellipsoids carrying the same total polarization create the same
field, so that ``\Omega`` may be swollen until its boundary reaches the point.
The trace of ``\boldsymbol{P}(\underline{x})`` vanishes
(``\operatorname{tr}\boldsymbol{P}(\Omega_\lambda) = 1/k_0``): the potential is
harmonic outside.

### Any conductor

The change of variable ``\underline{x} = \boldsymbol{K}^{1/2}\cdot\underline{x}'``
that [makes the interior problem isotropic](@ref th-hill-tensors) does the same
here: the potential of ``\Omega`` in the conductor ``\boldsymbol{K}`` is the
Newtonian potential of the ellipsoid
``\boldsymbol{B}' = \boldsymbol{K}^{-1/2}\cdot\boldsymbol{B}\cdot\boldsymbol{K}^{-1/2}``
at ``\underline{x}'``, and
``\boldsymbol{K}^{-1/2}\cdot(\boldsymbol{B}'+s\boldsymbol{1})^{-1}\cdot\boldsymbol{K}^{-1/2}
= (\boldsymbol{B}+s\boldsymbol{K})^{-1}``. No square root is left in the result:

```math
\boxed{\;
\boldsymbol{P}(\underline{x}) = \sqrt{\frac{\det\boldsymbol{B}}{\det\boldsymbol{B}_\lambda}}
\left[\boldsymbol{P}(\Omega_\lambda)
-\frac{\underline{m}\otimes\underline{m}}{\underline{m}\cdot\boldsymbol{K}\cdot\underline{m}}\right] ,
\qquad
\boldsymbol{B}_\lambda = \boldsymbol{B}+\lambda\boldsymbol{K} , \quad
\underline{m} = \boldsymbol{B}_\lambda^{-1}\cdot\underline{x} ,
\;}
```

``\lambda`` the largest root of
``\underline{x}\cdot(\boldsymbol{B}+\lambda\boldsymbol{K})^{-1}\cdot\underline{x} = 1``.
The ellipsoids ``\boldsymbol{B}+\lambda\boldsymbol{K}`` are those that the
conductor sees as confocal; they do not share the axes of ``\Omega`` unless
``\boldsymbol{K}`` does. ``\boldsymbol{P}(\Omega_\lambda)`` is the
[interior tensor](@ref th-hill-tensors) of §3 of the previous page, and the
subtracted term is again ``\boldsymbol{\Gamma}`` at the normal. The same two
formulas hold in the plane.

```@example hillext
K₀ = Tens([4.0 0.3 0.1; 0.3 3.0 0.2; 0.1 0.2 2.0])
Pc = hill_tensor(ell, K₀, x)
tr(Pc ⋅ K₀)                              # harmonic outside
```

The function ``\lambda\mapsto\underline{x}\cdot(\boldsymbol{B}+\lambda\boldsymbol{K})^{-1}\cdot\underline{x}-1``
is decreasing and convex beyond its last pole, and positive at ``\lambda = 0``
for an exterior point: Newton's iterates from the left increase to the root, with
no bracketing, and the root inherits the derivatives of the point, the shape and
the conductivity through the equation itself.

## 4. Isotropic elasticity

### Two potentials

In dimension ``d``, let ``g`` be the Green function of the Laplacian
(``-\Delta g = \delta``) and ``b`` a function such that ``\Delta b = g``:
``b = \|\underline{x}\|/(8\pi)`` in space,
``b = -\|\underline{x}\|^2(\ln\|\underline{x}\|-1)/(8\pi)`` in the plane. The Green
function of an isotropic matrix of Lamé moduli ``\lambda_0,\mu`` is

```math
\boldsymbol{G} = \frac{1}{\mu}\left[g\,\boldsymbol{1}
- c\;\underline{\operatorname{grad}}\,\underline{\operatorname{grad}}\,b\right] ,
\qquad c = \frac{\lambda_0+\mu}{\lambda_0+2\mu} = \frac{1}{2(1-\nu)} :
```

it satisfies
``\mu\,\Delta\boldsymbol{G}+(\lambda_0+\mu)\,\underline{\operatorname{grad}}\operatorname{div}\boldsymbol{G} = -\delta\,\boldsymbol{1}``,
since ``\operatorname{div}\boldsymbol{G} = (1-c)\,\underline{\operatorname{grad}}\,g/\mu``
and ``(\lambda_0+\mu)(1-c) = c\,\mu``. Integrated over ``\Omega`` it brings in the
harmonic potential ``\Phi`` of §3 and a biharmonic one,

```math
\Psi(\underline{x}) = 2\int_\Omega b(\underline{x}-\underline{y})\,\mathrm{d}V_{\underline{y}} ,
\qquad \Delta\Psi = 2\,\Phi ,
```

and the Hill tensor at any point is, with the symmetrizations on ``(i,j)`` and
``(k,l)``,

```math
\mathbb{P}_{ijkl}(\underline{x}) = -\frac{1}{\mu}\Big[\delta_{ik}\,\Phi_{,jl}\Big]_{(ij)(kl)}
+\frac{c}{2\mu}\,\Psi_{,ijkl} .
```

The second gradient of ``\Phi`` is that of §3,
``\underline{\operatorname{grad}}\,\underline{\operatorname{grad}}\,\Phi
= \sigma\,[-k_0\boldsymbol{P}(\Omega_\lambda)+\underline{n}\otimes\underline{n}]``.
The fourth gradient of ``\Psi`` remains.

### The gradient of the biharmonic potential

In space ``2\,\underline{\operatorname{grad}}\,b = \underline{x}\,g``, so that

```math
\underline{\operatorname{grad}}\,\Psi = \underline{x}\,\Phi - \underline{\Phi}^1 ,
\qquad
\underline{\Phi}^1(\underline{x}) = \int_\Omega \underline{y}\;g(\underline{x}-\underline{y})\,\mathrm{d}V_{\underline{y}} ,
```

the Newtonian potential of a density linear in the coordinates (in the plane
``2\,\underline{\operatorname{grad}}\,b = \underline{x}\,g+\underline{x}/(4\pi)`` adds
``|\Omega|\,\underline{x}/(4\pi)``, which three more derivatives remove). This
potential follows from ``\Phi`` in two steps.

*The density ``w(\underline{y}) = 1-\underline{y}\cdot\boldsymbol{B}^{-1}\cdot\underline{y}``.*
It is a stack of homothetic ellipsoids,
``w = \int_0^1\chi_{\sqrt\theta\,\Omega}\,\mathrm{d}\theta``. The potential of
``\sqrt\theta\,\Omega`` is the formula of §3 with ``\theta\boldsymbol{B}``; the
change ``s\to\theta s`` writes it
``\frac{\det\boldsymbol{A}}{4}\int(\theta-V(s))\,\mathrm{d}s/\Delta(s)`` over the
``s`` where ``V(s) = \underline{x}\cdot\boldsymbol{M}(s)\cdot\underline{x}\le\theta``.
Integrating in ``\theta`` first, from ``V(s)`` to 1 and for ``s\ge\lambda``:

```math
\Phi_w(\underline{x}) = \frac{\det\boldsymbol{A}}{8}\int_\lambda^\infty\frac{U(s)^2}{\Delta(s)}\,\mathrm{d}s ,
\qquad U(s) = 1-\underline{x}\cdot\boldsymbol{M}(s)\cdot\underline{x} .
```

*The linear density.* Since
``\underline{y} = -\tfrac12\boldsymbol{B}\cdot\underline{\operatorname{grad}}\,w`` and
``w`` vanishes on the boundary, an integration by parts gives
``\underline{\Phi}^1 = -\tfrac12\boldsymbol{B}\cdot\underline{\operatorname{grad}}\,\Phi_w``,
that is, with ``\underline{\operatorname{grad}}\,U = -2\boldsymbol{M}\cdot\underline{x}``,

```math
\underline{\Phi}^1 = \frac{\det\boldsymbol{A}}{4}\,\boldsymbol{B}\cdot\int_\lambda^\infty
\frac{U(s)\,\boldsymbol{M}(s)\cdot\underline{x}}{\Delta(s)}\,\mathrm{d}s .
```

With ``\underline{x}\,\Phi = \frac{\det\boldsymbol{A}}{4}\int_\lambda^\infty U\,\underline{x}/\Delta\,\mathrm{d}s``
and ``\boldsymbol{1}-\boldsymbol{B}\cdot\boldsymbol{M}(s) = s\,\boldsymbol{M}(s)``,

```math
\underline{\operatorname{grad}}\,\Psi = \frac{\det\boldsymbol{A}}{4}\int_\lambda^\infty
\frac{s\,U(s)\,\boldsymbol{M}(s)\cdot\underline{x}}{\Delta(s)}\,\mathrm{d}s :
```

the gradient of ``\Phi`` with one more factor ``s`` under the integral (and half
the prefactor).

### Three more derivatives

They are taken as in §3. The first meets no boundary term (``U(\lambda) = 0``);
the second and the third do, through
``\underline{\operatorname{grad}}\,\lambda = 2\underline{m}/(\underline{m}\cdot\underline{m})``,
``\underline{m} = \boldsymbol{M}(\lambda)\cdot\underline{x} = \|\underline{m}\|\,\underline{n}``,
together with
``\underline{\operatorname{grad}}\,\underline{m} = \boldsymbol{M}-(\boldsymbol{M}\cdot\underline{m})\otimes\underline{\operatorname{grad}}\,\lambda``
and
``\underline{\operatorname{grad}}\,\Delta(\lambda) = \tfrac12\Delta\operatorname{tr}\boldsymbol{M}\;\underline{\operatorname{grad}}\,\lambda``
(``\boldsymbol{M}`` at ``\lambda`` from here on). Writing ``\{\cdot\}`` for the
complete symmetrization of a tensor of order 4 and
``[\boldsymbol{M}\otimes\boldsymbol{M}]^{3}_{ijkl} = M_{ij}M_{kl}+M_{ik}M_{jl}+M_{il}M_{jk}``:

```math
\begin{aligned}
\Psi_{,ij} &= \frac{\det\boldsymbol{A}}{4}\int_\lambda^\infty\frac{s}{\Delta}\,
\big[U\,M_{ij}-2\,(\boldsymbol{M}\cdot\underline{x})_i(\boldsymbol{M}\cdot\underline{x})_j\big]\mathrm{d}s ,\\
\Psi_{,ijk} &= -\frac{\det\boldsymbol{A}}{2}\int_\lambda^\infty\frac{s}{\Delta}\,
\big[M_{ij}(\boldsymbol{M}\cdot\underline{x})_k+M_{ik}(\boldsymbol{M}\cdot\underline{x})_j+M_{jk}(\boldsymbol{M}\cdot\underline{x})_i\big]\mathrm{d}s
+\sigma\lambda\,\|\underline{m}\|\,n_in_jn_k ,\\
\Psi_{,ijkl} &= -\frac{\det\boldsymbol{A}}{2}\int_\lambda^\infty\frac{s}{\Delta}\,
[\boldsymbol{M}\otimes\boldsymbol{M}]^{3}_{ijkl}\,\mathrm{d}s\\
&\quad+\sigma\Big[6\lambda\,\{\boldsymbol{M}\otimes\underline{n}\otimes\underline{n}\}
-8\lambda\,\{\boldsymbol{M}\cdot\underline{n}\otimes\underline{n}\otimes\underline{n}\otimes\underline{n}\}
+\big(2-\lambda\operatorname{tr}\boldsymbol{M}+4\lambda\,\underline{n}\cdot\boldsymbol{M}\cdot\underline{n}\big)\,
\underline{n}^{\otimes4}\Big]_{ijkl} ,
\end{aligned}
```

``\sigma = \det\boldsymbol{A}/\Delta(\lambda)`` as before. The integral is, again,
that of the confocal ellipsoid: with ``s = \lambda+s'``,

```math
-\frac{\det\boldsymbol{A}}{2}\int_\lambda^\infty\frac{s}{\Delta}\,[\boldsymbol{M}\otimes\boldsymbol{M}]^{3}\,\mathrm{d}s
= \sigma\left[\underline{\operatorname{grad}}^{4}\,\Psi^{\Omega_\lambda}-\lambda\,\mathbb{N}(\Omega_\lambda)\right] ,
\qquad
\mathbb{N}(\Omega) = \frac{\det\boldsymbol{A}}{2}\int_0^\infty\frac{[\boldsymbol{M}(s)\otimes\boldsymbol{M}(s)]^{3}}{\Delta(s)}\,\mathrm{d}s ,
```

where ``\underline{\operatorname{grad}}^{4}\,\Psi^{\Omega_\lambda}`` is the uniform
fourth gradient inside ``\Omega_\lambda``. Unlike ``\Phi``, the biharmonic potential
does not obey Maclaurin's theorem: the factor ``s`` leaves the term in
``\lambda``.

### The result

Gathering the uniform parts into the interior Hill tensor of ``\Omega_\lambda``
and the terms ``\underline{n}\otimes\underline{n}`` and ``2\,\underline{n}^{\otimes4}``
into the jump, ``\boldsymbol{\Gamma}(\underline{n}) = \frac{1}{\mu}\big(\underline{n}\stackrel{s}{\otimes}\boldsymbol{1}\stackrel{s}{\otimes}\underline{n}-c\,\underline{n}^{\otimes4}\big)``:

```math
\boxed{\;
\mathbb{P}(\underline{x}) = \sigma\left[\mathbb{P}(\Omega_\lambda)-\boldsymbol{\Gamma}(\underline{n})
+\frac{\lambda\,c}{2\mu}\,\mathbb{D}\right] ,
\;}
```

```math
\mathbb{D} = -\mathbb{N}(\Omega_\lambda)
+6\,\{\boldsymbol{M}\otimes\underline{n}\otimes\underline{n}\}
-8\,\{\boldsymbol{M}\cdot\underline{n}\otimes\underline{n}\otimes\underline{n}\otimes\underline{n}\}
+\big(4\,\underline{n}\cdot\boldsymbol{M}\cdot\underline{n}-\operatorname{tr}\boldsymbol{M}\big)\,\underline{n}^{\otimes4} ,
\qquad \boldsymbol{M} = (\boldsymbol{B}+\lambda\boldsymbol{1})^{-1} .
```

With ``\boldsymbol{N} = \underline{n}\otimes\underline{n}`` and
``\boldsymbol{S} = (\boldsymbol{M}\cdot\underline{n})\otimes\underline{n}+\underline{n}\otimes(\boldsymbol{M}\cdot\underline{n})``,
the symmetrizations read, in the products of the [notation](@ref th-notation),

```math
6\,\{\boldsymbol{M}\otimes\underline{n}\otimes\underline{n}\}
= \boldsymbol{M}\otimes\boldsymbol{N}+\boldsymbol{N}\otimes\boldsymbol{M}
+2\,\big(\boldsymbol{M}\stackrel{s}{\boxtimes}\boldsymbol{N}+\boldsymbol{N}\stackrel{s}{\boxtimes}\boldsymbol{M}\big) ,
\qquad
8\,\{\boldsymbol{M}\cdot\underline{n}\otimes\underline{n}\otimes\underline{n}\otimes\underline{n}\}
= 2\,\big(\boldsymbol{S}\otimes\boldsymbol{N}+\boldsymbol{N}\otimes\boldsymbol{S}\big) ,
```

which is how the formula is coded.

The first two terms are those of the conduction: the exterior limit of the Hill
tensor of the confocal ellipsoid through the point. The third is proper to
elasticity; it vanishes on the boundary (``\lambda = 0``) and is traceless on
its first two indices, as ``\Delta\Psi = 2\Phi`` requires. In the principal
frame ``(\underline{e}_i)`` of the ellipsoid, ``\boldsymbol{M} = \sum_i \boldsymbol{E}_i/(a_i^2+\lambda)``
with ``\boldsymbol{E}_i = \underline{e}_i\otimes\underline{e}_i``, and

```math
\mathbb{N} = \sum_{i,j} N_{ij}\,\big(\boldsymbol{E}_i\otimes\boldsymbol{E}_j
+2\,\boldsymbol{E}_i\stackrel{s}{\boxtimes}\boldsymbol{E}_j\big) ,
\qquad
N_{ij} = \frac{\det\boldsymbol{A}}{2}\int_0^\infty\frac{\mathrm{d}s}{(a_i^2+s)(a_j^2+s)\,\Delta(s)} ,
\qquad
\mathbb{N}:\boldsymbol{1} = \boldsymbol{B}^{-1} ,
```

the integrals ``I_{ij}/4\pi`` of the [Newton potentials](@ref th-hill-tensors)
of ``\Omega_\lambda``; in the plane ``N_{12} = 1/(a+b)^2`` and
``3N_{ii}+N_{12} = 1/a_i^2``. The exterior field of an ellipsoidal inclusion in
an isotropic matrix was obtained by [eshelby1959](@citet); an explicit
exterior-point Eshelby tensor in terms of the normal of the confocal ellipsoid
is given by [jusun1999](@citet).

The formula is exact for any shape and any distance, and far from the inclusion
it is not a difference of large terms: ``\sigma`` carries the decay, the
bracket stays of order 1. It is checked here against the band integral of §2,
which shares nothing with it, in the plane:

```@example hillext
ell2 = Ellipsoid(2.0, 0.7; angle = 0.4)
C2 = iso_stiffness(Val(2), 5.0, 2.0)                  # bulk and shear moduli of the plane
x2 = [1.5, 1.8]
P2 = hill_tensor(ell2, C2, x2)
norm(hill_tensor(ell2, Tens(canonical_components(C2)), x2; reltol = 1e-12) - P2) / norm(P2)
```

## 5. What is computed, and how

[`hill_tensor`](@ref)`(ell, C₀, x)` selects the formula from the type of the
matrix; the result is a dense tensor written in the frame of the ellipsoid, on
both sides of the boundary (the boundary itself counts as inside).

| `C₀` | outside the ellipsoid | numbers |
| :-- | :-- | :-- |
| `TensISO{2}` | confocal closed form, §3 | floats, duals; symbols for the sphere and the disc |
| any other `AbstractTens{2}` | confocal closed form in ``\boldsymbol{B}+\lambda\boldsymbol{K}``, §3 | floats, duals |
| `TensISO{4}` | closed form, §4 | floats, duals; symbols for the sphere and the disc |
| any other `AbstractTens{4}` | band integral, §2 | floats, duals |

The confocal parameter is a root selected by a comparison, which a symbolic
number does not allow; for the sphere and the disc it is
``\lambda = \|\underline{x}\|^2-a^2`` and the closed forms stay symbolic (the
point is then taken outside):

```@example hillext
import Symbolics
Symbolics.@variables a r k₀
Symbolics.simplify.(components(hill_tensor(Sphere(a), TensISO{3}(k₀), [0, 0, r])))
```

The derivatives with respect to the point, the semi-axes and the moduli are
those of ForwardDiff through the same code: the root ``\lambda`` is
differentiated by its equation. The tolerances `abstol`, `reltol` and
`maxiters` are those of the interior tensor, and only act on the band integral;
its absolute tolerance is scaled by the decay ``\rho^{-d}`` of the far field.

## 6. The stress around a cavity

The field around an ellipsoidal inhomogeneity under a remote strain
``\boldsymbol{E}`` is that of the [Eshelby problem](@ref th-eshelby-problem):
the strain ``\boldsymbol{\varepsilon}^{I}`` inside is uniform, the inhomogeneity
acts on the matrix as the uniform polarization
``\boldsymbol{\tau} = (\mathbb{C}^{I}-\mathbb{C}):\boldsymbol{\varepsilon}^{I}``, and

```math
\boldsymbol{\varepsilon}(\underline{x}) = \boldsymbol{E}-\mathbb{P}(\underline{x}):\boldsymbol{\tau} ,
\qquad
\boldsymbol{\varepsilon}^{I} = \big(\mathbb{I}+\mathbb{P}:(\mathbb{C}^{I}-\mathbb{C})\big)^{-1}:\boldsymbol{E} .
```

For a spherical cavity (``\mathbb{C}^{I} = 0``) under a uniaxial stress
``\Sigma\,\underline{e}_3\otimes\underline{e}_3``, the axial stress on the equator
is [goodier1933](@cite)

```math
\frac{\sigma_{33}}{\Sigma} = \frac{27-15\nu}{2\,(7-5\nu)} ,
```

```@example hillext
ν = 0.2
C = iso_stiffness_young_poisson(1.0, ν)
sph = Sphere(1.0)
e₁, e₃ = 𝐞(1, 3, Float64), 𝐞(3, 3, Float64)      # unit vectors, as numbers
Σ = e₃ ⊗ e₃                                      # unit axial stress
E = inv(C) ⊡ Σ                                    # remote strain
εᴵ = inv(one(C) - hill_tensor(sph, C) ⊡ C) ⊡ E    # strain of the cavity
τ = -(C ⊡ εᴵ)                                     # its polarization
σ(x) = C ⊡ (E - hill_tensor(sph, C, x) ⊡ τ)
x = nextfloat(1.0) * e₁                           # on the equator, matrix side
e₃ ⋅ σ(x) ⋅ e₃, (27 - 15ν) / (2 * (7 - 5ν))
```

The same three lines give the field around a cavity of any shape. Around an
oblate spheroidal cavity of aspect ratio ``1/4`` loaded along its axis, the
stress concentrates on the equator and the poles are unloaded:

```@example hillext
using Plots
gr()
obl = Ellipsoid(1.0, 1.0, 0.25)
εᴵ = inv(one(C) - hill_tensor(obl, C) ⊡ C) ⊡ E
τ = -(C ⊡ εᴵ)
σ₃₃(r, z) = (r / 1.0)^2 + (z / 0.25)^2 > 1 ? e₃ ⋅ (C ⊡ (E - hill_tensor(obl, C, [r, 0.0, z]) ⊡ τ)) ⋅ e₃ : NaN
r = range(-3, 3; length = 241)
z = range(-2, 2; length = 161)
heatmap(r, z, σ₃₃; aspect_ratio = :equal, clims = (0, 3), color = :viridis, xlabel = "x₁ / a", ylabel = "x₃ / a",
    colorbar_title = "σ₃₃ / Σ", xlims = extrema(r), ylims = extrema(z), size = (720, 480))
```

The colors are cut at ``3\,\Sigma``; on the equator the stress reaches

```@example hillext
σ₃₃(nextfloat(1.0), 0.0)
```

## Where to go next

The next chapter returns to the uniform tensor, in its flat limit:
[Crack opening displacement and compliance](@ref th-cod-tensors) describes a
crack by how much it opens rather than by a volume fraction and a stiffness.
The syntax of the tensor at a point, with the field around an inclusion, is in
the manual section [The Hill tensor at a point](@ref man-hill-at-a-point), and
the tutorial [The field around an inclusion](@ref tut-field-around-inclusion)
draws that field around a pore, a hole and a spheroid.

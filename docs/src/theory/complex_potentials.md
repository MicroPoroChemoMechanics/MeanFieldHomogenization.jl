# [Complex potentials of plane elasticity](@id th-complex-potentials)

!!! info "Before this page"
    [Holomorphic functions and conformal maps](@ref th-holomorphic-functions),
    for the derivatives with respect to ``z`` and ``\bar z``, the form of
    Goursat, the identification of series on the unit circle and the conformal
    maps; [Problems of the plane](@ref th-plane-problems), for the tensors of
    the plane and the two states they stand for.

The stress of a plane problem without body force derives from a stress
function. In an isotropic medium this function is written with two holomorphic
functions of ``z=x+\mathrm{i}\,y``, the complex potentials of Kolosov and
Muskhelishvili (sections 1 to 6); in an anisotropic medium, with two
holomorphic functions of two other complex variables (sections 7 to 9). The
circular and the elliptic holes are solved in closed form in the first, by the
Cauchy integrals of Muskhelishvili, and the elliptic hole in the second. Section 10 gives the stress at
any point of the matrix around the hole, and section 11 the insulating ellipse
in an anisotropic conductor, which needs one such variable. The isotropic part follows
[Muskhelishvili](@cite muskhelishvili1977), chapters 5, 7 and 15, the
anisotropic one [Lekhnitskii](@cite lekhnitskii1981), chapters 3 and 4; their
sections and equations are quoted where they are used, the derivations being
written in the notation of this documentation.

## 1. The stress function

The plane has the coordinates ``(x,y)``, the names under which the theory of
the complex variable is usually written; the indices 1, 2 and 6 that remain on
this page are those of the compliance written as a matrix (section 7) and of the
axes of an orthotropic sheet, and in the code the components of a tensor of
TensND are indexed 1 and 2 for ``x`` and ``y``. ``\boldsymbol{\sigma}``,
``\boldsymbol{\varepsilon}`` and ``\underline{u}`` are a stress, a strain and
a displacement of the plane, and ``\partial_i`` stands for
``\partial/\partial x_i``. Without body force, equilibrium reads

```math
\partial_x\sigma_{xx}+\partial_y\sigma_{xy}=0,
\qquad
\partial_x\sigma_{xy}+\partial_y\sigma_{yy}=0 .
```

On a simply connected domain the first equation says that
``(\sigma_{xx},\sigma_{xy})=(\partial_yA,-\partial_xA)`` for some function
``A``, the second that ``(\sigma_{xy},\sigma_{yy})=(-\partial_yB,\partial_xB)``
for some ``B``; the two values of ``\sigma_{xy}`` give
``\partial_xA=\partial_yB``, so that ``A=\partial_yF`` and ``B=\partial_xF``
for a function ``F``, the stress function of Airy:

```math
\sigma_{xx}=\partial_{yy}F,\qquad\sigma_{yy}=\partial_{xx}F,\qquad\sigma_{xy}=-\partial_{xy}F
```

([Muskhelishvili](@cite muskhelishvili1977), section 29, equation (29.2)).
The strains of a displacement,
``\varepsilon_{xx}=\partial_xu_x``, ``\varepsilon_{yy}=\partial_yu_y``,
``2\varepsilon_{xy}=\partial_yu_x+\partial_xu_y``, satisfy the compatibility
equation

```math
\partial_{yy}\varepsilon_{xx}+\partial_{xx}\varepsilon_{yy}-2\,\partial_{xy}\varepsilon_{xy}=0 .
```

**Isotropic medium.** The stiffness of an isotropic medium of the plane is
``\mathbb{C}=2k\,\mathbb{J}+2\mu\,\mathbb{K}``, with ``k`` its bulk modulus of
the plane and ``\mu`` its shear modulus
([Problems of the plane](@ref th-plane-problems)). Its compliance is
``\mathbb{J}/(2k)+\mathbb{K}/(2\mu)``, that is

```math
\boldsymbol{\varepsilon}=\frac{1}{2\mu}\,\boldsymbol{\sigma}-\Bigl(\frac{1}{4\mu}-\frac{1}{4k}\Bigr)(\mathrm{tr}\,\boldsymbol{\sigma})\,\boldsymbol{1},
\qquad
\mathrm{tr}\,\boldsymbol{\sigma}=\Delta F .
```

In the compatibility equation the stress terms give
``(\partial_{yyyy}F+\partial_{xxxx}F+2\,\partial_{xxyy}F)/(2\mu)=\Delta\Delta F/(2\mu)``,
the trace terms ``-(1/(4\mu)-1/(4k))\,\Delta\Delta F``, and

```math
\Bigl(\frac{1}{4\mu}+\frac{1}{4k}\Bigr)\,\Delta\Delta F=0,
\qquad\text{hence}\qquad
\Delta\Delta F=0
```

(equation (29.4)). The moduli have disappeared: the stress of a plane problem
whose boundary conditions are forces does not depend on them, in plane strain
as in plane stress, the two states differing by the value of ``k`` only.

## 2. The potentials of an isotropic medium

By the form of Goursat
([Holomorphic functions](@ref th-holomorphic-functions),
section 3), ``F=\operatorname{Re}[\bar z\,\varphi(z)+\chi(z)]`` with two
holomorphic functions; let ``\psi=\chi'``. With
``2F=\bar z\,\varphi+z\,\overline{\varphi}+\chi+\overline{\chi}``,

```math
\partial_xF+\mathrm{i}\,\partial_yF=2\,\frac{\partial F}{\partial\bar z}=\varphi(z)+z\,\overline{\varphi'(z)}+\overline{\psi(z)} ,
```

and, since ``F`` is real,
``\partial F/\partial z=\tfrac12(\overline{\varphi}+\bar z\,\varphi'+\psi)``.
The operators ``4\,\partial^2/\partial z\,\partial\bar z=\partial_{xx}+\partial_{yy}``
and ``4\,\partial^2/\partial z^2=\partial_{xx}-\partial_{yy}-2\mathrm{i}\,\partial_{xy}``
applied to ``F`` give the stresses (equations (31.4), (32.9) and (32.10)):

```math
\sigma_{xx}+\sigma_{yy}=4\operatorname{Re}\varphi'(z),
\qquad
\sigma_{yy}-\sigma_{xx}+2\mathrm{i}\,\sigma_{xy}=2\,\bigl[\bar z\,\varphi''(z)+\psi'(z)\bigr] .
```

**Displacement.** Let ``u=u_x+\mathrm{i}\,u_y``. Its derivatives are

```math
\frac{\partial u}{\partial\bar z}=\tfrac12\,\bigl(\varepsilon_{xx}-\varepsilon_{yy}+2\mathrm{i}\,\varepsilon_{xy}\bigr),
\qquad
\frac{\partial u}{\partial z}=\tfrac12\,\bigl(\varepsilon_{xx}+\varepsilon_{yy}\bigr)+\tfrac{\mathrm{i}}{2}\,\bigl(\partial_xu_y-\partial_yu_x\bigr) .
```

By the law, the deviatoric strain is the deviatoric stress divided by
``2\mu``, and ``\sigma_{xx}-\sigma_{yy}+2\mathrm{i}\,\sigma_{xy}`` is minus the
conjugate of the second stress formula:

```math
2\mu\,\frac{\partial u}{\partial\bar z}=\tfrac12\,\bigl(\sigma_{xx}-\sigma_{yy}+2\mathrm{i}\,\sigma_{xy}\bigr)
=-\bigl[z\,\overline{\varphi''(z)}+\overline{\psi'(z)}\bigr]
=-\frac{\partial}{\partial\bar z}\bigl[z\,\overline{\varphi'(z)}+\overline{\psi(z)}\bigr] .
```

Hence ``2\mu\,u=-z\,\overline{\varphi'}-\overline{\psi}+g(z)``, with ``g``
holomorphic. The trace gives ``g``: ``\mathrm{tr}\,\boldsymbol{\varepsilon}=\mathrm{tr}\,\boldsymbol{\sigma}/(2k)=2\operatorname{Re}\varphi'/k``,
and the real part of ``2\mu\,\partial u/\partial z=g'-\overline{\varphi'}``
is ``\mu\,\mathrm{tr}\,\boldsymbol{\varepsilon}``, so that
``\operatorname{Re}g'=(1+2\mu/k)\operatorname{Re}\varphi'``. The holomorphic
function ``g'-(1+2\mu/k)\,\varphi'`` has a zero real part: it is an imaginary
constant, and ``g`` differs from ``(1+2\mu/k)\,\varphi`` by a rigid motion,
left out. With Kolosov's constant ``\kappa``,

```math
\begin{aligned}
2\mu\,(u_x+\mathrm{i}\,u_y)&=\kappa\,\varphi(z)-z\,\overline{\varphi'(z)}-\overline{\psi(z)},\\
\kappa&=\frac{k+2\mu}{k},\\
\frac{\kappa+1}{\mu}&=2\,\Bigl(\frac{1}{\mu}+\frac{1}{k}\Bigr)
\end{aligned}
```

(equation (32.1)). In plane strain ``k=\lambda+\mu`` and ``\kappa=3-4\nu``; in
plane stress ``k=E/(2(1-\nu))`` and ``\kappa=(3-\nu)/(1+\nu)`` (equations
(32.2) and (32.2′)):

```@example thpotentials
import Symbolics

let
    Symbolics.@variables E ν
    λ, G = E * ν / ((1 + ν) * (1 - 2ν)), E / (2 * (1 + ν))
    κ(k) = (k + 2G) / k
    λs = 2λ * G / (λ + 2G)                        # the λ of plane stress
    Symbolics.simplify_fractions.((κ(λ + G) - (3 - 4ν), κ(λs + G) - (3 - ν) / (1 + ν)))
end
```

**Forces on an arc.** Along an arc run from ``A`` to ``B``, of element
``\mathrm{d}z=\mathrm{d}x+\mathrm{i}\,\mathrm{d}y``, the normal on the
right of the direction of travel is
``\underline{n}\,\mathrm{d}s=(\mathrm{d}y,-\mathrm{d}x)``, and the
traction ``\boldsymbol{\sigma}\cdot\underline{n}`` is the force that the
material on the side of ``\underline{n}`` exerts across the arc. With the
stress function,
``(\boldsymbol{\sigma}\cdot\underline{n})_x\,\mathrm{d}s=\partial_{yy}F\,\mathrm{d}y+\partial_{xy}F\,\mathrm{d}x=\mathrm{d}(\partial_yF)``
and
``(\boldsymbol{\sigma}\cdot\underline{n})_y\,\mathrm{d}s=-\mathrm{d}(\partial_xF)``,
so that the resultant is

```math
X+\mathrm{i}\,Y=\int_A^B(\boldsymbol{\sigma}\cdot\underline{n})_x+\mathrm{i}\,(\boldsymbol{\sigma}\cdot\underline{n})_y\,\mathrm{d}s
=-\mathrm{i}\,\Bigl[\varphi(z)+z\,\overline{\varphi'(z)}+\overline{\psi(z)}\Bigr]_A^B
```

(section 33, equation (33.1)). An arc is free of traction if and only if
``\partial_xF`` and ``\partial_yF`` are constant along it, that is
``\varphi+z\,\overline{\varphi'}+\overline{\psi}`` is constant. These are the
conventions of [Holes given by a conformal map](@ref th-conformal-mapping),
section 3.

**The traction in complex form.** The same result follows without the
components, by the derivatives with respect to ``z`` and ``\bar z``, and it
gives at once the stress in any frame. With the complex numbers
``n=n_x+\mathrm{i}\,n_y`` of the normal and
``T=(\boldsymbol{\sigma}\cdot\underline{n})_x+\mathrm{i}\,(\boldsymbol{\sigma}\cdot\underline{n})_y``
of the traction, expanding the products shows that

```math
T=\frac12\Bigl[(\sigma_{xx}+\sigma_{yy})\,n+(\sigma_{xx}-\sigma_{yy}+2\mathrm{i}\,\sigma_{xy})\,\bar n\Bigr] .
```

By the stress function, ``\sigma_{xx}+\sigma_{yy}=4\,\partial^2F/\partial z\,\partial\bar z``
and ``\sigma_{xx}-\sigma_{yy}+2\mathrm{i}\,\sigma_{xy}=-4\,\partial^2F/\partial\bar z^2``.
On the arc, ``n=-\mathrm{i}\,\mathrm{d}z/\mathrm{d}s``, so that
``\bar n=\mathrm{i}\,\mathrm{d}\bar z/\mathrm{d}s``, and

```math
\begin{aligned}
T&=-2\mathrm{i}\,\Bigl[\frac{\partial^2F}{\partial z\,\partial\bar z}\,\frac{\mathrm{d}z}{\mathrm{d}s}
+\frac{\partial^2F}{\partial\bar z^2}\,\frac{\mathrm{d}\bar z}{\mathrm{d}s}\Bigr]\\
&=-2\mathrm{i}\,\frac{\mathrm{d}}{\mathrm{d}s}\Bigl(\frac{\partial F}{\partial\bar z}\Bigr),\\
\varphi(z)+z\,\overline{\varphi'(z)}+\overline{\psi(z)}&=\mathrm{i}\int^{s}T\,\mathrm{d}s+\text{const},
\end{aligned}
```

the equation above integrated along the arc (Muskhelishvili's equation (32.6)).

**The stress in Cartesian, polar and principal components.** Muskhelishvili
writes ``\Phi=\varphi'`` and ``\Psi=\psi'``; this page keeps the capital letters
for the potentials in the variable of a map (section 4) and writes the
derivatives. The traction on the facets normal to ``\underline{e}_y`` and to
``\underline{e}_x`` gives (equations (32.7) and (32.8))

```math
\sigma_{xx}+\mathrm{i}\,\sigma_{xy}=\varphi'+\overline{\varphi'}-z\,\overline{\varphi''}-\overline{\psi'},
\qquad
\sigma_{yy}-\mathrm{i}\,\sigma_{xy}=\varphi'+\overline{\varphi'}+z\,\overline{\varphi''}+\overline{\psi'} .
```

In a frame turned by an angle ``\theta``, the formula for ``T`` holds with the
components in that frame and the normal multiplied by
``\mathrm{e}^{-\mathrm{i}\theta}``: the trace is unchanged and
``\sigma_{xx}-\sigma_{yy}+2\mathrm{i}\,\sigma_{xy}`` is multiplied by
``\mathrm{e}^{-2\mathrm{i}\theta}``. In the polar frame at
``z=r\,\mathrm{e}^{\mathrm{i}\theta}``, the conjugate reads (equations (39.4) and
(39.5))

```math
\sigma_{rr}+\sigma_{\theta\theta}=4\operatorname{Re}\varphi'(z),
\qquad
\sigma_{\theta\theta}-\sigma_{rr}+2\mathrm{i}\,\sigma_{r\theta}=2\,\bigl[\bar z\,\varphi''(z)+\psi'(z)\bigr]\,\mathrm{e}^{2\mathrm{i}\theta},
```

```math
\begin{aligned}
\sigma_{rr}-\mathrm{i}\,\sigma_{r\theta}&=\varphi'+\overline{\varphi'}-\mathrm{e}^{2\mathrm{i}\theta}\,\bigl(\bar z\,\varphi''+\psi'\bigr),\\
\sigma_{\theta\theta}+\mathrm{i}\,\sigma_{r\theta}&=\varphi'+\overline{\varphi'}+\mathrm{e}^{2\mathrm{i}\theta}\,\bigl(\bar z\,\varphi''+\psi'\bigr) .
\end{aligned}
```

In the frame ``(\underline{e}_{\mathrm{I}},\underline{e}_{\mathrm{II}})`` of the
principal directions, turned by ``\alpha`` from ``\underline{e}_x``, the shear
vanishes and ``\sigma_{\mathrm{II}}-\sigma_{\mathrm{I}}=2\,\mathrm{e}^{2\mathrm{i}\alpha}\,(\bar z\,\varphi''+\psi')``
is real: the principal stresses and their directions are

```math
\begin{aligned}
\sigma_{\mathrm{I},\mathrm{II}}&=2\operatorname{Re}\varphi'(z)\pm\bigl\lvert\bar z\,\varphi''(z)+\psi'(z)\bigr\rvert,\\
\mathrm{e}^{2\mathrm{i}\alpha}\,\bigl(\bar z\,\varphi''(z)+\psi'(z)\bigr)&=-\bigl\lvert\bar z\,\varphi''(z)+\psi'(z)\bigr\rvert .
\end{aligned}
```

## 3. What the potentials leave free, and their behavior at infinity

The stress does not change when ``\varphi`` is replaced by
``\varphi+\mathrm{i}\,Cz+\gamma`` and ``\psi`` by ``\psi+\gamma'``, with
``C`` real and ``\gamma``, ``\gamma'`` complex: ``\varphi'`` gains an
imaginary constant and ``\varphi''``, ``\psi'`` are unchanged. The
displacement changes by
``\bigl[(\kappa+1)\,\mathrm{i}\,Cz+\kappa\gamma-\overline{\gamma'}\bigr]/(2\mu)``,
a rigid motion (section 34, equations (34.4) to (34.12)).

**Outside a hole.** The domain is no longer simply connected and the potentials
may take another value after one turn around the hole. The stresses and the
displacement are single-valued, and so are ``\varphi'`` and ``\psi'``
([Muskhelishvili](@cite muskhelishvili1977), section 35): a term
``c\log z`` in ``\varphi'``, with ``c`` real for its real part to be
single-valued, would add ``2\pi\mathrm{i}\,(\kappa+1)\,c\,z`` to
``2\mu\,(u_x+\mathrm{i}\,u_y)`` after one turn. Only the terms in ``1/z``
of ``\varphi'`` and ``\psi'`` then make ``\varphi`` and ``\psi`` multi-valued
([Holomorphic functions and conformal maps](@ref th-holomorphic-functions),
section 5): ``\varphi=A\log z+\varphi_*``, ``\psi=B\log z+\psi_*``, with
``\varphi_*``, ``\psi_*`` single-valued. After one counterclockwise turn
around the hole, ``\varphi`` increases by ``2\pi\mathrm{i}A``,
``\overline{\psi}`` by ``\overline{2\pi\mathrm{i}B}=-2\pi\mathrm{i}\,\overline{B}``,
and ``z\,\overline{\varphi'}`` not at all. The displacement is single-valued:

```math
\kappa\,2\pi\mathrm{i}A+2\pi\mathrm{i}\,\overline{B}=0,
\qquad
\overline{B}=-\kappa A ,
```

and the resultant of the forces that the matrix exerts across the contour,
the normal pointing into the matrix, is
``X+\mathrm{i}\,Y=-\mathrm{i}\,(2\pi\mathrm{i}A+2\pi\mathrm{i}\kappa A)=2\pi(1+\kappa)A``.
The two potentials are single-valued if and only if no resultant force is
applied to the hole, which is the case of a free hole. With the force
``-(X+\mathrm{i}\,Y)`` applied to the matrix, written ``X+\mathrm{i}\,Y`` by
[Muskhelishvili](@cite muskhelishvili1977), the two logarithmic terms are
``-\frac{X+\mathrm{i}\,Y}{2\pi(1+\kappa)}\log z`` in ``\varphi`` and
``\frac{\kappa\,(X-\mathrm{i}\,Y)}{2\pi(1+\kappa)}\log z`` in ``\psi``
(equations (36.4) and (36.5)).

**At infinity.** Let the stress tend to a uniform remote stress
``\boldsymbol{\Sigma}``. The potentials of a free hole are then

```math
\begin{aligned}
\varphi(z)&=\Gamma\,z+\varphi_0(z),\\
\psi(z)&=\Gamma'\,z+\psi_0(z),\\
\Gamma&=\frac{\Sigma_{xx}+\Sigma_{yy}}{4},\\
\Gamma'&=\frac{\Sigma_{yy}-\Sigma_{xx}}{2}+\mathrm{i}\,\Sigma_{xy},
\end{aligned}
```

with ``\varphi_0``, ``\psi_0`` holomorphic outside the hole and bounded at
infinity: the stress formulas give ``4\operatorname{Re}\Gamma=\Sigma_{xx}+\Sigma_{yy}``
and ``2\Gamma'=\Sigma_{yy}-\Sigma_{xx}+2\mathrm{i}\,\Sigma_{xy}``, and the
imaginary part of ``\Gamma``, a rotation at infinity, is set to zero with the
constant ``C`` (equations (36.4) to (36.10)). With the principal stresses
``\Sigma_{\mathrm{I}}``, ``\Sigma_{\mathrm{II}}`` at infinity, the first at
the angle ``\alpha`` from ``\underline{e}_x``, the principal form of the
previous section gives
``\Gamma=(\Sigma_{\mathrm{I}}+\Sigma_{\mathrm{II}})/4`` and
``\Gamma'=(\Sigma_{\mathrm{II}}-\Sigma_{\mathrm{I}})\,\mathrm{e}^{-2\mathrm{i}\alpha}/2``.

## 4. In the variable of a conformal map

The outside of the hole is the image of the outside of the unit disk by
``z=\omega(\zeta)``. In the variable ``\zeta`` the potentials are written with
capital letters, as in [Holes given by a conformal map](@ref th-conformal-mapping),
section 3:

```math
\Phi(\zeta)=\varphi(\omega(\zeta)),
\qquad
\Psi(\zeta)=\psi(\omega(\zeta)),
\qquad
\varphi'(z)=\frac{\Phi'(\zeta)}{\omega'(\zeta)},
\qquad
\psi'(z)=\frac{\Psi'(\zeta)}{\omega'(\zeta)} ,
```

and, differentiating once more,
``\varphi''(z)=\bigl(\Phi''\omega'-\Phi'\omega''\bigr)/\omega'^3``.

**Stress in the curvilinear frame.** In a frame turned by ``\alpha`` the trace
is unchanged and
``\sigma_{yy}-\sigma_{xx}+2\mathrm{i}\,\sigma_{xy}`` is multiplied by
``\mathrm{e}^{2\mathrm{i}\alpha}`` (a shear ``\tau`` gives
``2\mathrm{i}\,\tau`` before and ``2\mathrm{i}\,\tau\,\mathrm{e}^{2\mathrm{i}\alpha}``
after). The frame ``(\underline{e}_\rho,\underline{e}_\theta)`` of the map has
``\mathrm{e}^{2\mathrm{i}\alpha}=\zeta^2\,\omega'(\zeta)^2/(\rho^2\,\lvert\omega'(\zeta)\rvert^2)=\zeta^2\,\omega'(\zeta)/(\rho^2\,\overline{\omega'(\zeta)})``
([Holomorphic functions](@ref th-holomorphic-functions), section 6), and
``\bar z=\overline{\omega(\zeta)}``:

```math
\begin{aligned}
&\sigma_{\rho\rho}+\sigma_{\theta\theta}=4\operatorname{Re}\frac{\Phi'(\zeta)}{\omega'(\zeta)},\\
&\sigma_{\theta\theta}-\sigma_{\rho\rho}+2\mathrm{i}\,\sigma_{\rho\theta}\\
&\quad=\frac{2\zeta^2}{\rho^2\,\overline{\omega'(\zeta)}}\,\Bigl[\overline{\omega(\zeta)}\,\frac{\Phi''(\zeta)\,\omega'(\zeta)-\Phi'(\zeta)\,\omega''(\zeta)}{\omega'(\zeta)^2}+\Psi'(\zeta)\Bigr] .
\end{aligned}
```

[Muskhelishvili](@cite muskhelishvili1977) writes the same formulas with the
derivatives ``\varphi'(z)`` and ``\psi'(z)`` as unknowns (section 50,
equations (50.8) to (50.10)).

**The free contour.** The contour is the image of the circle
``\zeta=\sigma=\mathrm{e}^{\mathrm{i}\theta}``. It is free when
``\varphi+z\,\overline{\varphi'}+\overline{\psi}`` is constant on it; the
constant is put in ``\psi`` (section 3). On the circle
``\bar\sigma=1/\sigma``, so that
``\overline{\omega(\sigma)}=\bar\omega(1/\sigma)``, with ``\bar\omega`` the
function of conjugate coefficients, and the conjugate of the condition
(equation (51.1)) reads

```math
\overline{\Phi(\sigma)}+F(\sigma)+\Psi(\sigma)=0,
\qquad
F(\zeta)=\bar\omega(1/\zeta)\,\frac{\Phi'(\zeta)}{\omega'(\zeta)} .
```

On the contour the normal is ``\underline{e}_\rho`` and
``\sigma_{\rho\rho}=\sigma_{\rho\theta}=0``: the only stress is the hoop stress
``\sigma_{tt}=\sigma_{\theta\theta}``, on the facet normal to the tangent
``\underline{t}=\underline{e}_\theta``,

```math
\sigma_{tt}(\theta)=4\operatorname{Re}\frac{\Phi'(\sigma)}{\omega'(\sigma)} .
```

The potential ``\Phi`` is fixed by conditions on forces, which do not
involve the moduli: neither does ``\sigma_{tt}``. It is what
[`contour_stress`](@ref)`(hole, Σ, θ)` computes, positive in tension, for a
map of any number of terms
([Holes given by a conformal map](@ref th-conformal-mapping), section 9).

![The contour of a hole run counterclockwise, with its tangent and its normal at a point, the hoop stress on the facet normal to the tangent, and the remote stress](../assets/theory/contour_stress.svg)

## 5. The circular and the elliptic holes, by Cauchy integrals

The free contour of section 4 couples ``\Phi`` and ``\Psi`` on the circle.
[Muskhelishvili](@cite muskhelishvili1977) separates them with the Cauchy
integrals of [Holomorphic functions](@ref th-holomorphic-functions), sections 5
and 6: each term of the condition is the boundary value of a function
holomorphic on one side of the circle, whose integral is known without
computing it (section 82). The method is unfolded here for the ellipse, of
which the circle is a particular case.

**The map and the boundary condition.** The map is
``\omega(\zeta)=\zeta+m/\zeta`` with ``\lvert m\rvert<1``, real or complex, the
size ``R`` being 1 (Muskhelishvili's equation (82.1) with ``R=1``): the
contour is the ellipse of semi-axes ``1+\lvert m\rvert`` and
``1-\lvert m\rvert``, turned by ``\arg(m)/2``, and the circle for ``m=0``. Let
the forces given on the contour be ``f=\mathrm{i}\int T\,\mathrm{d}s``
(section 2), of zero resultant, and the stress tend to
``\boldsymbol{\Sigma}`` at infinity. By section 3, with the constants
fixed there and ``\Phi_0(\infty)=0``,

```math
\Phi(\zeta)=\Gamma\,\zeta+\Phi_0(\zeta),
\qquad
\Psi(\zeta)=\Gamma'\,\zeta+\Psi_0(\zeta),
```

``\Phi_0`` and ``\Psi_0`` holomorphic outside the circle ``\gamma``, including
at infinity. On the circle ``\bar\sigma=1/\sigma``, so that
``\overline{\omega'(\sigma)}=1-\bar m\,\sigma^2`` and
``\overline{\omega(\sigma)}=1/\sigma+\bar m\,\sigma``. The condition of
section 2, ``\varphi+z\,\overline{\varphi'}+\overline{\psi}=f``, written with
``\varphi'(z)=\Phi'(\zeta)/\omega'(\zeta)``, and its conjugate read
(equation (82.2))

```math
\begin{aligned}
\Phi(\sigma)+\frac{\sigma^2+m}{\sigma\,(1-\bar m\,\sigma^2)}\,\overline{\Phi'(\sigma)}+\overline{\Psi(\sigma)}&=f(\sigma),\\
\overline{\Phi(\sigma)}+\frac{\sigma\,(1+\bar m\,\sigma^2)}{\sigma^2-m}\,\Phi'(\sigma)+\Psi(\sigma)&=\overline{f(\sigma)} .
\end{aligned}
```

Substituting ``\Phi`` and ``\Psi``, the terms in ``\Gamma`` and ``\Gamma'``
are known and pass to the right-hand side: ``\Phi_0`` and ``\Psi_0`` satisfy the
same conditions with ``f`` replaced by (equation (82.8), with ``\Gamma`` real)

```math
f_0(\sigma)=f(\sigma)-\Gamma\,\sigma-\Gamma\,\frac{\sigma^2+m}{\sigma\,(1-\bar m\,\sigma^2)}-\frac{\overline{\Gamma'}}{\sigma} .
```

**The first potential.** Multiply the first condition by
``\frac{1}{2\pi\mathrm{i}}\frac{1}{\sigma-\zeta}`` and integrate over
``\gamma``, ``\zeta`` being outside. The three terms on the left are boundary
values of functions of known holomorphy:

- ``\Phi_0`` is holomorphic outside and zero at infinity: its integral is
  ``-\Phi_0(\zeta)``;
- ``\frac{\sigma^2+m}{\sigma\,(1-\bar m\,\sigma^2)}\,\overline{\Phi_0'(\sigma)}``
  is the boundary value of
  ``\frac{\zeta^2+m}{\zeta\,(1-\bar m\,\zeta^2)}\,\bar\Phi_0'(1/\zeta)``. Since
  ``\Phi_0'(\zeta)=-a_1/\zeta^2-2a_2/\zeta^3-\cdots``, the conjugate function
  ``\bar\Phi_0'(1/\zeta)=-\overline{a_1}\,\zeta^2-\cdots`` vanishes to the order
  two at ``0`` and cancels the pole of the fraction there; the poles
  ``\pm1/\sqrt{\bar m}`` lie outside: the function is holomorphic inside and
  its integral is zero;
- ``\overline{\Psi_0(\sigma)}`` is the boundary value of ``\bar\Psi_0(1/\zeta)``,
  holomorphic inside: its integral is zero.

Hence (equation (82.4))

```math
\Phi_0(\zeta)=-\frac{1}{2\pi\mathrm{i}}\oint_\gamma\frac{f_0(\sigma)}{\sigma-\zeta}\,\mathrm{d}\sigma .
```

**The second potential.** The second condition, integrated in the same way,
gives ``\Psi_0``. Now ``\overline{\Phi_0(\sigma)}`` is the boundary value of
``\bar\Phi_0(1/\zeta)``, holomorphic inside, of zero integral;
``\frac{\sigma(1+\bar m\sigma^2)}{\sigma^2-m}\,\Phi_0'(\sigma)`` is holomorphic
outside, its poles ``\pm\sqrt m`` being inside, and zero at infinity since
``\Phi_0'`` decays as ``1/\zeta^2``: its integral is minus its value; and
``\Psi_0`` gives ``-\Psi_0(\zeta)+\Psi_0(\infty)``. The constant
``\Psi_0(\infty)`` does not change the stress and is set to zero (section 3),
and (equation (82.5))

```math
\Psi_0(\zeta)=-\frac{1}{2\pi\mathrm{i}}\oint_\gamma\frac{\overline{f_0(\sigma)}}{\sigma-\zeta}\,\mathrm{d}\sigma
-\frac{\zeta\,(1+\bar m\,\zeta^2)}{\zeta^2-m}\,\Phi_0'(\zeta) .
```

The two potentials are thus given by two Cauchy integrals of the data, for any
forces on the contour.

**The free hole under a remote stress.** On a free contour ``f=0``, and the
integrals are those of the formulas with poles of
[Holomorphic functions](@ref th-holomorphic-functions), section 5, for
``\zeta`` outside: ``\sigma`` is holomorphic inside and gives ``0``;
``\frac{\sigma^2+m}{\sigma(1-\bar m\sigma^2)}`` is holomorphic inside except
at ``0``, where its principal part is ``m/\sigma``, and gives
``-m/\zeta``; ``1/\sigma`` gives ``-1/\zeta``. Therefore

```math
\Phi_0(\zeta)=\frac{a_1}{\zeta},
\qquad
a_1=-\overline{\Gamma'}-\Gamma\,m .
```

In the second integral, ``\overline{f_0(\sigma)}=-\Gamma/\sigma-\Gamma\,\sigma\,\frac{1+\bar m\,\sigma^2}{\sigma^2-m}-\Gamma'\sigma``:
the first term, of principal part ``-\Gamma/\sigma`` at ``0``, contributes
``-\Gamma/\zeta`` to ``\Psi_0``; the last, holomorphic inside, nothing; the
middle one, holomorphic outside except at infinity where its principal part is
``-\bar m\,\Gamma\,\sigma``, contributes
``-\Gamma\,\zeta\,\frac{1+\bar m\,\zeta^2}{\zeta^2-m}+\bar m\,\Gamma\,\zeta``.
Collecting the terms,

```math
\begin{aligned}
\Psi(\zeta)&=\Gamma'\,\zeta-\frac{\Gamma}{\zeta}+\bar m\,\Gamma\,\zeta-\frac{\zeta\,(1+\bar m\,\zeta^2)}{\zeta^2-m}\,\Bigl(\Gamma-\frac{a_1}{\zeta^2}\Bigr)\\
&=\Gamma'\,\zeta-\frac{\Gamma}{\zeta}-\frac{\bigl(\Gamma\,(1+\lvert m\rvert^2)-\bar m\,a_1\bigr)\,\zeta^2-a_1}{\zeta\,(\zeta^2-m)} ,
\end{aligned}
```

the second form after reduction to a common denominator. The same result
follows by identifying the powers of ``\sigma`` in the condition
([Holomorphic functions](@ref th-holomorphic-functions), section 6). For a
tension ``p`` in the direction at the angle ``\alpha`` from
``\underline{e}_x``, ``\boldsymbol{\Sigma}=p\,\underline{d}\otimes\underline{d}`` with
``\underline{d}=(\cos\alpha,\sin\alpha)``, ``\Gamma=p/4`` and
``\Gamma'=-\tfrac{p}{2}\,\mathrm{e}^{-2\mathrm{i}\alpha}``, and
``\Phi(\zeta)=\tfrac{p}{4}\,\bigl(\zeta+(2\mathrm{e}^{2\mathrm{i}\alpha}-m)/\zeta\bigr)``:
this is the solution of [Muskhelishvili](@cite muskhelishvili1977),
section 82a, example 1°, equation (82.2a), whose second potential, written with a
factor ``1/m``, takes the same values. The Cauchy integrals computed by the
trapezoidal rule on the circle return the two potentials, and the contour is
free:

```@example thpotentials
using MeanFieldHomogenization, TensND

tension, α, m = 1.0, 0.6, 0.4                     # a tension at the angle α; semi-axes 1.4 and 0.6
Γ, Γ′ = tension / 4, -tension / 2 * cis(-2α)
a₁ = -conj(Γ′) - Γ * m
Φ(ζ) = Γ * ζ + a₁ / ζ
dΦ(ζ) = Γ - a₁ / ζ^2
Ψ(ζ) = Γ′ * ζ - Γ / ζ - ((Γ * (1 + abs2(m)) - conj(m) * a₁) * ζ^2 - a₁) / (ζ * (ζ^2 - m))
ω(ζ) = ζ + m / ζ
dω(ζ) = 1 - m / ζ^2
f₀(σ) = -Γ * σ - Γ * (σ^2 + m) / (σ * (1 - conj(m) * σ^2)) - conj(Γ′) / σ   # free contour, f = 0
nσ = 256
σs = cis.(2π * (0:(nσ - 1)) / nσ)
cauchy(g, ζ) = sum(g(σ) * σ / (σ - ζ) for σ in σs) / nσ    # (1/2πi)∮ g(σ)/(σ - ζ) dσ
Φ₀(ζ) = -cauchy(f₀, ζ)
Ψ₀(ζ) = -cauchy(σ -> conj(f₀(σ)), ζ) - ζ * (1 + conj(m) * ζ^2) / (ζ^2 - m) * (-a₁ / ζ^2)
φ_M(ζ) = tension / 4 * (ζ + (2cis(2α) - m) / ζ)    # Muskhelishvili, equation (82.2a)
ψ_M(ζ) = -tension / 2 * (cis(-2α) * ζ + cis(2α) / (m * ζ) - (1 + m^2) * (cis(2α) - m) / m * ζ / (ζ^2 - m))
free(σ) = conj(Φ(σ)) + (1 / σ + conj(m) * σ) * dΦ(σ) / dω(σ) + Ψ(σ)   # conj(Φ) + F + Ψ
ζ = 1.7 * cis(0.3)
(abs(Φ₀(ζ) - a₁ / ζ), abs(Γ′ * ζ + Ψ₀(ζ) - Ψ(ζ)), abs(Φ(ζ) - φ_M(ζ)), abs(Ψ(ζ) - ψ_M(ζ)),
    maximum(θ -> abs(free(cis(θ))), range(0, 2π; length = 50)))
```

**The circular hole.** For ``m=0`` the map is the identity, ``\zeta=z``, and
the potentials of the free circle of unit radius are

```math
\varphi(z)=\Gamma\,z-\frac{\overline{\Gamma'}}{z},
\qquad
\psi(z)=\Gamma'\,z-\frac{2\Gamma}{z}-\frac{\overline{\Gamma'}}{z^3} ,
```

the solution that [Muskhelishvili](@cite muskhelishvili1977) obtains by series
(section 56a, example 1°). The polar formulas of section 2, with
``\varphi'=\Gamma+\overline{\Gamma'}/z^2``,
``\varphi''=-2\overline{\Gamma'}/z^3`` and
``\psi'=\Gamma'+2\Gamma/z^2+3\overline{\Gamma'}/z^4``, give the whole field. For
the tension ``p`` along ``\underline{e}_x``, ``\Gamma=p/4`` and
``\Gamma'=-p/2``, at ``z=r\,\mathrm{e}^{\mathrm{i}\theta}``:

```math
\begin{aligned}
\sigma_{rr}+\sigma_{\theta\theta}&=p-\frac{2p\cos2\theta}{r^2},\\
\sigma_{\theta\theta}-\sigma_{rr}+2\mathrm{i}\,\sigma_{r\theta}
&=-p\,\mathrm{e}^{2\mathrm{i}\theta}+\frac{p}{r^2}-p\,\mathrm{e}^{-2\mathrm{i}\theta}\Bigl(\frac{3}{r^4}-\frac{2}{r^2}\Bigr),
\end{aligned}
```

that is the solution of Kirsch,

```math
\begin{aligned}
\sigma_{rr}&=\frac p2\Bigl(1-\frac1{r^2}\Bigr)+\frac p2\Bigl(1-\frac4{r^2}+\frac3{r^4}\Bigr)\cos2\theta,\\
\sigma_{\theta\theta}&=\frac p2\Bigl(1+\frac1{r^2}\Bigr)-\frac p2\Bigl(1+\frac3{r^4}\Bigr)\cos2\theta,\\
\sigma_{r\theta}&=-\frac p2\Bigl(1+\frac2{r^2}-\frac3{r^4}\Bigr)\sin2\theta .
\end{aligned}
```

On the contour ``\sigma_{rr}=\sigma_{r\theta}=0`` and
``\sigma_{\theta\theta}=p\,(1-2\cos2\theta)``: ``3p`` across the tension,
``-p`` along it. The field of [`matrix_stress`](@ref), projected on the polar
frame, is that of Kirsch:

```@example thpotentials
kirsch_polar(r, θ) = (tension / 2 * (1 - 1 / r^2) + tension / 2 * (1 - 4 / r^2 + 3 / r^4) * cos(2θ),
    tension / 2 * (1 + 1 / r^2) - tension / 2 * (1 + 3 / r^4) * cos(2θ),
    -tension / 2 * (1 + 2 / r^2 - 3 / r^4) * sin(2θ))
along_x = Tens([tension 0.0; 0.0 0.0])
polar_error = maximum(Iterators.product((1.0, 1.3, 2.5), (0.2, 1.1, 2.6))) do (r, θ)
    S = canonical_components(matrix_stress(ConformalHole(()), along_x, [r * cos(θ), r * sin(θ)]))
    eᵣ, e_θ = [cos(θ), sin(θ)], [-sin(θ), cos(θ)]
    maximum(abs, (eᵣ' * S * eᵣ, e_θ' * S * e_θ, eᵣ' * S * e_θ) .- kirsch_polar(r, θ))
end
```

**Hoop stress.** On the contour (section 4)
``\sigma_{tt}=4\operatorname{Re}\bigl[(\Gamma\sigma^2-a_1)/(\sigma^2-m)\bigr]``.
For the tension at the angle ``\alpha`` and a real ``m``, the numerator and the
denominator multiplied by ``\bar\sigma^2-m``, with
``\lvert\sigma^2-m\rvert^2=1-2m\cos2\theta+m^2``,

```math
\sigma_{tt}(\theta)=p\,\frac{1-m^2+2m\cos2\alpha-2\cos2(\theta-\alpha)}{1-2m\cos2\theta+m^2}
```

(section 82a, after equation (82.2a)). The ellipse has the semi-axes
``a=1+m`` along ``\underline{e}_x`` and ``b=1-m``.

- Pulled across its major axis, ``\alpha=\pi/2``, the stress at the end of the
  major axis, ``\theta=0``, is ``p\,(3+m)/(1-m)=p\,(1+2a/b)``, the factor of
  Inglis; at the end of the minor axis it is ``-p``.
- The circle, ``m=0``, has ``\sigma_{tt}=p\,(1-2\cos2(\theta-\alpha))``:
  ``3p`` across the tension, ``-p`` along it.
- When ``m\to1`` the ellipse flattens into a slit and the stress at its ends,
  ``p\,(3+m)/(1-m)``, is unbounded. The map with ``m=1`` has no area and is
  refused by [`ConformalHole`](@ref); the crack is treated as such in
  [Crack opening displacement and compliance](@ref th-cod-tensors).

```@example thpotentials
hole = ConformalHole((m,))
cα, sα = cos(α), sin(α)
Σ = tension * Tens([cα^2 cα*sα; cα*sα sα^2])
θs = range(0, π; length = 7)
hoop(θ) = tension * (1 - m^2 + 2m * cos(2α) - 2cos(2(θ - α))) / (1 - 2m * cos(2θ) + m^2)
a, b = 1 + m, 1 - m
(maximum(abs, contour_stress(hole, Σ, θs) .- hoop.(θs)),
    contour_stress(hole, Tens([0.0 0.0; 0.0 1.0]), [0.0, π / 2]), (1 + 2a / b, -1.0))
```

## 6. The mean strain of the elliptic hole

On the free contour the condition of section 4 turns the displacement into
``2\mu\,(u_x+\mathrm{i}\,u_y)=(\kappa+1)\,\Phi(\sigma)``. The contour is run
counterclockwise, the hole on the left; its normal pointing out of the hole is
``(n_x+\mathrm{i}\,n_y)\,\mathrm{d}s=-\mathrm{i}\,\mathrm{d}z``. With
``u=u_x+\mathrm{i}\,u_y`` and ``n=n_x+\mathrm{i}\,n_y``, the mean strain of the
hole,
``\boldsymbol{\varepsilon}^{c}=\frac{1}{\lvert\Omega\rvert}\oint\tfrac12(\underline{u}\otimes\underline{n}+\underline{n}\otimes\underline{u})\,\mathrm{d}s``,
has ``\lvert\Omega\rvert(\varepsilon^{c}_{xx}+\varepsilon^{c}_{yy})=\operatorname{Re}\oint u\,\bar n\,\mathrm{d}s``
and ``\lvert\Omega\rvert(\varepsilon^{c}_{xx}-\varepsilon^{c}_{yy}+2\mathrm{i}\,\varepsilon^{c}_{xy})=\oint u\,n\,\mathrm{d}s``.
The two integrals are residues at ``\sigma=0``, with
``\mathrm{d}\bar\sigma=-\mathrm{d}\sigma/\sigma^2``:

```math
\oint u\,\bar n\,\mathrm{d}s=\frac{\kappa+1}{2\mu}\,\mathrm{i}\oint\Bigl(\Gamma\sigma+\frac{a_1}{\sigma}\Bigr)\bigl(1-\bar m\,\sigma^2\bigr)\,\mathrm{d}\bar\sigma
=\frac{(\kappa+1)\,\pi}{\mu}\,\bigl(\Gamma-\bar m\,a_1\bigr),
```

```math
\oint u\,n\,\mathrm{d}s=-\frac{\kappa+1}{2\mu}\,\mathrm{i}\oint\Bigl(\Gamma\sigma+\frac{a_1}{\sigma}\Bigr)\Bigl(1-\frac{m}{\sigma^2}\Bigr)\,\mathrm{d}\sigma
=\frac{(\kappa+1)\,\pi}{\mu}\,\bigl(a_1-\Gamma\,m\bigr) .
```

With ``\lvert\Omega\rvert=\pi(1-\lvert m\rvert^2)`` and ``a_1``,

```math
\begin{aligned}
\varepsilon^{c}_{xx}+\varepsilon^{c}_{yy}&=\frac{\kappa+1}{\mu\,(1-\lvert m\rvert^2)}\,\Bigl(\Gamma\,(1+\lvert m\rvert^2)+\operatorname{Re}(m\,\Gamma')\Bigr),\\
\varepsilon^{c}_{xx}-\varepsilon^{c}_{yy}+2\mathrm{i}\,\varepsilon^{c}_{xy}&=-\frac{\kappa+1}{\mu\,(1-\lvert m\rvert^2)}\,\bigl(\overline{\Gamma'}+2m\,\Gamma\bigr) .
\end{aligned}
```

For a real ``m``, with ``a=1+m``, ``b=1-m`` and ``1-m^2=ab``, these are

```math
\begin{aligned}
\varepsilon^{c}_{xx}&=\frac{\kappa+1}{8\mu}\Bigl[\Bigl(1+\frac{2b}{a}\Bigr)\Sigma_{xx}-\Sigma_{yy}\Bigr],\\
\varepsilon^{c}_{yy}&=\frac{\kappa+1}{8\mu}\Bigl[\Bigl(1+\frac{2a}{b}\Bigr)\Sigma_{yy}-\Sigma_{xx}\Bigr],\\
\varepsilon^{c}_{xy}&=\frac{\kappa+1}{8\mu}\,\frac{(a+b)^2}{ab}\,\Sigma_{xy} .
\end{aligned}
```

The mean strain of the hole per unit remote stress is its compliance
contribution ``\mathbb{H}``, per unit area of the hole, and
``\mathbb{A}=\mathbb{H}:\mathbb{C}`` is its strain concentration tensor. The
elastic constants enter through ``(\kappa+1)/\mu=2\,(1/\mu+1/k)`` only. The
closed form and the package agree:

```@example thpotentials
k, μ = 1.9, 0.7                                   # bulk and shear moduli of the plane
κ = (k + 2μ) / k
c = iso_stiffness(Val(2), k, μ)
H = canonical_components(inverse_property_contribution(hole, 0 * c, c))
closed = (κ + 1) / (8μ) .* (1 + 2b / a, -1, 1 + 2a / b, (a + b)^2 / (2a * b))   # H₁₂₁₂ = ε₁₂/(2Σxy)
maximum(abs, (H[1, 1, 1, 1], H[2, 2, 1, 1], H[2, 2, 2, 2], H[1, 2, 1, 2]) .- closed)
```

A map with more terms is solved in the same way, the identification giving a
linear system on the coefficients ``a_k``:
[Holes given by a conformal map](@ref th-conformal-mapping).

## 7. An anisotropic medium: the characteristic equation

The compliance of an anisotropic medium of the plane is written in the
engineering form

```math
\begin{aligned}
\varepsilon_{xx}&=a_{11}\sigma_{xx}+a_{12}\sigma_{yy}+a_{16}\sigma_{xy},\\
\varepsilon_{yy}&=a_{12}\sigma_{xx}+a_{22}\sigma_{yy}+a_{26}\sigma_{xy},\\
2\varepsilon_{xy}&=a_{16}\sigma_{xx}+a_{26}\sigma_{yy}+a_{66}\sigma_{xy} .
\end{aligned}
```

The Kelvin–Mandel matrix ``\boldsymbol{M}`` of the compliance, on
``(11,22,\sqrt2\,12)``, relates ``(\varepsilon_{xx},\varepsilon_{yy},\sqrt2\,\varepsilon_{xy})``
to ``(\sigma_{xx},\sigma_{yy},\sqrt2\,\sigma_{xy})``, so that

```math
\begin{aligned}
a_{11}&=M_{11},& a_{22}&=M_{22},& a_{12}&=M_{12},\\
a_{66}&=2M_{33},& a_{16}&=\sqrt2\,M_{13},& a_{26}&=\sqrt2\,M_{23} .
\end{aligned}
```

These are the compliances of the tensor of the plane, whether it comes from
plane strain or from plane stress; [Lekhnitskii](@cite lekhnitskii1981) writes
``\beta_{ij}`` for those of plane strain and ``a_{ij}`` for those of a plate
(section 26).

**Compatibility.** The stress function of section 1 holds whatever the
medium. Substituting
``(\sigma_{xx},\sigma_{yy},\sigma_{xy})=(\partial_{yy}F,\partial_{xx}F,-\partial_{xy}F)``
in the law and the strains in the compatibility equation,

```math
a_{22}\,\partial_{xxxx}F-2a_{26}\,\partial_{xxxy}F+(2a_{12}+a_{66})\,\partial_{xxyy}F-2a_{16}\,\partial_{xyyy}F+a_{11}\,\partial_{yyyy}F=0
```

(section 26, equation (26.3), without body force). A function
``F=f(x+\mu\,y)`` has ``\partial_{xxxx}F=f''''``,
``\partial_{xxxy}F=\mu f''''``, …, ``\partial_{yyyy}F=\mu^4f''''``; it is a
solution if and only if ``\mu`` is a root of the characteristic equation

```math
l(\mu)=a_{11}\mu^4-2a_{16}\mu^3+(2a_{12}+a_{66})\mu^2-2a_{26}\mu+a_{22}=0
```

(section 20, equation (20.7)).

**No root is real.** The stress of ``F=f(x+\mu y)`` is
``f''\,(\mu^2,1,-\mu)``, and for this stress the energy density in the
engineering form,
``a_{11}\sigma_{xx}^2+2a_{12}\sigma_{xx}\sigma_{yy}+a_{22}\sigma_{yy}^2+2a_{16}\sigma_{xx}\sigma_{xy}+2a_{26}\sigma_{yy}\sigma_{xy}+a_{66}\sigma_{xy}^2``,
is ``f''^2\,l(\mu)``. For a real ``\mu`` the stress
``(\mu^2,1,-\mu)`` is real and nonzero, and a positive definite compliance
gives ``l(\mu)>0``: the four roots are complex. The coefficients being real,
they are two pairs of conjugates; ``\mu_1`` and ``\mu_2`` denote the two of
positive imaginary part.

**The isotropic medium** has ``a_{11}=a_{22}=1/(4k)+1/(4\mu)``,
``a_{12}=1/(4k)-1/(4\mu)``, ``a_{66}=1/\mu``, ``a_{16}=a_{26}=0``, so that
``2a_{12}+a_{66}=2a_{11}`` and ``l(\mu)=a_{11}\,(\mu^2+1)^2``: the double root
``\mu_1=\mu_2=\mathrm{i}``, for which ``x+\mu y=z``. The isotropic theory
is the degenerate case of the anisotropic one.

For an orthotropic sheet turned in the plane, the roots of the companion
matrix of ``l`` and, as one largest deviation, ``l`` at a root, the energy at a
real ``\mu`` against ``l``, and the sum ``s`` and the product ``p`` of the two
roots kept (section 9) against the pair of the package:

```@example thpotentials
using LinearAlgebra

# an orthotropic sheet of Young's moduli E₁, E₂, shear modulus G and Poisson's
# ratio ν₁ (under a stress along its first axis), that axis at the angle γ from e₁
sheet(E₁, E₂, G, ν₁, γ) = TensOrtho(inv([1/E₁ -ν₁/E₁ 0; -ν₁/E₁ 1/E₂ 0; 0 0 1/(2G)]), Basis(γ))
C₀ = sheet(1.0, 0.3, 0.12, 0.25, 0.4)
M = TensND.mandel(inv(C₀), CanonicalBasis{2, Float64}())
a₁₁, a₂₂, a₁₂, a₆₆, a₁₆, a₂₆ = M[1, 1], M[2, 2], M[1, 2], 2M[3, 3], √2 * M[1, 3], √2 * M[2, 3]
l(μ) = a₁₁ * μ^4 - 2a₁₆ * μ^3 + (2a₁₂ + a₆₆) * μ^2 - 2a₂₆ * μ + a₂₂
energy(μ) = (σ = [μ^2, 1, -√2 * μ]; σ' * M * σ)   # (σxx, σyy, √2 σxy)
companion = [0 0 0 -a₂₂/a₁₁; 1 0 0 2a₂₆/a₁₁; 0 1 0 -(2a₁₂ + a₆₆)/a₁₁; 0 0 1 2a₁₆/a₁₁]
μ₁, μ₂ = filter(μ -> imag(μ) > 0, eigvals(companion))
s, p = characteristic_pair(C₀)
round.((μ₁, μ₂); digits = 4), maximum(abs, (l(μ₁), l(0.7) - energy(0.7), s - (μ₁ + μ₂), p - μ₁ * μ₂))
```

## 8. The potentials of an anisotropic medium

The operator of the compatibility equation factors as the characteristic
polynomial does: with ``D_k=\partial_y-\mu_k\,\partial_x``,

```math
a_{22}\,\partial_{xxxx}-\dots+a_{11}\,\partial_{yyyy}=a_{11}\,D_1\,D_2\,\overline{D}_1\,\overline{D}_2,
\qquad
\overline{D}_k=\partial_y-\overline{\mu_k}\,\partial_x
```

([Lekhnitskii](@cite lekhnitskii1981) factors in the same way, in section 20,
the operator of order six of generalized plane strain). Let ``z_k=x+\mu_ky``. Since
``\operatorname{Im}\mu_k\ne0``, ``z_k`` and ``\bar z_k`` are independent
variables, and ``\partial_x=\partial/\partial z_k+\partial/\partial\bar z_k``,
``\partial_y=\mu_k\,\partial/\partial z_k+\overline{\mu_k}\,\partial/\partial\bar z_k``:
``D_k=(\overline{\mu_k}-\mu_k)\,\partial/\partial\bar z_k``. A function
annihilated by ``D_k`` is a holomorphic function of ``z_k``, and
``D_kf(z_j)=(\mu_j-\mu_k)\,f'(z_j)`` does not vanish for ``j\ne k``. Integrating
the four first-order equations one after the other, when
``\mu_1\ne\mu_2``, every real solution on a simply connected domain is

```math
F=2\operatorname{Re}\bigl[F_1(z_1)+F_2(z_2)\bigr],
\qquad
z_k=x+\mu_ky
```

(section 26, equations (26.4) and (26.5)). With Lekhnitskii's potentials
``\Phi_k=F_k'``, functions of ``z_k`` whose index distinguishes them from the
``\Phi`` of sections 4 to 6, and
``\partial_xz_k=1``, ``\partial_yz_k=\mu_k``, the derivatives of ``F`` and the
stresses are (equations (26.7) to (26.9))

```math
\partial_xF=2\operatorname{Re}\bigl[\Phi_1+\Phi_2\bigr],
\qquad
\partial_yF=2\operatorname{Re}\bigl[\mu_1\Phi_1+\mu_2\Phi_2\bigr],
```

```math
\begin{aligned}
\sigma_{xx}&=2\operatorname{Re}\bigl[\mu_1^2\Phi_1'+\mu_2^2\Phi_2'\bigr],\\
\sigma_{yy}&=2\operatorname{Re}\bigl[\Phi_1'+\Phi_2'\bigr],\\
\sigma_{xy}&=-2\operatorname{Re}\bigl[\mu_1\Phi_1'+\mu_2\Phi_2'\bigr] .
\end{aligned}
```

**Displacement.** By the law,
``\partial_xu_x=\varepsilon_{xx}=2\operatorname{Re}\sum_k(a_{11}\mu_k^2+a_{12}-a_{16}\mu_k)\,\Phi_k'``,
and ``\partial_x\Phi_k(z_k)=\Phi_k'``: integrating in ``x``,
``u_x=2\operatorname{Re}\sum_kp_k\Phi_k+f(y)``. Likewise
``\partial_yu_y=\varepsilon_{yy}=2\operatorname{Re}\sum_k(a_{12}\mu_k^2+a_{22}-a_{26}\mu_k)\,\Phi_k'``
and ``\partial_y\Phi_k(z_k)=\mu_k\Phi_k'``: ``u_y=2\operatorname{Re}\sum_kq_k\Phi_k+g(x)``,
with

```math
\begin{aligned}
u_x&=2\operatorname{Re}\bigl[p_1\Phi_1+p_2\Phi_2\bigr],\\
u_y&=2\operatorname{Re}\bigl[q_1\Phi_1+q_2\Phi_2\bigr],\\
p_k&=a_{11}\mu_k^2+a_{12}-a_{16}\mu_k,\\
q_k&=a_{12}\mu_k+\frac{a_{22}}{\mu_k}-a_{26}
\end{aligned}
```

(equations (26.10) and (26.11)), ``\mu_k`` being nonzero. The two
integrations agree with the third strain: ``\partial_yu_x+\partial_xu_y``
equals ``2\operatorname{Re}\sum_k(\mu_kp_k+q_k)\,\Phi_k'+f'(y)+g'(x)``,
the law asks for ``2\operatorname{Re}\sum_k(a_{16}\mu_k^2+a_{26}-a_{66}\mu_k)\,\Phi_k'``,
and

```math
\mu_kp_k+q_k-\bigl(a_{16}\mu_k^2+a_{26}-a_{66}\mu_k\bigr)=\frac{l(\mu_k)}{\mu_k}=0 ,
```

so that ``f'(y)+g'(x)=0``: ``f'`` and ``-g'`` are one constant, a rigid
rotation, left out with the translations.

**Free contour.** The traction on an arc is ``\mathrm{d}(\partial_yF)`` and
``-\mathrm{d}(\partial_xF)`` as in section 2, which used equilibrium only: a
contour is free when ``2\operatorname{Re}[\Phi_1+\Phi_2]`` and
``2\operatorname{Re}[\mu_1\Phi_1+\mu_2\Phi_2]`` are constant on it
(equation (26.12)).

The identity above, and the four that section 9 uses, with symbols:

```@example thpotentials
identities = let
    Symbolics.@variables a₁₁ a₂₂ a₁₂ a₆₆ a₁₆ a₂₆ μ μ₁ μ₂
    l(μ) = a₁₁ * μ^4 - 2a₁₆ * μ^3 + (2a₁₂ + a₆₆) * μ^2 - 2a₂₆ * μ + a₂₂
    pₖ(μ) = a₁₁ * μ^2 + a₁₂ - a₁₆ * μ
    qₖ(μ) = a₁₂ * μ + a₂₂ / μ - a₂₆
    s, p = μ₁ + μ₂, μ₁ * μ₂
    (
        μ * pₖ(μ) + qₖ(μ) - (a₁₆ * μ^2 + a₂₆ - a₆₆ * μ) - l(μ) / μ,
        pₖ(μ₁) - pₖ(μ₂) - (μ₁ - μ₂) * (a₁₁ * s - a₁₆),
        μ₁ * pₖ(μ₂) - μ₂ * pₖ(μ₁) - (μ₁ - μ₂) * (a₁₂ - a₁₁ * p),
        qₖ(μ₁) - qₖ(μ₂) - (μ₁ - μ₂) * (a₁₂ - a₂₂ / p),
        μ₁ * qₖ(μ₂) - μ₂ * qₖ(μ₁) - (μ₁ - μ₂) * (a₂₂ * s / p - a₂₆),
    )
end
Symbolics.expand.(Symbolics.simplify_fractions.(identities))
```

## [9. The elliptic hole in an anisotropic matrix](@id th-lekhnitskii-ellipse)

### The affine images of an ellipse

The variable ``z_k=(x+\operatorname{Re}\mu_k\,y)+\mathrm{i}\,\operatorname{Im}\mu_k\,y``
is an affine image of the plane, which keeps the orientation since
``\operatorname{Im}\mu_k>0``. The contour of the map
``\zeta+m/\zeta`` is ``z=\sigma+m\,\bar\sigma``, that is

```math
x=\operatorname{Re}(\xi\,\bar\sigma),\qquad y=\operatorname{Re}(\eta\,\bar\sigma),
\qquad
\xi=1+m,\qquad\eta=\mathrm{i}\,(1-m),
```

``\xi=(1+\operatorname{Re}m)+\mathrm{i}\operatorname{Im}m`` and
``\eta=\operatorname{Im}m+\mathrm{i}\,(1-\operatorname{Re}m)``; for a real
``m``, ``x=a\cos\theta`` and ``y=b\sin\theta`` with ``a=1+m``,
``b=1-m``. With ``\operatorname{Re}w=(w+\bar w)/2``, the point
``z_k=x+\mu_ky`` of the contour is

```math
z_k=\alpha_k\,\sigma+\frac{\beta_k}{\sigma},
\qquad
\alpha_k=\frac{\overline{\xi}+\mu_k\,\overline{\eta}}{2},
\qquad
\beta_k=\frac{\xi+\mu_k\,\eta}{2} .
```

Each affine image of the ellipse is again an ellipse, the image of the unit
circle of a plane ``\zeta_k`` by ``z_k=\alpha_k\,\zeta_k+\beta_k/\zeta_k``,
which maps the outside of the disk on the outside of that ellipse
(``\lvert\beta_k\rvert<\lvert\alpha_k\rvert``, the orientation being kept), and
**on the contour ``\zeta_1=\zeta_2=\sigma``**: the point ``\sigma`` of the
circle is sent by the three maps on the three images of one point of the
contour ([Lekhnitskii](@cite lekhnitskii1981), section 30, equations (30.3),
(30.5), (30.6) and (30.9)). The conditions of the free contour, written at that
point, are then series of the one variable ``\sigma``.

![An ellipse of the physical plane and its affine images in the planes of z₁ and z₂, each the image of the unit circle, one point of the circle being sent on the three corresponding points](../assets/theory/affine_ellipses.svg)

This is special to the ellipse: for a map with ``N\ge2`` terms the point
``z_k`` of the contour holds the powers ``\overline{m_j}\,\sigma^{j}``,
``2\le j\le N``, the function of ``\sigma`` that describes the affine
contour is no longer a map of the outside of the disk, and a point of the
circle no longer gives the same point of the contour in the three planes; the
conditions cannot then be matched power by power with finite sums
([Holes given by a conformal map](@ref th-conformal-mapping), section 10). A
[`ConformalHole`](@ref) with more than one term is refused in an anisotropic
matrix of the plane.

### The potentials of the free hole

Under a remote stress ``\boldsymbol{\Sigma}``, the uniform field has
``F^0=\tfrac12(\Sigma_{xx}y^2+\Sigma_{yy}x^2)-\Sigma_{xy}xy``, and on
the contour

```math
\partial_xF^0=\Sigma_{yy}x-\Sigma_{xy}y=-2\operatorname{Re}(c_1\bar\sigma),
\qquad
\partial_yF^0=\Sigma_{xx}y-\Sigma_{xy}x=-2\operatorname{Re}(c_2\bar\sigma),
```

```math
c_1=\frac{\Sigma_{xy}\,\eta-\Sigma_{yy}\,\xi}{2},
\qquad
c_2=\frac{\Sigma_{xy}\,\xi-\Sigma_{xx}\,\eta}{2} .
```

The perturbation is sought as ``\Phi_k=B_k/\zeta_k``, single-valued, with a
stress that vanishes at infinity. On the contour ``\zeta_k=\sigma`` and
``1/\sigma=\bar\sigma``, so that ``\partial_xF=2\operatorname{Re}[(B_1+B_2-c_1)\,\bar\sigma]``
and ``\partial_yF=2\operatorname{Re}[(\mu_1B_1+\mu_2B_2-c_2)\,\bar\sigma]``.
They are constant on the contour if and only if the coefficients of
``\bar\sigma`` vanish:

```math
B_1+B_2=c_1,
\qquad
\mu_1B_1+\mu_2B_2=c_2,
\qquad
B_1=\frac{c_2-\mu_2c_1}{\mu_1-\mu_2},
\qquad
B_2=\frac{\mu_1c_1-c_2}{\mu_1-\mu_2} .
```

A potential with more powers of ``\zeta_k`` would meet, power by power, the same
system with a zero right-hand side: the solution is unique. This is
equation (30.15) of [Lekhnitskii](@cite lekhnitskii1981), whose coefficients
``\overline{a_1}`` and ``\overline{b_1}`` are ``c_1`` and ``c_2`` for the
tension of his equations (30.21) to (30.23). The determinant of the system is
``\mu_1-\mu_2``, which vanishes for an isotropic matrix; Lekhnitskii leaves
the case of equal parameters aside, the stress function having then another
form (section 26, after equation (26.6), and section 30, after
equation (30.17)).

### Without dividing by ``\mu_1-\mu_2``

Every quantity that follows is symmetric in ``(\mu_1,\mu_2)``, hence a function
of their sum and of their product,

```math
s=\mu_1+\mu_2,
\qquad
p=\mu_1\mu_2 ,
```

and the divisions by ``\mu_1-\mu_2`` cancel exactly. The displacement added by
the hole is, on the contour, ``u_x=2\operatorname{Re}(U\bar\sigma)`` and
``u_y=2\operatorname{Re}(V\bar\sigma)``, with ``U=p_1B_1+p_2B_2`` and
``V=q_1B_1+q_2B_2``. Substituting ``B_1``, ``B_2``,

```math
\begin{aligned}
(\mu_1-\mu_2)\,U&=c_2\,(p_1-p_2)+c_1\,(\mu_1p_2-\mu_2p_1),\\
(\mu_1-\mu_2)\,V&=c_2\,(q_1-q_2)+c_1\,(\mu_1q_2-\mu_2q_1),
\end{aligned}
```

and the four differences are divisible by ``\mu_1-\mu_2`` (section 8, checked
with symbols):

```math
p_1-p_2=(\mu_1-\mu_2)(a_{11}s-a_{16}),
\qquad
\mu_1p_2-\mu_2p_1=(\mu_1-\mu_2)(a_{12}-a_{11}p),
```

```math
q_1-q_2=(\mu_1-\mu_2)\Bigl(a_{12}-\frac{a_{22}}{p}\Bigr),
\qquad
\mu_1q_2-\mu_2q_1=(\mu_1-\mu_2)\Bigl(\frac{a_{22}\,s}{p}-a_{26}\Bigr) .
```

Hence

```math
U=c_2\,(a_{11}s-a_{16})+c_1\,(a_{12}-a_{11}p),
\qquad
V=c_2\,\Bigl(a_{12}-\frac{a_{22}}{p}\Bigr)+c_1\,\Bigl(\frac{a_{22}\,s}{p}-a_{26}\Bigr) .
```

### The mean strain of the hole

The uniform field contributes its own strain to the mean strain of the hole;
the perturbation adds
``\Delta\boldsymbol{\varepsilon}=\frac{1}{\lvert\Omega\rvert}\oint\tfrac12(\underline{u}\otimes\underline{n}+\underline{n}\otimes\underline{u})\,\mathrm{d}s``,
with ``\underline{n}\,\mathrm{d}s=(\mathrm{d}y,-\mathrm{d}x)``,
``\mathrm{d}x/\mathrm{d}\theta=\operatorname{Im}(\xi\bar\sigma)`` and
``\mathrm{d}y/\mathrm{d}\theta=\operatorname{Im}(\eta\bar\sigma)``. The
integrals are those of products
``\oint\operatorname{Re}(P\bar\sigma)\operatorname{Im}(Q\bar\sigma)\,\mathrm{d}\theta=\pi\operatorname{Im}(\overline{P}Q)``,
and ``\lvert\Omega\rvert=\pi(1-\lvert m\rvert^2)``:

```math
\Delta\varepsilon_{xx}=\frac{2\operatorname{Im}(\overline{U}\eta)}{1-\lvert m\rvert^2},
\qquad
\Delta\varepsilon_{yy}=-\frac{2\operatorname{Im}(\overline{V}\xi)}{1-\lvert m\rvert^2},
\qquad
\Delta\varepsilon_{xy}=\frac{\operatorname{Im}(\overline{V}\eta)-\operatorname{Im}(\overline{U}\xi)}{1-\lvert m\rvert^2} .
```

Linear in ``\boldsymbol{\Sigma}``, ``\Delta\boldsymbol{\varepsilon}=\Delta\mathbb{H}:\boldsymbol{\Sigma}``;
the mean strain of the hole is ``(\mathbb{C}_0^{-1}+\Delta\mathbb{H}):\boldsymbol{\Sigma}``,
and its strain concentration tensor is

```math
\mathbb{A}=\mathbb{I}+\Delta\mathbb{H}:\mathbb{C}_0 .
```

### The stress on the contour

On the contour ``\zeta_k=\sigma``, and the derivative of ``\Phi_k`` with
respect to ``z_k`` is the ratio of the derivatives with respect to
``\theta``: with ``(x',y')=(\operatorname{Im}(\xi\bar\sigma),\operatorname{Im}(\eta\bar\sigma))``,
the tangent ``\mathrm{d}(x,y)/\mathrm{d}\theta``,

```math
\Phi_k'(z_k)=\frac{-B_k\,\sigma^{-2}\,\mathrm{i}\sigma}{x'+\mu_ky'}=\frac{-\mathrm{i}\,B_k\,\bar\sigma}{x'+\mu_ky'} .
```

The product of the two denominators is
``Q=x'^2+s\,x'y'+p\,y'^2``. Over this common denominator, the
numerators of the stress formulas of section 8 combine through
``B_1+B_2=c_1``, ``\mu_1B_1+\mu_2B_2=c_2`` and
``\mu_1^2B_1+\mu_2^2B_2=s\,c_2-p\,c_1``; for instance
``B_1(x'+\mu_2y')+B_2(x'+\mu_1y')=c_1(x'+s\,y')-c_2y'``. With

```math
\begin{aligned}
N_0&=c_2y'-c_1(x'+s\,y'),\\
N_1&=-c_2x'-c_1p\,y',\\
N_2&=-c_2(s\,x'+p\,y')+c_1p\,x',
\end{aligned}
```

the stress on the contour is

```math
\sigma_{yy}=\Sigma_{yy}+2\operatorname{Re}\frac{\mathrm{i}\bar\sigma N_0}{Q},
\qquad
\sigma_{xy}=\Sigma_{xy}-2\operatorname{Re}\frac{\mathrm{i}\bar\sigma N_1}{Q},
\qquad
\sigma_{xx}=\Sigma_{xx}+2\operatorname{Re}\frac{\mathrm{i}\bar\sigma N_2}{Q} ,
```

and the hoop stress is ``\sigma_{tt}=\underline{t}\cdot\boldsymbol{\sigma}\cdot\underline{t}``,
``\underline{t}`` the unit tangent. It depends on the matrix through ``(s,p)``
only. With the roots of section 7, the stress computed from ``\Phi_k'`` leaves
the contour free, and its hoop component is what
[`contour_stress`](@ref)`(hole, Σ, θ, C₀)` returns, for an ellipse turned in the
plane:

```@example thpotentials
m = 0.25 - 0.15im                                 # an ellipse turned in the plane
hole = ConformalHole((m,))
Σxx, Σyy, Σxy = 0.8, 1.3, -0.45
ξ, η = 1 + m, im * (1 - m)
c₁, c₂ = (Σxy * η - Σyy * ξ) / 2, (Σxy * ξ - Σxx * η) / 2
B₁, B₂ = (c₂ - μ₂ * c₁) / (μ₁ - μ₂), (μ₁ * c₁ - c₂) / (μ₁ - μ₂)
function contour_point(θ)                         # stress and tangent at σ = e^{iθ}
    σ̄ = cis(-θ)
    x′, y′ = imag(ξ * σ̄), imag(η * σ̄)
    Φ₁′, Φ₂′ = -im * B₁ * σ̄ / (x′ + μ₁ * y′), -im * B₂ * σ̄ / (x′ + μ₂ * y′)
    σxx = Σxx + 2real(μ₁^2 * Φ₁′ + μ₂^2 * Φ₂′)
    σyy = Σyy + 2real(Φ₁′ + Φ₂′)
    σxy = Σxy - 2real(μ₁ * Φ₁′ + μ₂ * Φ₂′)
    return σxx, σyy, σxy, x′, y′
end
θs = range(0, 2π; length = 9)[1:8]
traction = map(θs) do θ
    σxx, σyy, σxy, x′, y′ = contour_point(θ)
    hypot(σxx * y′ - σxy * x′, σxy * y′ - σyy * x′)   # σ·n ds/dθ
end
hoop_roots = map(θs) do θ
    σxx, σyy, σxy, x′, y′ = contour_point(θ)
    (σxx * x′^2 + 2σxy * x′ * y′ + σyy * y′^2) / (x′^2 + y′^2)
end
Σ = Tens([Σxx Σxy; Σxy Σyy])
maximum(traction), maximum(abs, hoop_roots .- contour_stress(hole, Σ, θs, C₀))
```

The symmetric ``U`` and ``V`` equal their definitions, and the mean strain of
the formulas above is that of the concentration tensor of the package, which
also agrees with the route through the Hill tensor of the ellipse turned by
``\arg(m)/2``:

```@example thpotentials
pₖ(μ) = a₁₁ * μ^2 + a₁₂ - a₁₆ * μ
qₖ(μ) = a₁₂ * μ + a₂₂ / μ - a₂₆
U = c₂ * (a₁₁ * s - a₁₆) + c₁ * (a₁₂ - a₁₁ * p)
V = c₂ * (a₁₂ - a₂₂ / p) + c₁ * (a₂₂ * s / p - a₂₆)
area = 1 - abs2(m)
Δε = [2imag(conj(U) * η) / area, -2imag(conj(V) * ξ) / area, √2 * (imag(conj(V) * η) - imag(conj(U) * ξ)) / area]
A = gradient_gradient_concentration(hole, 0 * C₀, C₀)
E = M * [Σxx, Σyy, √2 * Σxy]                      # strain of the matrix, (xx, yy, √2 xy)
A_hill = gradient_gradient_concentration(Ellipsoid(1 + abs(m), 1 - abs(m); angle = angle(m) / 2), 0 * C₀, C₀)
(abs(U - pₖ(μ₁) * B₁ - pₖ(μ₂) * B₂), abs(V - qₖ(μ₁) * B₁ - qₖ(μ₂) * B₂),
    maximum(abs, TensND.mandel(A, CanonicalBasis{2, Float64}()) * E - E - Δε),
    maximum(abs, canonical_components(A) - canonical_components(A_hill)))
```

### The isotropic limit

An isotropic matrix has ``s=2\mathrm{i}`` and ``p=-1``. Then
``Q=(x'+\mathrm{i}\,y')^2``, the square of the derivative of the point
``z`` of the contour, which does not vanish: the expressions of ``U``, ``V``
and of the contour stress are regular there, while ``B_1`` and ``B_2`` are
not. They give back the solution of section 5. An orthotropic tensor whose
constants are those of an isotropic one goes through the formulas of this
section and gives the stress of the isotropic matrix; and the derivative of
the stress at the tip with respect to one of its constants is the same whether
the pair ``(s,p)`` is computed in closed form or by the Newton iteration below:

```@example thpotentials
using ForwardDiff

iso = TensOrtho(2.0, 2.0, 1.0, 0.5, Basis(0.3))   # C₁₁ = C₂₂ and C₆₆ = (C₁₁ - C₁₂)/2: isotropic
ellipse, pull = ConformalHole((0.4,)), Tens([0.0 0.0; 0.0 1.0])
tip(C) = contour_stress(ellipse, pull, 0.0, C)
structured(c) = TensOrtho(c, 2.0, 1.0, 0.5, CanonicalBasis{2, Float64}())
generic(c) = TensND.from_mandel(TensND.mandel(structured(c), CanonicalBasis{2, Float64}()))
(characteristic_pair(iso),
    maximum(abs, contour_stress(ellipse, pull, θs, iso) .- contour_stress(ellipse, pull, θs)),
    ForwardDiff.derivative(tip ∘ structured, 2.0), ForwardDiff.derivative(tip ∘ generic, 2.0))
```

### The characteristic pair

The pair ``(s,p)`` is computed from the compliances, without the roots
themselves when the matrix has a symmetry.

- **Orthotropic or square, in its own axes**, ``a_{16}=a_{26}=0`` and ``l`` is
  biquadratic: its roots ``\mu^2`` have the product ``a_{22}/a_{11}`` and the
  sum ``-(2a_{12}+a_{66})/a_{11}``. They are either two negative numbers
  ``-\beta_1^2``, ``-\beta_2^2``, and the roots kept are
  ``\mathrm{i}\beta_1``, ``\mathrm{i}\beta_2``, or a conjugate pair, and the
  roots kept are ``\mu_1`` and ``-\overline{\mu_1}``. In both cases
  ``p=-\lvert\mu_1\mu_2\rvert`` and
  ``s^2=\mu_1^2+\mu_2^2+2p``:

  ```math
  p=-\sqrt{\frac{a_{22}}{a_{11}}},
  \qquad
  s=\mathrm{i}\,\sqrt{\frac{2a_{12}+a_{66}}{a_{11}}+2\sqrt{\frac{a_{22}}{a_{11}}}} ,
  ```

  the radicand being positive since ``a_{12}>-\sqrt{a_{11}a_{22}}``.
- **Turned axes.** Let the axes of the material be turned by the angle
  ``\gamma`` from those of the problem, so that
  ``x'=x\cos\gamma+y\sin\gamma`` and
  ``y'=-x\sin\gamma+y\cos\gamma`` are the coordinates in the axes of the
  material. Then
  ``x'+\mu'y'=(\cos\gamma-\mu'\sin\gamma)\,(x+\mu\,y)`` with

  ```math
  \mu=\frac{\mu'\cos\gamma+\sin\gamma}{\cos\gamma-\mu'\sin\gamma} ,
  ```

  a real homography of determinant 1, which keeps the upper half-plane. For the
  sum and the product of the two roots, with
  ``d=\cos^2\gamma-s'\cos\gamma\sin\gamma+p'\sin^2\gamma``, the product of the
  two denominators,

  ```math
  \begin{aligned}
  s&=\frac{s'\,(\cos^2\gamma-\sin^2\gamma)+2\cos\gamma\sin\gamma\,(1-p')}{d},\\
  p&=\frac{p'\cos^2\gamma+s'\cos\gamma\sin\gamma+\sin^2\gamma}{d} .
  \end{aligned}
  ```

  These closed forms accept symbols.
- **Any other anisotropy.** The quartic divided by ``a_{11}`` is
  ``(\mu^2-s\mu+p)(\mu^2-\bar s\mu+\bar p)``; identifying the coefficients,

  ```math
  \operatorname{Re}s=\frac{a_{16}}{a_{11}},
  \qquad
  \lvert s\rvert^2+2\operatorname{Re}p=\frac{2a_{12}+a_{66}}{a_{11}},
  \qquad
  \operatorname{Re}(s\,\bar p)=\frac{a_{26}}{a_{11}},
  \qquad
  \lvert p\rvert^2=\frac{a_{22}}{a_{11}} .
  ```

  The last three equations on ``(\operatorname{Im}s,\operatorname{Re}p,\operatorname{Im}p)``
  are solved by Newton's method, started from the roots of the companion
  matrix; the iteration compares values, and accepts numbers only.

The roots kept never meet their conjugates: the factors
``\mu^2-s\mu+p`` and ``\mu^2-\bar s\mu+\bar p`` have no common root, so that
their resultant, to which the Jacobian of the identification is proportional,
does not vanish. The pair ``(s,p)`` is then a smooth function of the
compliances, at isotropy as elsewhere, although the roots ``\mu_1``, ``\mu_2``
themselves meet there: derivatives by automatic differentiation go through.
The closed forms against the roots of section 7:

```@example thpotentials
E₁, E₂, G, ν₁ = 1.0, 0.3, 0.12, 0.25
pair(γ) = characteristic_pair(sheet(E₁, E₂, G, ν₁, γ))
s′, p′ = pair(0.0)
γ = 0.4
d = cos(γ)^2 - s′ * cos(γ) * sin(γ) + p′ * sin(γ)^2
turned = ((s′ * (cos(γ)^2 - sin(γ)^2) + 2cos(γ) * sin(γ) * (1 - p′)) / d, (p′ * cos(γ)^2 + s′ * cos(γ) * sin(γ) + sin(γ)^2) / d)
(abs(s′ - im * sqrt(E₁ / G - 2ν₁ + 2sqrt(E₁ / E₂))), abs(p′ + sqrt(E₁ / E₂)),
    abs(turned[1] - (μ₁ + μ₂)), abs(turned[2] - μ₁ * μ₂))
```

### Lekhnitskii's orthotropic plate

[Lekhnitskii](@cite lekhnitskii1981) (section 31) writes the plate in its axes
with Young's moduli ``E_1`` and ``E_2``, shear modulus ``G`` and Poisson's ratio
``\nu_1``, so that ``a_{11}=1/E_1``, ``a_{22}=1/E_2``,
``a_{12}=-\nu_1/E_1`` and ``a_{66}=1/G``, and uses two real parameters
(equation (31.1)), written here ``k_{\mathrm{L}}`` and ``n_{\mathrm{L}}``:

```math
k_{\mathrm{L}}=\sqrt{\frac{E_1}{E_2}}=-p,
\qquad
n_{\mathrm{L}}=\sqrt{2k_{\mathrm{L}}+\frac{E_1}{G}-2\nu_1}=-\mathrm{i}\,s .
```

For an ellipse of semi-axes ``a`` along ``\underline{e}_x`` and ``b<a``, pulled
by ``p_0`` along its minor axis, his equations (31.13) to (31.16) give the
stress at the end of the major axis, ``\theta=0``, and at the end of the minor
one, ``\theta=\pi/2``:

| axis ``E_1`` of the plate | ``\sigma_{tt}(0)/p_0`` | ``\sigma_{tt}(\pi/2)/p_0`` |
| :--- | :--- | :--- |
| along the major axis | ``1+(a/b)\,n_{\mathrm{L}}/k_{\mathrm{L}}`` | ``-k_{\mathrm{L}}`` |
| along the minor axis | ``1+(a/b)\,n_{\mathrm{L}}`` | ``-1/k_{\mathrm{L}}`` |

An isotropic plate, ``k_{\mathrm{L}}=1`` and ``n_{\mathrm{L}}=2``, gives back
``1+2a/b`` and ``-1``. The formulas of this section give the four values:

```@example thpotentials
kL, nL = sqrt(E₁ / E₂), sqrt(2sqrt(E₁ / E₂) + E₁ / G - 2ν₁)
ab = 2.0                                          # a/b
ellipse = ConformalHole(((ab - 1) / (ab + 1),))
along = contour_stress(ellipse, pull, [0.0, π / 2], sheet(E₁, E₂, G, ν₁, 0.0))
across = contour_stress(ellipse, pull, [0.0, π / 2], sheet(E₁, E₂, G, ν₁, π / 2))
along .- (1 + ab * nL / kL, -kL), across .- (1 + ab * nL, -1 / kL)
```

## [10. The stress in the matrix](@id th-matrix-stress)

The distance over which the stress comes back to the remote one decides
whether a neighboring hole, an edge or a crack feels the hole. This section
gives the stress at any point of the matrix, around a hole of any map in an
isotropic matrix and around the ellipse in an anisotropic one; it is what
[`matrix_stress`](@ref)`(hole, Σ, x)` computes. The potentials are those of
sections 4 to 9; the two ways of evaluating them below, which keep their
digits far from the hole and at isotropy, are written for this package.

### An isotropic matrix, any map

The map is ``\omega(\zeta)=\zeta+\sum_{k=1}^{N}m_k\,\zeta^{-k}`` and the first
potential of the free hole is the finite sum
``\Phi(\zeta)=\Gamma\,\zeta+\sum_{k=1}^{N}a_k\,\zeta^{-k}``
([Holes given by a conformal map](@ref th-conformal-mapping), section 3). With
``t=1/\zeta``, which stays in the unit disk while ``\zeta`` runs over the
matrix, the derivatives of ``\Phi`` and of ``\omega`` are two polynomials of
degree ``N+1``,

```math
\begin{aligned}
\Phi'(\zeta)&=A(t)=\Gamma-\sum_{k=1}^{N}k\,a_k\,t^{k+1},\\
\omega'(\zeta)&=D(t)=1-\sum_{k=1}^{N}k\,m_k\,t^{k+1},\\
D(0)&=1 .
\end{aligned}
```

**The second potential.** On the circle
``\overline{\Phi(\sigma)}=\bar\Phi(1/\sigma)``, with
``\bar\Phi(1/\zeta)=\Gamma/\zeta+\sum_k\overline{a_k}\,\zeta^{k}`` (``\Gamma``
is real, section 3), and the condition of the free contour of section 4 reads
``\Psi(\sigma)=G(\sigma)``, where

```math
G(\zeta)=-\bar\Phi(1/\zeta)-\bar\omega(1/\zeta)\,\frac{\Phi'(\zeta)}{\omega'(\zeta)} .
```

``G`` is a rational function, whose poles are ``0`` and the zeros of
``\omega'``, which lie inside the unit disk: ``\omega'`` does not vanish
outside it ([Holes given by a conformal map](@ref th-conformal-mapping),
section 2). ``G-\Psi`` is then holomorphic outside the disk, continuous up to
the circle, and zero on it: each of its coefficients, an integral over the
circle ([Holomorphic functions and conformal maps](@ref th-holomorphic-functions),
section 4), vanishes, and the condition, written on the circle, holds in the
whole matrix:

```math
\Psi(\zeta)=-\bar\Phi(1/\zeta)-\bar\omega(1/\zeta)\,\frac{\Phi'(\zeta)}{\omega'(\zeta)},
\qquad
\lvert\zeta\rvert\ge1 .
```

**A form without cancellation.** The two terms of this expression hold the
powers ``\zeta,\dots,\zeta^N``, which cancel but for ``\Gamma'\zeta``.
Computed as written, far from the hole, the result is the difference of terms
of size ``\lvert\zeta\rvert^N``: for ``N=31`` at ``\lvert\zeta\rvert=3`` the
rounding is multiplied by ``3^{31}\approx6\cdot10^{14}``, and one significant
digit is left at best.
The cancellation is carried out on the coefficients instead. With
``\bar\omega(1/\zeta)=t+\sum_k\overline{m_k}\,t^{-k}=E(t)/t^N``,

```math
E(t)=t^{N+1}+\sum_{k=1}^{N}\overline{m_k}\,t^{N-k} ,
```

let ``C(t)=\sum_{j=0}^{N-1}C_j\,t^j`` be the first ``N`` terms of the power
series of ``E\,A/D`` at ``t=0``. Since ``D(0)=1``, the product ``D\,C``
reproduces ``E\,A`` up to ``t^{N-1}`` when, with ``(EA)_j`` and ``D_i`` the
coefficients of the polynomials ``E\,A`` and ``D``,

```math
C_j=(EA)_j-\sum_{i=1}^{j}D_i\,C_{j-i},\qquad j=0,\dots,N-1 .
```

The polynomial ``E\,A-D\,C`` then has no term below ``t^N``, and
``Q(t)=(E\,A-D\,C)/t^N`` is a polynomial:

```math
\bar\omega(1/\zeta)\,\frac{\Phi'(\zeta)}{\omega'(\zeta)}=\frac{E(t)\,A(t)}{t^N\,D(t)}=\frac{C(t)}{t^N}+\frac{Q(t)}{D(t)} .
```

The first term holds the powers ``\zeta^1`` to ``\zeta^N``; the second is a
power series of ``t`` that converges on the closed disk, the zeros of ``D``
lying outside it. In ``G`` the positive powers of ``\zeta`` are therefore

```math
-\sum_{k=1}^{N}\overline{a_k}\,\zeta^{k}-\frac{C(t)}{t^N}=-\sum_{k=1}^{N}\bigl(\overline{a_k}+C_{N-k}\bigr)\,\zeta^{k},
```

and ``\Psi`` has the single one ``\Gamma'\zeta``: the equations
``\overline{a_k}+C_{N-k}=-\Gamma'\,\delta_{k1}`` are the linear system of
[Holes given by a conformal map](@ref th-conformal-mapping), section 3, whose
coefficients ``c_k`` of the positive powers of ``F`` are the ``C_{N-k}`` here.
What is left is

```math
\Psi(\zeta)=\Gamma'\,\zeta-\Gamma\,t-\frac{Q(t)}{D(t)},
\qquad
t=\frac{1}{\zeta},
```

in which every polynomial is evaluated at ``\lvert t\rvert\le1``.

**The stress.** With ``\mathrm{d}/\mathrm{d}\zeta=-t^2\,\mathrm{d}/\mathrm{d}t``
and a division by ``\omega'=D``, the derivatives with respect to ``z`` are,
the primes on ``A``, ``D`` and ``Q`` denoting derivatives with respect to
``t``,

```math
\begin{aligned}
\varphi'(z)&=\frac{A}{D},\\
\varphi''(z)&=-t^2\,\frac{A'D-A\,D'}{D^3},\\
\psi'(z)&=\frac{1}{D}\,\Bigl[\Gamma'+t^2\,\Bigl(\Gamma+\frac{Q'D-Q\,D'}{D^2}\Bigr)\Bigr],
\end{aligned}
```

and section 2 gives
``\sigma_{xx}+\sigma_{yy}=4\operatorname{Re}\varphi'(z)`` and
``\sigma_{yy}-\sigma_{xx}+2\mathrm{i}\,\sigma_{xy}=2\,[\bar z\,\varphi''(z)+\psi'(z)]``.

**The point.** A point ``z=x+\mathrm{i}\,y`` is given; its variable
``\zeta`` solves ``\omega(\zeta)=z``, that is

```math
\zeta^{N+1}-z\,\zeta^{N}+\sum_{k=1}^{N}m_k\,\zeta^{N-k}=0 .
```

The map is one-to-one from the outside of the disk onto the matrix: a point of
the matrix has exactly one root outside the disk, the root of largest modulus,
and a point of the hole has none, which [`matrix_stress`](@ref) refuses with a
`DomainError`. The roots are those of the companion matrix, refined by
Newton's method on ``\omega(\zeta)=z``; the choice of the root compares
moduli, and the function takes numbers and dual numbers, not symbols.

**The circle.** ``N=1``, ``m_1=0``, under a unit pull along
``\underline{e}_y``: ``\Gamma=1/4``, ``\Gamma'=1/2``, ``a_1=-1/2``, and
``\Psi(\zeta)=\zeta/2-1/(2\zeta)-1/(2\zeta^3)``. At the point ``(r,0)``,
``\varphi'=1/4+1/(2r^2)``, ``\varphi''=-1/r^3`` and
``\psi'=1/2+1/(2r^2)+3/(2r^4)``, so that

```math
\sigma_{xx}=\frac{3}{2r^2}-\frac{3}{2r^4},
\qquad
\sigma_{yy}=1+\frac{1}{2r^2}+\frac{3}{2r^4},
\qquad
\sigma_{xy}=0 ,
```

the solution of Kirsch on the line normal to the pull: ``3`` at the edge,
``1+1/8+3/32`` at ``r=2``. A collection of points gives a collection of
tensors:

```@example thpotentials
kirsch(r) = (3 / (2r^2) - 3 / (2r^4), 1 + 1 / (2r^2) + 3 / (2r^4))   # (σxx, σyy) at (r, 0)
circle = ConformalHole(())
rs = [1.0, 1.5, 3.0, 10.0]
stresses = matrix_stress(circle, pull, [[r, 0.0] for r in rs])
maximum(abs, [canonical_components(S)[i, i] - kirsch(r)[i] for (S, r) in zip(stresses, rs), i in 1:2])
```

For the square of three terms of [`polygon_map`](@ref), under the remote
stress of section 9: on the contour the traction vanishes and the hoop
stress is that of [`contour_stress`](@ref); far from the hole the deviation
from ``\boldsymbol{\Sigma}``, multiplied by the square of the distance, tends
to a constant, with three terms and with thirty (a map of degree 119):

```@example thpotentials
square = ConformalHole(polygon_map(4, 3)...)
ωₛ(ζ) = ζ + sum(mₖ * ζ^(-k) for (k, mₖ) in pairs(square.coefficients))
dωₛ(ζ) = 1 - sum(k * mₖ * ζ^(-k - 1) for (k, mₖ) in pairs(square.coefficients))
edge = map(θs) do θ
    z, dz = ωₛ(cis(θ)), im * cis(θ) * dωₛ(cis(θ))  # the point of the contour and its derivative in θ
    t = [real(dz), imag(dz)] / abs(dz)          # the unit tangent
    S = canonical_components(matrix_stress(square, Σ, [real(z), imag(z)]))
    max(norm(S * [t[2], -t[1]]), abs(transpose(t) * S * t - contour_stress(square, Σ, θ)))
end
fine = ConformalHole(polygon_map(4, 30)...)
far = [norm(canonical_components(matrix_stress(h, Σ, [r, r]) - Σ)) * r^2 for h in (square, fine), r in (10.0, 100.0, 1000.0)]
maximum(edge), round.(far; digits = 4)
```

The stress satisfies equilibrium: with the Jacobian of
``(\sigma_{xx},\sigma_{yy},\sqrt2\,\sigma_{xy})`` with respect to
``(x,y)``, by dual numbers, the two components of
``\operatorname{div}\boldsymbol{\sigma}`` vanish:

```@example thpotentials
stress_divergence(stress, x) = (J = ForwardDiff.jacobian(stress, x); (J[1, 1] + J[3, 2] / √2, J[3, 1] / √2 + J[2, 2]))
maximum(abs, stress_divergence(x -> TensND.mandel(matrix_stress(square, Σ, x)), [1.5, 0.8]))
```

### An anisotropic matrix, the ellipse

The potentials ``\Phi_k=B_k/\zeta_k`` of section 9 hold in the whole matrix.
At a point ``(x,y)`` the variable ``\zeta_k`` is that of the map
``z_k=\alpha_k\,\zeta_k+\beta_k/\zeta_k`` of the plane of ``z_k``, found in each
plane separately: ``\zeta_1=\zeta_2`` on the contour only.

**The point.** ``\alpha_k\zeta_k^2-z_k\,\zeta_k+\beta_k=0`` has two roots of
product ``\beta_k/\alpha_k``, of modulus less than 1; the map being one-to-one
outside the disk, a point of the matrix has one root outside it,

```math
\zeta_k=\frac{z_k+R_k}{2\alpha_k},
\qquad
R_k^2=z_k^2-4\alpha_k\beta_k,
```

``R_k`` taken on the branch of the larger ``\lvert z_k+R_k\rvert``. The other
root is ``(z_k-R_k)/(2\alpha_k)=\beta_k/(\alpha_k\zeta_k)``, hence
``\alpha_k\zeta_k-\beta_k/\zeta_k=R_k``. A point of the hole has
``\lvert\zeta\rvert<1`` for the map ``\zeta+m/\zeta`` of the ellipse itself,
and is refused.

**The derivative.** ``\mathrm{d}z_k/\mathrm{d}\zeta_k=\alpha_k-\beta_k/\zeta_k^2=R_k/\zeta_k``,
which does not vanish for ``\lvert\zeta_k\rvert\ge1`` since
``\lvert\beta_k\rvert<\lvert\alpha_k\rvert``. Then
``\Phi_k'(z_k)=B_k\,T_k``, with

```math
T_k=\frac{\mathrm{d}(1/\zeta_k)}{\mathrm{d}z_k}=-\frac{1}{\zeta_k\,R_k}=-\frac{2\alpha_k}{(z_k+R_k)\,R_k} .
```

The last form divides by ``z_k+R_k=2\alpha_k\zeta_k`` and holds ``\alpha_k``,
which never vanishes; the same quantity written with ``\beta_k``,
``-(z_k-R_k)/(2\beta_k R_k)``, would be ``0/0`` for the circle in an isotropic
matrix, where ``\alpha_k=1`` and ``\beta_k=m=0``. By section 8, for
``(\sigma_{xx},\sigma_{yy},\sigma_{xy})``,

```math
\boldsymbol{\sigma}=\boldsymbol{\Sigma}+2\operatorname{Re}\bigl(S_2,\;S_0,\;-S_1\bigr),
\qquad
S_n=\sum_{k=1}^{2}\mu_k^n\,B_k\,T_k .
```

**Divided differences.** Let ``f`` take the values ``f_1``, ``f_2`` at the two
roots and ``f[\mu_1,\mu_2]=(f_1-f_2)/(\mu_1-\mu_2)`` be its divided
difference. With the ``B_k`` of section 9 and ``g=\mu^nT``,

```math
S_n=B_1\,g_1+B_2\,g_2=c_2\,\frac{g_1-g_2}{\mu_1-\mu_2}-c_1\,\frac{\mu_2\,g_1-\mu_1\,g_2}{\mu_1-\mu_2} ,
```

and ``\mu_2g_1-\mu_1g_2=\mu_1\mu_2\,(g_1/\mu_1-g_2/\mu_2)``, the roots being
nonzero:

```math
S_n=c_2\,(\mu^nT)[\mu_1,\mu_2]-c_1\,p\,(\mu^{n-1}T)[\mu_1,\mu_2] .
```

A divided difference still divides by ``\mu_1-\mu_2``. It is computed without
that division by an algebra on the two values.

**The algebra of pairs.** A quantity ``f`` known at the two roots is
represented by its mean and its divided difference,

```math
\begin{aligned}
f_{+}&=\frac{f_1+f_2}{2},& f_{-}&=f[\mu_1,\mu_2],& f_{1,2}&=f_{+}\pm\delta\,f_{-},\\
\delta&=\frac{\mu_1-\mu_2}{2},& \delta^2&=\frac{s^2-4p}{4} .
\end{aligned}
```

The product of two quantities has the values
``(a_{+}\pm\delta a_{-})(b_{+}\pm\delta b_{-})=a_{+}b_{+}+\delta^2a_{-}b_{-}\pm\delta\,(a_{+}b_{-}+a_{-}b_{+})``,
hence the pair

```math
(ab)_{+}=a_{+}b_{+}+\delta^2\,a_{-}b_{-},
\qquad
(ab)_{-}=a_{+}b_{-}+a_{-}b_{+} .
```

The pairs multiply as the numbers ``a_{+}+a_{-}\delta`` in which ``\delta^2``
is replaced by ``(s^2-4p)/4``, a polynomial of ``(s,p)``. The inverse follows
from ``(a_{+}+a_{-}\delta)(a_{+}-a_{-}\delta)=a_{+}^2-\delta^2a_{-}^2=a_1a_2``:

```math
\Bigl(\frac1a\Bigr)_{+}=\frac{a_{+}}{a_{+}^2-\delta^2a_{-}^2},
\qquad
\Bigl(\frac1a\Bigr)_{-}=\frac{-a_{-}}{a_{+}^2-\delta^2a_{-}^2} .
```

No operation divides by ``\mu_1-\mu_2``. At ``\delta=0`` the divided difference
is the derivative with respect to ``\mu``, and the pairs are the dual numbers
``a_{+}+a_{-}\delta``, ``\delta^2=0``: the isotropic matrix is an ordinary
case.

A quantity of the form ``u+v\,\mu`` has the pair ``(u+v\,s/2,\;v)``:

```math
\begin{aligned}
\mu&\to\Bigl(\frac s2,\,1\Bigr),
&
z&\to\Bigl(x+\frac{s\,y}{2},\,y\Bigr),\\
\alpha&\to\Bigl(\frac{\overline{\xi}+s\,\overline{\eta}/2}{2},\,\frac{\overline{\eta}}{2}\Bigr),
&
\beta&\to\Bigl(\frac{\xi+s\,\eta/2}{2},\,\frac{\eta}{2}\Bigr),
\end{aligned}
```

and the inverse of the pair of ``\mu`` gives
``1/\mu\to\bigl(s/(2p),\,-1/p\bigr)``, since ``s^2/4-\delta^2=p``. The square
``q=R^2=z^2-4\alpha\beta`` is computed in the algebra. ``R`` itself is not a
rational function of ``\mu``: its divided difference is

```math
R_{-}=\frac{R_1-R_2}{\mu_1-\mu_2}=\frac{R_1^2-R_2^2}{(\mu_1-\mu_2)(R_1+R_2)}=\frac{q_{-}}{R_1+R_2},
\qquad
R_{+}=\frac{R_1+R_2}{2},
```

and the sum ``R_1+R_2`` follows from ``q`` alone:

```math
(R_1+R_2)^2=R_1^2+R_2^2+2R_1R_2=2q_{+}+2\Pi,
\qquad
\Pi^2=q_1\,q_2=q_{+}^2-\delta^2q_{-}^2 ,
```

``\Pi=R_1R_2`` and ``R_1+R_2`` being the square roots on the branches fixed by
the values of ``R_1`` and ``R_2``. Then ``T=-2\alpha/((z+R)\,R)`` and the
``\mu^nT``, ``n=-1,\dots,2``, are products and one inverse in the algebra, and
``(\mu^nT)[\mu_1,\mu_2]`` is the second member of the pair of ``\mu^nT``.

**Two exact evaluations.** The pairs divide by ``R_1+R_2``, the formulas
written with the two roots by ``\mu_1-\mu_2``. [`matrix_stress`](@ref) takes
the evaluation whose divisor is the larger relative to its terms: it compares
``\lvert\mu_1-\mu_2\rvert/(\lvert\mu_1\rvert+\lvert\mu_2\rvert)`` with
``\lvert R_1+R_2\rvert/(\lvert R_1\rvert+\lvert R_2\rvert)``. For the sheet of
section 7 and the ellipse of section 9, the two agree:

```@example thpotentials
CH = MeanFieldHomogenization.ConformalHoles
exterior_roots(x, y, μs) = map(μ -> CH._exterior_root(x + μ * y, (conj(ξ) + μ * conj(η)) * (ξ + μ * η) / 4), μs)
x, y = 1.6, 0.9                                   # a point of the matrix
R₁, R₂ = exterior_roots(x, y, (μ₁, μ₂))
by_roots = CH._field_by_roots(x, y, ξ, η, c₁, c₂, (μ₁, μ₂), (R₁, R₂))   # (S₀, S₁, S₂)
by_pairs = CH._field_by_pairs(x, y, ξ, η, c₁, c₂, s, p, R₁, R₂)
maximum(abs, by_roots .- by_pairs) / maximum(abs, by_roots)
```

On the contour the stress is that of the two roots written in section 9, far
away it tends to ``\boldsymbol{\Sigma}`` as the inverse square of the
distance, and it satisfies equilibrium:

```@example thpotentials
edge = maximum(θs) do θ
    σxx, σyy, σxy = contour_point(θ)
    x = [real(ξ * cis(-θ)), real(η * cis(-θ))]     # the point σ = e^{iθ} of the contour
    maximum(abs, canonical_components(matrix_stress(hole, Σ, x, C₀)) - [σxx σxy; σxy σyy])
end
far = [norm(canonical_components(matrix_stress(hole, Σ, [r, r], C₀) - Σ)) * r^2 for r in (10.0, 100.0, 1000.0)]
edge, round.(far; digits = 4), maximum(abs, stress_divergence(x -> TensND.mandel(matrix_stress(hole, Σ, x, C₀)), [x, y]))
```

An isotropic stiffness given as a general tensor has its pair by the Newton
iteration of section 9, exact to rounding, and goes through the pairs: it
gives the field of the isotropic matrix computed above. The two roots drawn
from that pair are separated by about the square root of the rounding, and
the formulas that divide by their difference are not exact to rounding:

```@example thpotentials
iso_general = Tens(Array(canonical_components(iso_stiffness(Val(2), 5.0, 2.0))))   # its class forgotten
isotropic_field = canonical_components(matrix_stress(hole, Σ, [x, y]))   # the isotropic matrix, any map
sᵢ, pᵢ = characteristic_pair(iso_general)
μᵢ = ((sᵢ + sqrt(sᵢ^2 - 4pᵢ)) / 2, (sᵢ - sqrt(sᵢ^2 - 4pᵢ)) / 2)
S₀, S₁, S₂ = CH._field_by_roots(x, y, ξ, η, c₁, c₂, μᵢ, exterior_roots(x, y, μᵢ))
by_two_roots = [Σxx + 2real(S₂) Σxy - 2real(S₁); Σxy - 2real(S₁) Σyy + 2real(S₀)]
relative(X) = norm(X - isotropic_field) / norm(isotropic_field)
relative(canonical_components(matrix_stress(hole, Σ, [x, y], iso_general))), relative(by_two_roots)
```

## [11. Conduction around the insulating ellipse](@id th-ellipse-conduction)

The affine images of section 9 also solve the insulating ellipse in an
anisotropic conductor, with one complex variable instead of two. This section
gives its gradient concentration tensor.

**The variable.** Let ``\boldsymbol{K}`` be a symmetric conductivity of the
plane, ``\underline{q}=-\boldsymbol{K}\cdot\operatorname{grad}T`` the flux of
the temperature ``T``, and ``\operatorname{div}\underline{q}=0``, that is
``K_{xx}\,\partial_{xx}T+2K_{xy}\,\partial_{xy}T+K_{yy}\,\partial_{yy}T=0``. A
function ``T=\operatorname{Re}f(z_\mu)``, ``z_\mu=x+\mu\,y``, has
``\partial_x\to f'`` and ``\partial_y\to\mu f'``; it is a solution for every
``f`` if and only if

```math
K_{yy}\,\mu^2+2K_{xy}\,\mu+K_{xx}=0,
\qquad
\mu=\frac{-K_{xy}+\mathrm{i}\,\sqrt{K_{xx}K_{yy}-K_{xy}^2}}{K_{yy}} ,
```

the root of positive imaginary part, ``\boldsymbol{K}`` being positive
definite. The root is a closed form, which accepts symbols. As in section 8,
the operator factors as
``K_{yy}\,(\partial_y-\mu\,\partial_x)(\partial_y-\bar\mu\,\partial_x)``, and
every solution on a simply connected domain is of this form. For an isotropic
conductivity ``\mu=\mathrm{i}`` and ``z_\mu=z``.

**The flux.** With ``\operatorname{grad}T=(\operatorname{Re}f',\operatorname{Re}(\mu f'))``,

```math
q_y=-\operatorname{Re}\bigl[(K_{xy}+K_{yy}\,\mu)\,f'\bigr]=-\operatorname{Re}(c\,f'),
\qquad
c=K_{xy}+K_{yy}\,\mu=\mathrm{i}\,\sqrt{\det\boldsymbol{K}} ,
```

and the equation of ``\mu``, written
``\mu\,(K_{yy}\mu+K_{xy})+(K_{xy}\mu+K_{xx})=0``, gives
``K_{xx}+K_{xy}\mu=-\mu\,c``, so that ``q_x=\operatorname{Re}(\mu\,c\,f')``.
The flux function ``\Psi_q=\operatorname{Re}(c\,f)`` has
``\partial_y\Psi_q=q_x`` and ``-\partial_x\Psi_q=q_y``: across an arc of
normal ``\underline{n}\,\mathrm{d}s=(\mathrm{d}y,-\mathrm{d}x)``, the flux is
``q_x\,\mathrm{d}y-q_y\,\mathrm{d}x=\mathrm{d}\Psi_q``. A contour is
insulated if and only if ``\operatorname{Re}(c\,f)`` is constant on it.

**The remote gradient.** A uniform gradient ``\underline{G}`` is
``\underline{G}\cdot\underline{x}=\operatorname{Re}(\gamma\,z_\mu)`` with

```math
\gamma=G_1+\mathrm{i}\,\frac{G_1\operatorname{Re}\mu-G_2}{\operatorname{Im}\mu} ,
```

since ``\operatorname{Re}(\gamma z_\mu)=\operatorname{Re}\gamma\,x+(\operatorname{Re}\gamma\operatorname{Re}\mu-\operatorname{Im}\gamma\operatorname{Im}\mu)\,y``.

**The insulated contour.** On the contour of the ellipse
``z_\mu=\alpha\,\sigma+\beta\,\bar\sigma``, with
``\alpha=(\overline{\xi}+\mu\,\overline{\eta})/2`` and
``\beta=(\xi+\mu\,\eta)/2`` (section 9, with the one root ``\mu``), and
``z_\mu=\alpha\,\zeta_\mu+\beta/\zeta_\mu`` maps the outside of the disk onto
the outside of the image of the hole. The perturbation is sought as
``B/\zeta_\mu``. On the contour
``\operatorname{Re}(c\,\gamma\,\alpha\,\sigma)=\operatorname{Re}(\overline{c\gamma\alpha}\,\bar\sigma)``, so that

```math
\operatorname{Re}(c\,f)=\operatorname{Re}\Bigl\{\bigl[\overline{c\gamma\alpha}+c\gamma\beta+c\,B\bigr]\,\bar\sigma\Bigr\} ,
```

constant if and only if the bracket vanishes. ``c`` is purely imaginary,
``\bar c=-c``:

```math
B=-\gamma\beta-\frac{\overline{c\gamma\alpha}}{c}=-\gamma\beta+\overline{\gamma\alpha} .
```

The temperature on the contour is
``T=\operatorname{Re}\{[\overline{\gamma\alpha}+\gamma\beta+B]\,\bar\sigma\}=\operatorname{Re}(W\bar\sigma)``,
``W=2\,\overline{\gamma\alpha}``.

**The mean gradient of the hole.** It is
``(1/\lvert\Omega\rvert)\oint T\,\underline{n}\,\mathrm{d}s``, the normal
pointing out of the hole, ``\underline{n}\,\mathrm{d}s=(\mathrm{d}y,-\mathrm{d}x)``,
with ``\mathrm{d}x/\mathrm{d}\theta=\operatorname{Im}(\xi\bar\sigma)`` and
``\mathrm{d}y/\mathrm{d}\theta=\operatorname{Im}(\eta\bar\sigma)``. The
integrals of products of section 9,
``\oint\operatorname{Re}(P\bar\sigma)\operatorname{Im}(Q\bar\sigma)\,\mathrm{d}\theta=\pi\operatorname{Im}(\overline{P}Q)``,
and ``\lvert\Omega\rvert=\pi(1-\lvert m\rvert^2)`` give

```math
g_1=\frac{\operatorname{Im}(2\gamma\alpha\,\eta)}{1-\lvert m\rvert^2},
\qquad
g_2=-\frac{\operatorname{Im}(2\gamma\alpha\,\xi)}{1-\lvert m\rvert^2} .
```

For ``\underline{G}=\underline{e}_x`` and ``\underline{e}_y`` these are the two
columns of the gradient concentration tensor ``\boldsymbol{A}``, the mean
gradient of the hole being ``\boldsymbol{A}\cdot\underline{G}``. It depends on
the conductivity through ``\mu`` only, and it is not symmetric in general.

**The isotropic conductor.** ``\mu=\mathrm{i}``, ``\alpha=1``, and
``\gamma=G_1-\mathrm{i}\,G_2``. For ``\underline{G}=\underline{e}_x``,
``g_1=2\operatorname{Re}(1-m)/(1-\lvert m\rvert^2)`` and
``g_2=-2\operatorname{Im}m/(1-\lvert m\rvert^2)``; for
``\underline{G}=\underline{e}_y``, ``\gamma=-\mathrm{i}``,
``g_1=-2\operatorname{Im}m/(1-\lvert m\rvert^2)`` and
``g_2=2\,(1+\operatorname{Re}m)/(1-\lvert m\rvert^2)``: the tensor of
[Holes given by a conformal map](@ref th-conformal-mapping), section 5.

**An orthotropic conductor in the axes of the ellipse.** ``m`` real,
``a=1+m``, ``b=1-m``, and ``\boldsymbol{K}`` of conductivities ``k_x`` along
``\underline{e}_x`` and ``k_y`` along ``\underline{e}_y``: ``\mu=\mathrm{i}\lambda``
with ``\lambda=\sqrt{k_x/k_y}``, ``\xi=a``, ``\eta=\mathrm{i}\,b``,
``\alpha=(a+\lambda b)/2``, real. For ``\underline{G}=\underline{e}_x``,
``\gamma=1`` and ``g_1=(a+\lambda b)\,b/(ab)``, ``g_2=0``; for
``\underline{G}=\underline{e}_y``, ``\gamma=-\mathrm{i}/\lambda`` and
``g_1=0``, ``g_2=(a+\lambda b)\,a/(\lambda ab)``:

```math
\boldsymbol{A}=\Bigl(1+\frac ba\sqrt{\frac{k_x}{k_y}}\Bigr)\,\underline{e}_x\otimes\underline{e}_x+\Bigl(1+\frac ab\sqrt{\frac{k_y}{k_x}}\Bigr)\,\underline{e}_y\otimes\underline{e}_y .
```

It is the tensor of the insulating ellipse of semi-axes ``a`` and
``b\sqrt{k_x/k_y}`` in an isotropic conductor, ``1+b'/a`` and ``1+a/b'``:
the change of variable ``y'=y\sqrt{k_x/k_y}`` makes the conductivity
isotropic, stretches the hole across ``\underline{e}_x``, and multiplies the
gradient along ``\underline{e}_y`` and its mean over the hole by the same
factor.

The formulas, for a conductivity of no symmetry and the ellipse turned of
section 9: the flux function on the contour, the columns against the package,
and the concentration of `Ellipsoid(a, b; angle)` given by its Hill tensor:

```@example thpotentials
K = Tens([3.0 0.7; 0.7 1.2])                         # a symmetric conductivity of no symmetry
Kc = canonical_components(K)
μK = (-Kc[1, 2] + im * sqrt(det(Kc))) / Kc[2, 2]     # K₂₂μ² + 2K₁₂μ + K₁₁ = 0, Im μ > 0
cK = Kc[1, 2] + Kc[2, 2] * μK                         # i √(det K)
αK, βK = (conj(ξ) + μK * conj(η)) / 2, (ξ + μK * η) / 2
function insulated(G₁, G₂)                            # flux function on the contour, mean gradient of the hole
    γ = complex(G₁, (G₁ * real(μK) - G₂) / imag(μK))    # G·x = Re(γ z_μ)
    B = conj(γ * αK) - γ * βK
    flux = maximum(θ -> abs(real(cK * (γ * (αK * cis(θ) + βK * cis(-θ)) + B * cis(-θ)))), θs)
    return flux, [imag(2γ * αK * η), -imag(2γ * αK * ξ)] / (1 - abs2(m))
end
(flux, g₁), (fluy, g₂) = insulated(1.0, 0.0), insulated(0.0, 1.0)
A_K = canonical_components(gradient_gradient_concentration(hole, 0 * K, K))
A_E = canonical_components(gradient_gradient_concentration(Ellipsoid(1 + abs(m), 1 - abs(m); angle = angle(m) / 2), 0 * K, K))
max(flux, fluy), maximum(abs, [g₁ g₂] - A_K), maximum(abs, A_K - A_E), A_K[1, 2] - A_K[2, 1]
```

On symbols, for the orthotropic conductor in the axes of the ellipse of
semi-axes proportional to ``a`` and ``b``, ``m=(a-b)/(a+b)``: the two diagonal
components of the tensor, and the deviation of the whole tensor from the closed
form above at numbers substituted:

```@example thpotentials
let
    Symbolics.@variables kx ky a b
    K = TensOrtho{2}(kx, ky, CanonicalBasis{2, Symbolics.Num}())
    A = canonical_components(gradient_gradient_concentration(ConformalHole(((a - b) / (a + b),)), 0 * K, K))
    closed = [1 + b / a * sqrt(kx / ky) 0; 0 1 + a / b * sqrt(ky / kx)]
    at = Dict(kx => 3.0, ky => 0.5, a => 2.0, b => 0.7)
    value(x) = Symbolics.value(Symbolics.substitute(x, at; fold = Val(true)))
    Symbolics.simplify_fractions.((A[1, 1], A[2, 2])), maximum(abs, value.(A - closed))
end
```

A map of several terms gives, on the contour, a ``z_\mu`` that holds the
powers ``\sigma^j``, ``j\ge2``, with the factor ``(1+\mathrm{i}\mu)/2``, as in
[Holes given by a conformal map](@ref th-conformal-mapping), section 10: the
insulating hole of several terms is solved in an isotropic conductor only.

## Where to go next

[Holes given by a conformal map](@ref th-conformal-mapping) solves the free
hole of a map with any number of terms in an isotropic matrix, by the
identification of section 5, and adds the shear along the axis and the axial
stress of a cylindrical cavity; [Conformal holes](@ref man-conformal-holes)
gives the syntax of [`ConformalHole`](@ref), [`contour_stress`](@ref) and
[`matrix_stress`](@ref), and
[Problems of the plane](@ref th-plane-problems) the cells of the plane in which
the holes are placed. The stress along the contour of an elliptic hole in an
isotropic and in an anisotropic plate, the stress ahead of its tip and the
same hole as an insulator are computed in
[The elliptic hole, from an isotropic to an anisotropic plate](@ref app-elliptic-hole).
The functions and maps used here are recalled in
[Holomorphic functions and conformal maps](@ref th-holomorphic-functions). The
theory chapter closes here; [Getting started](@ref getting-started) and the
[Manual](@ref man-index) put the whole chain to use.

The next appendices use the same tools in the frequency domain:
[Causality and the relations of Kramers and Kronig](@ref th-kramers-kronig)
ties the storage and the loss of a viscoelastic material by Cauchy integrals on
the real axis, and [The harmonic oscillator](@ref th-harmonic-oscillator) gives
these quantities their meaning for a system that vibrates. The last appendix,
[Papkovich–Neuber in aging linear viscoelasticity](@ref th-papkovich-neuber-alv),
writes the displacement of a three-dimensional viscoelastic solid with harmonic potentials.

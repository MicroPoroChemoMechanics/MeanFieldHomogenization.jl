# [Holes given by a conformal map](@id th-conformal-mapping)

!!! info "Before this page"
    [Concentration and contribution tensors](@ref th-concentration), for the
    tensors computed here, and [Hill polarization tensors](@ref th-hill-tensors),
    whose cylindrical case is the elliptic section recovered below.

An infinite cylindrical cavity whose cross-section is not an ellipse has no
Hill tensor. In a matrix that is isotropic in the plane of the section its
response is nonetheless exact when the outside of the section is the image of
the outside of a disk by a map with a finite number of terms: the complex
potentials of plane elasticity are then finite sums. This page derives the
concentration tensors of such a cavity, then the stress along its contour and
in the matrix, and the elliptic hole in a matrix of any anisotropy of the
plane, in elasticity and in conduction. The complex representation of plane
elasticity and its use with a conformal map are those of
[Muskhelishvili](@cite muskhelishvili1977), whose sections and equations are
quoted where they are used; the syntax is given in
[Conformal holes](@ref man-conformal-holes).

## 1. The cavity and its three problems

The cavity is a cylinder of axis ``\underline{e}_1``. Its section, in the plane
``(\underline{e}_2,\underline{e}_3)``, is described by the complex variable
``z=x_2+\mathrm{i}\,x_3``. The matrix is isotropic, of shear modulus ``\mu``,
Poisson ratio ``\nu`` and Young modulus ``E``, up to section 7, which extends
the result to a transversely isotropic matrix of axis ``\underline{e}_1``; the
surface of the cavity is free. The mean strain of the cavity is defined from the displacement of its
surface, of outward normal ``\underline{n}``,

```math
\boldsymbol{\varepsilon}^{c}=\frac{1}{|\Omega|}\oint_{\partial\Omega}\tfrac12\bigl(\underline{u}\otimes\underline{n}+\underline{n}\otimes\underline{u}\bigr)\,\mathrm{d}S
=\mathbb{H}:\boldsymbol{\Sigma} ,
```

and is linear in the remote stress ``\boldsymbol{\Sigma}``: ``\mathbb{H}`` is
the compliance contribution tensor of the cavity, per unit volume, and
``\mathbb{A}=\mathbb{H}:\mathbb{C}_0`` its strain concentration tensor. No
stress acts in the cavity, so that its stress concentration vanishes. A remote
stress is the sum of three loadings, each with an exact solution:

- a stress in the plane of the section, in plane strain (sections 3 and 4);
- a shear ``\Sigma_{12}``, ``\Sigma_{13}`` along the axis, for which the
  displacement is along the axis and harmonic (section 5);
- an axial stress, which the cavity does not disturb (section 6).

## 2. The map

The outside of the section is the image of the outside of the unit disk by

```math
z=\omega(\zeta)=R\,\Bigl(\zeta+\sum_{k=1}^{N}m_k\,\zeta^{-k}\Bigr),\qquad|\zeta|\ge1 ,
```

with complex coefficients ``m_k``; the contour of the hole is the image of the
circle ``\zeta=\sigma=\mathrm{e}^{\mathrm{i}\theta}``. The length ``R`` sets the
size and is taken equal to 1 below. Mapping the outside of the hole on the
outside of the disk keeps the point at infinity at infinity; the same hole is
often described from the inside of the disk, by ``\zeta\to1/\zeta``
([muskhelishvili1977](@cite), section 48, equations (48.15) and (48.15′) for
the hypotrochoid).

![The outside of the unit disk and its image, the outside of a hole; four holes given by one, two or three terms](../assets/theory/conformal_map.svg)

**One-to-one.** For two points of the domain,

```math
\omega(\zeta_1)-\omega(\zeta_2)=(\zeta_1-\zeta_2)\,\Bigl(1-\sum_km_k\,s_k\Bigr),
\qquad
s_k=\sum_{j=1}^{k}\zeta_1^{-j}\,\zeta_2^{-(k+1-j)} ,
```

and ``|s_k|\le k``. The map is therefore one-to-one, and its derivative does
not vanish, as soon as

```math
\sum_{k=1}^{N}k\,|m_k|<1 .
```

This condition is sufficient, and it is the one the package checks. With the
equality the derivative may vanish on the circle: the contour then has cusps.

**Area.** The area of the hole is
``\tfrac12\operatorname{Im}\oint\bar z\,\mathrm{d}z``, that is

```math
|S|=\pi\,\Bigl(1-\sum_{k=1}^{N}k\,|m_k|^2\Bigr) .
```

**Examples.** ``m_1=m`` alone gives the ellipse of semi-axes ``1+m`` and
``1-m``. ``m_n=m`` alone gives a hypotrochoid, with ``n+1`` rounded corners,
which become cusps for ``m=1/n``. A regular polygon of ``n`` sides is the limit
of the map whose derivative is ``\omega'(\zeta)=(1-\zeta^{-n})^{2/n}``; its
binomial series, integrated term by term, gives the nonzero coefficients

```math
m_{jn-1}=\frac{(-1)^j}{1-jn}\binom{2/n}{j},\qquad j=1,2,\dots
```

Cut after a few terms, the map is a polygon with rounded corners.

## 3. Plane strain: the potentials

In plane strain the stress and the displacement derive from two functions
``\varphi`` and ``\psi``, holomorphic in the matrix ([muskhelishvili1977](@cite),
section 32, equations (32.1) and (32.9)). The representation is derived in the
appendix [Complex potentials](@ref th-complex-potentials); this section uses
its results. With ``\kappa=3-4\nu``,

```math
\sigma_{22}+\sigma_{33}=4\operatorname{Re}\varphi'(z),
\qquad
2\mu\,(u_2+\mathrm{i}\,u_3)=\kappa\,\varphi(z)-z\,\overline{\varphi'(z)}-\overline{\psi(z)} ,
```

and the resultant of the forces applied to an arc of the contour, from a fixed
point to ``z``, is ``-\mathrm{i}\,\bigl(\varphi+z\,\overline{\varphi'}+\overline{\psi}\bigr)``
up to a constant (section 33, equation (33.1)). The contour of the hole is
free: with the constant included in ``\psi``,

```math
\varphi(z)+z\,\overline{\varphi'(z)}+\overline{\psi(z)}=0\quad\text{on the contour} .
```

Far from the hole the stress is uniform, and no resultant force acts on the
hole (section 36, equations (36.4), (36.5) and (36.8)):

```math
\varphi\simeq\Gamma\,z,\qquad\psi\simeq\Gamma'\,z,
\qquad
\Gamma=\frac{\Sigma_{22}+\Sigma_{33}}{4},\qquad
\Gamma'=\frac{\Sigma_{33}-\Sigma_{22}}{2}+\mathrm{i}\,\Sigma_{23} .
```

In the variable ``\zeta`` the potentials are
``\Phi(\zeta)=\varphi(\omega(\zeta))`` and ``\Psi(\zeta)=\psi(\omega(\zeta))``
(section 50),

```math
\Phi(\zeta)=\Gamma\,\zeta+\sum_{k\ge1}a_k\,\zeta^{-k},
\qquad
\Psi(\zeta)=\Gamma'\,\zeta+\sum_{k\ge0}b_k\,\zeta^{-k} ,
```

and ``\varphi'(z)=\Phi'(\zeta)/\omega'(\zeta)``. On the circle
``\bar\sigma=1/\sigma``, so that ``\overline{\omega(\sigma)}=\bar\omega(1/\sigma)``
with ``\bar\omega(1/\zeta)=\zeta^{-1}+\sum_k\overline{m_k}\,\zeta^{k}``. The
conjugate of the condition on the contour, equation (51.1) of
[muskhelishvili1977](@cite) with no applied force, is then

```math
\overline{\Phi(\sigma)}+F(\sigma)+\Psi(\sigma)=0,
\qquad
F(\zeta)=\bar\omega(1/\zeta)\,\frac{\Phi'(\zeta)}{\omega'(\zeta)} .
```

``F`` is holomorphic outside the disk, where ``\omega'`` does not vanish, and
grows as ``\zeta^N`` at infinity:
``F(\zeta)=\sum_{j=0}^{N}c_j\,\zeta^{j}+F_-(\zeta)``, with ``F_-`` vanishing at
infinity. The other terms are
``\overline{\Phi(\sigma)}=\Gamma/\sigma+\sum_k\overline{a_k}\,\sigma^{k}`` and
``\Psi(\sigma)=\Gamma'\sigma+\sum_kb_k\,\sigma^{-k}``. The condition holds for
every power of ``\sigma``. The powers ``j\ge1`` give

```math
\overline{a_j}+c_j=-\Gamma'\,\delta_{j1}\quad(1\le j\le N),
\qquad a_j=0\quad(j>N,\ j\ge2) :
```

the potential ``\Phi`` is a finite sum. The other powers give the ``b_k``,
which are not needed.

**The system.** Let ``g_l`` be the coefficients of
``1/\omega'(\zeta)=\sum_{l\ge0}g_l\,\zeta^{-l}``. Since
``\omega'=1-\sum_kk\,m_k\,\zeta^{-k-1}``,

```math
g_0=1,\qquad g_l=\sum_{k=1}^{N}k\,m_k\,g_{l-k-1}\quad(l\ge1),\qquad g_l=0\ \text{for}\ l<0 .
```

The product ``\Phi'/\omega'`` is ``\sum_{s\ge0}h_s\,\zeta^{-s}`` with
``h_s=\Gamma\,g_s-\sum_ll\,a_l\,g_{s-l-1}``, and only the terms
``\overline{m_k}\,\zeta^k`` of ``\bar\omega(1/\zeta)`` raise it to a positive
power: ``c_j=\sum_{k\ge j}\overline{m_k}\,h_{k-j}``. The unknowns
``a_1,\dots,a_N`` therefore satisfy

```math
\overline{a_j}-\sum_{l=1}^{N}W_{jl}\,a_l=-\Gamma'\,\delta_{j1}-\Gamma\sum_{k=j}^{N}\overline{m_k}\,g_{k-j},
\qquad
W_{jl}=l\sum_{k=j+l+1}^{N}\overline{m_k}\,g_{k-j-l-1} ,
```

a linear system on their real and imaginary parts, of size ``2N``. For the
circle, ``N=1`` and ``m_1=0``, it reduces to ``a_1=-\overline{\Gamma'}``.

The identification of the powers of ``\sigma`` is the method of series of
[muskhelishvili1977](@cite) (section 63). The same reference solves the problem
of a map with a finite number of terms by Cauchy integrals (section 84), and
gives the ellipse in closed form (section 82); the system above is the form the
solution takes for a free hole under a uniform remote stress, written for any
number of terms.

## 4. Plane strain: the mean strain of the hole

On the free contour the condition of section 3 turns the displacement into
``2\mu\,(u_2+\mathrm{i}\,u_3)=(\kappa+1)\,\varphi``. Along the contour, run
with the hole on the left, ``(n_2+\mathrm{i}\,n_3)\,\mathrm{d}s=-\mathrm{i}\,\mathrm{d}z``.
With ``u=u_2+\mathrm{i}\,u_3`` and ``n=n_2+\mathrm{i}\,n_3``, the products
``u\,\bar n`` and ``u\,n`` have for real and imaginary parts

```math
\operatorname{Re}(u\,\bar n)=u_2n_2+u_3n_3,\qquad
\operatorname{Re}(u\,n)=u_2n_2-u_3n_3,\qquad
\operatorname{Im}(u\,n)=u_2n_3+u_3n_2 ,
```

so that the mean strain of the hole follows from two integrals over the
circle, computed by residues with ``\mathrm{d}\bar\sigma=-\mathrm{d}\sigma/\sigma^2``:

```math
\begin{aligned}
\oint u\,\bar n\,\mathrm{d}s&=\frac{\kappa+1}{2\mu}\,\mathrm{i}\oint\Phi(\sigma)\,\overline{\omega'(\sigma)}\,\mathrm{d}\bar\sigma\\
&=\frac{(\kappa+1)\,\pi}{\mu}\,\Bigl(\Gamma-\sum_{k=1}^{N}k\,\overline{m_k}\,a_k\Bigr),\\
\oint u\,n\,\mathrm{d}s&=-\frac{\kappa+1}{2\mu}\,\mathrm{i}\oint\Phi(\sigma)\,\omega'(\sigma)\,\mathrm{d}\sigma\\
&=\frac{(\kappa+1)\,\pi}{\mu}\,\bigl(a_1-\Gamma\,m_1\bigr) .
\end{aligned}
```

Divided by the area of the hole, with ``A=1-\sum_kk\,|m_k|^2``,

```math
\begin{aligned}
\varepsilon^{c}_{22}+\varepsilon^{c}_{33}&=\frac{\kappa+1}{\mu\,A}\operatorname{Re}\Bigl(\Gamma-\sum_kk\,\overline{m_k}\,a_k\Bigr),\\
\varepsilon^{c}_{22}-\varepsilon^{c}_{33}+2\mathrm{i}\,\varepsilon^{c}_{23}&=\frac{\kappa+1}{\mu\,A}\,\bigl(a_1-\Gamma\,m_1\bigr) .
\end{aligned}
```

The elastic constants enter through the factor
``(\kappa+1)/\mu=4(1-\nu)/\mu`` only. For the circle under a tension
``\Sigma_{22}``, ``\Gamma=\Sigma_{22}/4`` and ``a_1=\Sigma_{22}/2``: the two
strains are ``3(1-\nu)\Sigma_{22}/(2\mu)`` and ``-(1-\nu)\Sigma_{22}/(2\mu)``,
the classical result.

## 5. Shear along the axis, and conduction

Under a remote shear ``\Sigma_{12}``, ``\Sigma_{13}`` the displacement is
``u_1=w(x_2,x_3)``, harmonic, with ``\partial w/\partial n=0`` on the contour.
It is the problem of the temperature around an insulating hole, under the
remote gradient ``\underline{G}`` of components ``\Sigma_{1\beta}/\mu``. A
harmonic function is the real part of a holomorphic one, ``w=\operatorname{Re}f``,
and the condition on the contour makes its imaginary part constant there. With
``g=G_2+\mathrm{i}\,G_3``, the function

```math
f(\zeta)=\bar g\,\zeta+\frac{g}{\zeta}
```

is real on the circle and behaves as ``\bar g\,z`` at infinity, whatever the
map: it is the solution. The integral of ``w\,n`` over the contour is, by
residues,

```math
\oint w\,(n_2+\mathrm{i}\,n_3)\,\mathrm{d}s=-\mathrm{i}\oint\Bigl(\bar g\,\sigma+\frac{g}{\sigma}\Bigr)\,\omega'(\sigma)\,\mathrm{d}\sigma
=2\pi\,\bigl(g-m_1\,\bar g\bigr) ,
```

and the mean gradient over the hole is ``\boldsymbol{A}^{s}\cdot\underline{G}``
with, in the plane of the section,

```math
\boldsymbol{A}^{s}=\frac{2}{1-\sum_kk\,|m_k|^2}
\begin{pmatrix}1-\operatorname{Re}m_1&-\operatorname{Im}m_1\\-\operatorname{Im}m_1&1+\operatorname{Re}m_1\end{pmatrix} .
```

Only the first coefficient of the map and the area of the hole enter. In
conduction the gradient concentration tensor of the cavity is
``\underline{e}_1\otimes\underline{e}_1+\boldsymbol{A}^{s}``, a gradient along
the axis being undisturbed; in elasticity the mean strain is
``\varepsilon^{c}_{1\alpha}=A^{s}_{\alpha\beta}\,\Sigma_{1\beta}/(2\mu)``.

## 6. Axial stress, and the whole tensor

A uniform axial stress ``\sigma_{11}`` is a solution in the matrix that leaves
the surface of the cavity free. The plane-strain state of section 3 has the
remote axial stress ``\nu\,(\Sigma_{22}+\Sigma_{33})``; adding the uniform
axial stress ``\Sigma_{11}-\nu\,(\Sigma_{22}+\Sigma_{33})`` gives the remote
stress its value, and adds to the strain of the cavity the uniform strain of
the matrix,

```math
\frac{\Sigma_{11}-\nu\,(\Sigma_{22}+\Sigma_{33})}{E}\,\bigl(\underline{e}_1\otimes\underline{e}_1-\nu\,(\underline{e}_2\otimes\underline{e}_2+\underline{e}_3\otimes\underline{e}_3)\bigr) .
```

The three contributions make up ``\mathbb{H}``, and
``\mathbb{A}=\mathbb{H}:\mathbb{C}_0``.

## 7. A matrix isotropic in the plane of the section only

Nothing above uses the isotropy of the matrix outside the plane of the section.
Let the matrix be transversely isotropic about the axis ``\underline{e}_1`` of
the cavity, with Hill's moduli: ``k=(C_{2222}+C_{2233})/2`` the plane-strain
bulk modulus, ``m=(C_{2222}-C_{2233})/2`` the shear modulus of the plane,
``l=C_{1122}``, ``n=C_{1111}`` and ``p=C_{1212}`` the shear modulus along the
axis. The three problems keep their solutions, with other constants.

- *Plane strain.* The law of the plane, in terms of the stress, the strain and
  the identity of the plane, is
  ``\boldsymbol\sigma=(k-m)\,\mathrm{tr}(\boldsymbol\varepsilon)\,\boldsymbol 1+2m\,\boldsymbol\varepsilon``,
  that of an isotropic material with ``\lambda+\mu=k`` and ``\mu=m``. Since
  ``\kappa=(\lambda+3\mu)/(\lambda+\mu)`` ([muskhelishvili1977](@cite),
  equation (32.2)), the factor of section 4 becomes

  ```math
  \frac{\kappa+1}{\mu}=2\,\Bigl(\frac1m+\frac1k\Bigr) ,
  ```

  and the remote axial stress of this state is
  ``\nu_a\,(\Sigma_{22}+\Sigma_{33})`` with ``\nu_a=l/(2k)``.
- *Shear along the axis.* The displacement ``u_1`` is harmonic as before, the
  two shear stresses being ``\sigma_{1\beta}=p\,\partial u_1/\partial x_\beta``:
  ``\mu`` is replaced by ``p``.
- *Axial stress.* A uniform axial stress ``\sigma_{11}`` strains the matrix by
  ``\sigma_{11}/E_a`` along the axis and ``-\nu_a\,\sigma_{11}/E_a`` across it,
  with ``E_a=n-l^2/k``: ``E`` and ``\nu`` of section 6 are replaced by ``E_a``
  and ``\nu_a``.

In conduction the same holds: the problem of section 5 involves the
conductivity of the plane only, and ``\boldsymbol{A}^{s}`` does not depend on
it.

A material with aligned cavities whose sections have an axis of symmetry of
order 3, or of order 5 and more, or are oriented at random in the plane, is
such a medium. The
self-consistent and the differential schemes, whose reference medium is the
estimate itself, therefore apply to these cavities
([Prismatic pores with corners](@ref app-conformal-holes)).

## 8. A plate in plane stress

A thin plate loaded in its plane is in a state of generalized plane stress.
The mean fields through its thickness satisfy the equations of plane strain
with ``\lambda`` replaced by ``\lambda^*=2\lambda\mu/(\lambda+2\mu)`` and
``\mu`` unchanged ([muskhelishvili1977](@cite), section 26, equation (26.3)), so that
``\kappa`` becomes

```math
\kappa^*=\frac{3-\nu}{1+\nu},\qquad\frac{\kappa^*+1}{\mu}=\frac{8}{E}
```

(equation (32.2′)). The compliance of a hole in a plate is thus that of
section 4 with the factor ``8/E`` in place of ``4(1-\nu)/\mu=8(1-\nu^2)/E``.
In a cell of the plane the hole is given the stiffness of the plane of its
matrix, ``2k\,\mathbb{J}+2\mu\,\mathbb{K}`` in plane strain or
``2k^*\,\mathbb{J}+2\mu\,\mathbb{K}`` in plane stress, and the factor is
``2\,(1/\mu+1/k)`` or ``2\,(1/\mu+1/k^*)``
([Plane problems](@ref man-plane-problems)). The compliance of a hole in a
plate is not the plane-strain one with a zero axial stress added as in
section 6: there the axial stress vanishes on average only, and the two
results differ except under a hydrostatic stress of the plane.

## 9. The stress along the contour

The contour of the hole is free, and the stress is largest there: this
section gives it. In the frame ``(\underline{n},\underline{t})`` of the
normal and the tangent to the contour, the free surface leaves
``\sigma_{nn}=\sigma_{nt}=0``; the only stress left is ``\sigma_{tt}``, the
hoop stress, which is then the trace of the stress of the plane. By the
representation of section 3,

```math
\sigma_{tt}=\sigma_{22}+\sigma_{33}=4\operatorname{Re}\varphi'(z)
=4\operatorname{Re}\frac{\Phi'(\sigma)}{\omega'(\sigma)},
\qquad \sigma=\mathrm{e}^{\mathrm{i}\theta},
```

with the two finite sums

```math
\Phi'(\zeta)=\Gamma-\sum_{k=1}^{N}k\,a_k\,\zeta^{-k-1},
\qquad
\omega'(\zeta)=1-\sum_{k=1}^{N}k\,m_k\,\zeta^{-k-1} .
```

The coefficients ``a_k`` solve the system of section 3, in which neither
``\kappa`` nor ``\mu`` appears: the stress along the contour does not depend
on the moduli. It is the same in plane strain and in a plate (section 8), and
in the transversely isotropic matrix of section 7, whose law of the plane is
that of an isotropic material.

For the circle, ``a_1=-\overline{\Gamma'}`` and
``\sigma_{tt}=\Sigma_{22}+\Sigma_{33}+4\operatorname{Re}\bigl(\overline{\Gamma'}\,\bar\sigma^2\bigr)``.
Under a tension ``\Sigma_{22}=p``, ``\Gamma=p/4`` and ``\Gamma'=-p/2``, so
that ``\sigma_{tt}=p\,(1-2\cos2\theta)``: ``3p`` where the contour is
parallel to the tension, ``-p`` where it is normal to it. For the ellipse
``\zeta+m/\zeta``, ``m`` real, under a tension ``p`` at the angle ``\alpha``
from the major axis, the same computation gives
([muskhelishvili1977](@cite), section 82a, example 1)

```math
\frac{\sigma_{tt}}{p}=\frac{1-m^2+2m\cos2\alpha-2\cos2(\theta-\alpha)}{1-2m\cos2\theta+m^2} ,
```

whose value at the end of the major axis under a tension across it,
``\theta=0`` and ``\alpha=\pi/2``, is ``(3+m)/(1-m)=1+2a/b``.

In a cell of the plane the variable is ``z=x_1+\mathrm{i}\,x_2`` and the
remote stress a tensor of the plane; [`contour_stress`](@ref) evaluates the
formula above.

Away from the contour the stress needs the second potential ``\psi`` as well.
The condition of the free contour, written between functions rational in
``\sigma``, gives it in closed form in the whole matrix, and the powers of
``\zeta`` that cancel in it are removed on the coefficients, so that the
stress keeps its digits far from the hole; the derivation is in
[The stress in the matrix](@ref th-matrix-stress), and
[`matrix_stress`](@ref)`(hole, Σ, x)` gives the stress tensor at the point
``x`` of the matrix, for a map of any number of terms.

## 10. An anisotropic matrix of the plane

This section says which holes are solved in a matrix of any anisotropy of the
plane, and why. In such a matrix the stress derives from two holomorphic
functions of the variables ``z_k=x_1+\mu_k\,x_2``, ``k=1,2``, where
``\mu_1`` and ``\mu_2`` are the roots of positive imaginary part of the
characteristic equation of the compliances
([The elliptic hole in an anisotropic matrix](@ref th-lekhnitskii-ellipse)).
At the point ``\omega(\sigma)`` of the contour,

```math
\begin{aligned}
z_k&=\frac{1-\mathrm{i}\mu_k}{2}\,\omega(\sigma)+\frac{1+\mathrm{i}\mu_k}{2}\,\overline{\omega(\sigma)}\\
&=\frac{1-\mathrm{i}\mu_k}{2}\Bigl(\sigma+\sum_{j=1}^{N}m_j\,\sigma^{-j}\Bigr)\\
&\quad+\frac{1+\mathrm{i}\mu_k}{2}\Bigl(\sigma^{-1}+\sum_{j=1}^{N}\overline{m_j}\,\sigma^{j}\Bigr) .
\end{aligned}
```

For the ellipse, ``N=1``, the right-hand side is ``A_k\,\sigma+B_k/\sigma``:
the function ``A_k\,\zeta+B_k/\zeta`` maps the outside of the disk onto the
outside of the image of the hole in the plane of ``z_k``, and takes on the
circle the image of the same point of the contour as ``\omega``. The
conditions on the contour are then written on the circle for the three
functions at once, and solved in closed form. For ``N\ge2`` the powers
``\sigma^{j}``, ``j\ge2``, keep the factor ``(1+\mathrm{i}\mu_k)/2``, which
vanishes at isotropy only (``\mu_1=\mu_2=\mathrm{i}``): continued outside the
disk, the right-hand side grows as ``\zeta^N`` and is not the map of the
outside of the image, whose map is another function. A point of the circle no
longer gives the same point of the contour in the three planes.

The package therefore solves the elliptic hole, `ConformalHole((m,))`, in a
cell of the plane whose matrix has any anisotropy: its strain concentration
tensor, which is that of the ellipse given by its Hill tensor, the stress
along its contour, and the stress in the matrix
([The stress in the matrix](@ref th-matrix-stress)). The formulas are written
with the sum and the product of ``\mu_1`` and ``\mu_2``, or with the mean and
the divided difference of a quantity over the two roots, so that the
isotropic matrix, where the two roots coincide, is an ordinary case.

In conduction the temperature is the real part of a function of the one
variable ``z_\mu=x_1+\mu\,x_2``, ``\mu`` the root of positive imaginary part
of ``K_{22}\mu^2+2K_{12}\mu+K_{11}=0``, and the same argument holds with one
plane instead of two: the insulating ellipse takes any symmetric conductivity
of the plane, and its gradient concentration tensor, which is not symmetric
in general, is in closed form
([Conduction around the insulating ellipse](@ref th-ellipse-conduction)); for
an isotropic conductivity it is the tensor of section 5. A map of several
terms in an anisotropic matrix is refused, in elasticity and in conduction.

## 11. Checks

The ellipse is the elliptic cylinder of the package, obtained from its Hill
tensor: the two approaches agree on every component.

```@example thconformal
using MeanFieldHomogenization, TensND

C₀ = iso_stiffness(1.7, 0.6)                      # bulk and shear moduli of the matrix
void = 0 * C₀
b, c = 3.0, 1.0                                   # semi-axes of the section
A_map = gradient_gradient_concentration(ConformalHole(((b - c) / (b + c),)), void, C₀)
A_hill = gradient_gradient_concentration(Cylinder(b, c), void, C₀)
maximum(abs, canonical_components(A_map) - canonical_components(A_hill))
```

For the hypotrochoid ``z=\zeta+m\,\zeta^{-n}`` the system of section 3 is
solved by hand. Under a hydrostatic stress in the plane, ``\Gamma'=0`` and
``a_n=-m\,\Gamma`` alone: the area strain of the hole per unit stress, the
compressibility of the pore, is

```math
\frac{4(1-\nu)}{\mu}\,\frac{1}{2}\,\frac{1+n\,m^2}{1-n\,m^2} ,
```

that is ``(1+n\,m^2)/(1-n\,m^2)`` times that of the circle
[ekneligodaPRSA2006](@cite).

```@example thconformal
ν, μ = (3 * 1.7 - 2 * 0.6) / (2 * (3 * 1.7 + 0.6)), 0.6
n, m = 4, 0.15
H = canonical_components(inverse_property_contribution(ConformalHole(n => m), void, C₀))
Σ = (2ν, 1.0, 1.0)                                # hydrostatic in the plane, with its axial reaction
compressibility = sum(H[i, i, j, j] * Σ[j] for i in 2:3, j in 1:3)
compressibility, 2 * (1 - ν) / μ * (1 + n * m^2) / (1 - n * m^2)
```

The stress along the contour of the ellipse ``a/b=2``, ``m=1/3``, under a
tension at ``\alpha=\pi/6`` from its major axis, against the closed form of
section 9:

```@example thconformal
m, α = 1 / 3, π / 6
d = [cos(α), sin(α)]
θ = range(0, π; length = 7)
contour_stress(ConformalHole((m,)), Tens(d * transpose(d)), θ) -
    [(1 - m^2 + 2m * cos(2α) - 2cos(2(t - α))) / (1 - 2m * cos(2t) + m^2) for t in θ]
```

A transversely isotropic matrix about the axis: the circular cylinder of the
package, from its Hill tensor in that matrix, agrees with the map on every
component.

```@example thconformal
Cₜ = ti_from_constants(5.2, 1.9, 1.4, 9.0, 1.1, (1.0, 0.0, 0.0))   # C₁₁₁₁, C₁₁₂₂, C₁₁₃₃, C₃₃₃₃, C₂₃₂₃, axis third
A_map = gradient_gradient_concentration(ConformalHole(()), 0 * Cₜ, Cₜ)
A_hill = gradient_gradient_concentration(Cylinder(1.0, 1.0), 0 * Cₜ, Cₜ)
maximum(abs, canonical_components(A_map) - canonical_components(A_hill))
```

A circular hole in a plate, in plane stress: under a tension ``\Sigma_{22}``
its strains are ``3\Sigma_{22}/E`` and ``-\Sigma_{22}/E``, the values of
section 4 with ``8/E``.

```@example thconformal
E = young_modulus(C₀)
c = plane_stress_stiffness(C₀)                    # the stiffness of the plate, a tensor of the plane
H = canonical_components(inverse_property_contribution(ConformalHole(()), 0 * c, c))
E * H[1, 1, 1, 1], E * H[2, 2, 1, 1]
```

## 12. Scope

The solution is exact for a matrix that is isotropic, or transversely isotropic
about the axis of the cavity, and for a map with a finite number of terms. A
corner is reached in the limit of an infinite map only: a cut map rounds it,
and the tensors converge with the number of terms
([Prismatic pores with corners](@ref app-conformal-holes)). The coefficients
are numbers, dual numbers or symbols. [`ConformalHole`](@ref) is the
inclusion, [`contour_stress`](@ref) the stress along the contour of a hole of
the plane, and [`matrix_stress`](@ref) the stress at any point of its matrix,
for numbers and dual numbers: the point of the circle that a point of the
matrix comes from is chosen by a comparison of moduli. In a cell of the plane the ellipse is solved in a matrix of any
anisotropy, in elasticity and in conduction (section 10). Outside the method
are a map of several terms in a matrix anisotropic in the plane of the
section, a cavity of space in such a matrix, for which the elliptic
[`Cylinder`](@ref) has a Hill tensor, and holes that interact.

## Where to go next

The complex representation used on this page is derived in the appendices
[Holomorphic functions](@ref th-holomorphic-functions) and
[Complex potentials](@ref th-complex-potentials), and its anisotropic
counterpart, for the ellipse, in
[The elliptic hole in an anisotropic matrix](@ref th-lekhnitskii-ellipse); the
stress in the matrix and the insulating ellipse in an anisotropic conductor in
[The stress in the matrix](@ref th-matrix-stress) and
[Conduction around the insulating ellipse](@ref th-ellipse-conduction).
The stress along the contour and ahead of the tip is computed in an isotropic
and in a plywood plate
in [The elliptic hole, from an isotropic to an anisotropic plate](@ref app-elliptic-hole).

A shape with neither a closed form nor an exact series is the subject of the
next chapter: [Approximation by Gaussians](@ref th-gaussian-approximation)
presents the approximation, then
[Planar cracks of any contour](@ref th-gaussian-cracks) and
[Heterogeneities of any shape](@ref th-gaussian-volume) solve with it the
integral equations of a crack and of a heterogeneity.

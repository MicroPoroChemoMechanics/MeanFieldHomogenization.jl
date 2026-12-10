# [Interacting cracks](@id th-interacting-cracks)

!!! info "Before this page"
    [Crack opening displacement and compliance](@ref th-cod-tensors) for the
    isolated crack, and [Problems of the plane](@ref th-plane-problems) for the
    crack of a plane.

The schemes of a later chapter account for the other cracks through an average
medium ([Cracks seen as fractures](@ref th-fracture-compliance)). When a few
cracks lie close to each other, the stress intensity factor at a tip depends on
where exactly the others are: two collinear cracks amplify each other at their
inner tips, two stacked cracks shield each other. This page solves the problem
of ``N`` straight cracks of a plane by the method of average tractions of
[kachanov1987](@citet), for an isotropic plane and, following
[mauge1994](@citet), for an anisotropic one, then that of circular cracks of an
isotropic solid (§5).

## 1. The problem of the tractions

Crack ``k``, of center ``\underline c_k``, half-length ``l_k``, direction
``\underline m_k`` and normal ``\underline n_k``, is the segment
``\underline c_k + \xi\,\underline m_k``, ``-l_k < \xi < l_k``. Under the remote
stress ``\boldsymbol\Sigma``, the solution is the uniform field
``\boldsymbol\Sigma`` plus the field of a body whose crack faces carry the
tractions that cancel it. By linearity, this field is the sum of the fields of
each crack alone in the plane, its faces loaded by the traction
``\underline t_k(\xi)`` of the uncracked continuum on its line: the remote
traction ``\boldsymbol\Sigma\cdot\underline n_k`` plus the tractions all the other
cracks send there,

```math
\underline t_k(\xi) = \boldsymbol\Sigma\cdot\underline n_k
  + \sum_{j \neq k} \boldsymbol\sigma^{(j)}\big(\underline c_k + \xi\,\underline m_k;\ \underline t_j\big)\cdot\underline n_k ,
```

``\boldsymbol\sigma^{(j)}(\underline x;\ \underline t_j)`` the stress created at
``\underline x`` by crack ``j`` alone under the face tractions ``\underline t_j``. The
unknowns are functions: an integral equation.

## 2. The approximation of average tractions

Write ``\underline t_j = \langle\underline t_j\rangle + (\underline t_j - \langle\underline t_j\rangle)``,
``\langle\cdot\rangle`` the mean over the crack. The second part has a zero mean: it
is a self-equilibrated loading, whose field decays faster away from crack
``j``. Kachanov's approximation drops it in the field crack ``j`` sends onto the
others, keeping its uniform mean. A crack under a uniform traction has its
field in closed form, linear in the two components
``\langle t_j\rangle_n = \underline n_j\cdot\langle\underline t_j\rangle`` (opening) and
``\langle t_j\rangle_m = \underline m_j\cdot\langle\underline t_j\rangle`` (sliding). The mean
over crack ``k`` of the traction it sends defines a ``2\times 2`` block
``\boldsymbol\Lambda_{kj}``, and averaging the equation of §1 over crack ``k``
closes the problem on the means:

```math
\langle\underline t_k\rangle = \boldsymbol\Sigma\cdot\underline n_k
  + \sum_{j \neq k} \boldsymbol\Lambda_{kj}\cdot\langle\underline t_j\rangle ,
\qquad k = 1, \dots, N ,
```

a linear system of size ``2N``. Once it is solved, the traction ``\underline t_k(\xi)``
of §1, its fields sent by the means, is known along each crack, and the factors
at the tips ``\xi = \pm l`` of a crack of half-length ``l`` loaded by the
tractions ``t_n(\xi)``, ``t_m(\xi)`` are those of a crack alone (eq. 14 of
[kachanov1987](@citet)):

```math
K_{\mathrm I}^{\pm} + \mathrm i\,K_{\mathrm{II}}^{\pm}
  = \frac{1}{\sqrt{\pi l}}\int_{-l}^{l}\big(t_n(\xi) + \mathrm i\,t_m(\xi)\big)
    \sqrt{\frac{l \pm \xi}{l \mp \xi}}\,\mathrm d\xi .
```

With ``\xi = \mp l\cos\theta``, the weight becomes
``\sqrt{(l\pm\xi)/(l\mp\xi)}\,\mathrm d\xi = l\,(1 - \cos\theta)\,\mathrm d\theta``, regular on
``[0, \pi]``, and a uniform traction ``t`` gives back ``K = t\sqrt{\pi l}``.

The approximation is exact for one crack and for the means of cracks far apart;
it loses precision when the gap between two cracks becomes small against their
lengths, the neglected part of the traction being concentrated near the tips
that face each other.

## 3. The field of a loaded crack

**Isotropic plane.** In the frame ``(\underline m, \underline n)`` of a crack of
half-length ``l`` and with ``z = x + \mathrm i\,y``, the uniform face tractions
``p`` (opening) and ``\tau`` (sliding) create the stresses of Westergaard's
functions ``Z = p\,(z/\sqrt{z^2 - l^2} - 1)`` and ``Z = \tau\,(z/\sqrt{z^2 - l^2} - 1)``:

```math
\begin{aligned}
\sigma_{xx} &= p\,(\operatorname{Re}Z - y\operatorname{Im}Z') + \tau\,(2\operatorname{Im}Z + y\operatorname{Re}Z'),\\
\sigma_{yy} &= p\,(\operatorname{Re}Z + y\operatorname{Im}Z') - \tau\,y\operatorname{Re}Z',\\
\sigma_{xy} &= -p\,y\operatorname{Re}Z' + \tau\,(\operatorname{Re}Z - y\operatorname{Im}Z'),
\end{aligned}
\qquad Z' = -\frac{l^2}{(z^2 - l^2)^{3/2}} ,
```

with ``Z = z/\sqrt{z^2 - l^2} - 1`` here, the root ``\sqrt{z - l}\sqrt{z + l}`` being cut
along the crack and equal to ``z`` at infinity. On the faces ``\operatorname{Re}Z = -1``
and ``y = 0``: ``\sigma_{yy} = -p`` and ``\sigma_{xy} = -\tau``, the loading; at infinity
the field vanishes. These stresses do not depend on the elastic constants.

**Anisotropic plane.** The field is that of a free slit, the ellipse of
[The elliptic hole in an anisotropic matrix](@ref th-lekhnitskii-ellipse) flattened
(map ``z = \zeta + 1/\zeta``, of half-length 2), under the remote stress
``p\,\underline e_2\otimes\underline e_2 + \tau\,(\underline e_1\otimes\underline e_2 + \underline e_2\otimes\underline e_1)``
of the frame of the crack, minus that uniform stress: the free faces then
carry, in the difference, the tractions ``-p`` and ``-\tau``. The characteristic
roots are those of the stiffness written in the frame of the crack. The stress
on the line of a crack, ahead of its tips, is the same as in an isotropic
plane, so that collinear cracks interact as they do there [mauge1994](@cite);
any other arrangement depends on the anisotropy.

## 4. Two exact solutions

Two arrangements of collinear cracks have exact solutions, against which the
method is measured. Both use Westergaard's function ``Z(z)``, analytic outside
the cracks, which gives on the axis ``x_2 = 0`` the normal stress
``\sigma_{22} = \operatorname{Re}Z`` under a biaxial tension ``p`` at infinity; the
uniaxial tension differs from it by a uniform ``\sigma_{11}``, which leaves the
intensity factors unchanged. At a tip ``z_0``, ``K_{\mathrm I} = \lim\sqrt{2\pi(z - z_0)}\,Z``.

**Two collinear cracks** ``k < |x_1| < 1``. The function

```math
Z(z) = p\,\frac{z^2 - \lambda^2}{\sqrt{(z^2 - k^2)(z^2 - 1)}}
```

is purely imaginary on the cracks, whose faces are thus free, real on the
ligament and outside, and tends to ``p`` at infinity. The constant ``\lambda`` makes
the opening vanish at the outer tip,
``\int_k^1 (x^2 - \lambda^2)/\sqrt{(x^2 - k^2)(1 - x^2)}\,\mathrm dx = 0``. With
``x^2 = 1 - m\sin^2\varphi``, ``m = 1 - k^2``, the two integrals are the complete
elliptic integrals ``K(m)`` and ``E(m)``, so that ``\lambda^2 = E(m)/K(m)``, and with
``K_{\mathrm I}^0 = p\sqrt{\pi(1 - k)/2}`` the factor of an isolated crack of the
same length,

```math
\frac{K_{\mathrm I}(1)}{K_{\mathrm I}^0} = \frac{1 - \lambda^2}{\sqrt{1 - k^2}}\sqrt{\frac{2}{1 - k}},
\qquad
\frac{K_{\mathrm I}(k)}{K_{\mathrm I}^0} = \frac{\lambda^2 - k^2}{\sqrt{k}\,\sqrt{1 - k^2}}\sqrt{\frac{2}{1 - k}} .
```

**A periodic row** of cracks of half-length ``l`` and period ``h``. The function
``Z = p\,\sin(\pi z/h)/\sqrt{\sin^2(\pi z/h) - \sin^2(\pi l/h)}`` is purely
imaginary on the cracks, real on the ligaments, periodic, and tends to ``p`` as
``x_2 \to \pm\infty``. Near the tip ``z = l``,
``\sin^2(\pi z/h) - \sin^2(\pi l/h) \simeq (\pi/h)\sin(2\pi l/h)\,(z - l)``, whence

```math
\frac{K_{\mathrm I}}{K_{\mathrm I}^0} = \sqrt{\frac{h}{\pi l}\tan\frac{\pi l}{h}},
\qquad K_{\mathrm I}^0 = p\sqrt{\pi l} .
```

## [5. Circular cracks of a solid](@id th-interacting-penny)

The method carries over to circular cracks of an isotropic solid
[kachanovIJF1989](@cite). Crack ``k``, of center ``\underline c_k``, radius
``a_k`` and frame ``(\underline e_1^k, \underline e_2^k, \underline n_k)``,
carries on its faces a traction with a normal part ``p`` and a shear part
``\tau = \tau_1 + \mathrm i\,\tau_2`` in its frame. Each crack sends the field of
its mean traction only, and the means solve the system of §2 with blocks
``\boldsymbol\Lambda_{kj}`` of size ``3\times3``: the mean over the disk ``k`` of
the traction ``(p, \tau_1, \tau_2)`` that crack ``j`` creates under each unit
load.

**The field of a loaded circular crack.** In the frame of the crack, with the
point at ``(\rho, \varphi, z)``, ``z \ge 0``, the two lengths

```math
\ell_{1,2} = \tfrac12\Bigl(\sqrt{(a+\rho)^2 + z^2} \mp \sqrt{(a-\rho)^2 + z^2}\Bigr),
\qquad \ell_1 \le a \le \ell_2 ,
```

are the radii of the confocal oblate coordinates of the point. The stresses
are written with ``\sigma_1 = \sigma_{xx} + \sigma_{yy}``,
``\sigma_2 = \sigma_{xx} - \sigma_{yy} + 2\mathrm i\,\sigma_{xy}``, ``\sigma_z = \sigma_{zz}``
and ``\tau_z = \sigma_{xz} + \mathrm i\,\sigma_{yz}``. Under a uniform normal
traction ``p`` of the faces, with
``\psi = a\sqrt{\ell_2^2 - a^2}/(\ell_2^2 - \ell_1^2) - \arcsin(a/\ell_2)`` and
``P = \ell_1^4 + a^2(2a^2 + 2z^2 - 3\rho^2)``,

```math
\begin{aligned}
\sigma_z &= \frac{2p}{\pi}\Bigl[\psi - \frac{a z^2 P}{(\ell_2^2-\ell_1^2)^3\sqrt{\ell_2^2-a^2}}\Bigr],\\
\sigma_1 &= \frac{2p}{\pi}\Bigl[(1+2\nu)\,\psi + \frac{a z^2 P}{(\ell_2^2-\ell_1^2)^3\sqrt{\ell_2^2-a^2}}\Bigr],
\end{aligned}
```

and ``\sigma_2``, ``\tau_z`` and the four stresses of a uniform shear traction
``\tau`` are the elementary solutions of Fabrikant as Appendix A1 of
[kachanovIJF1989](@citet) gives them. On the crack (``z = 0``, ``\rho < a``),
``\ell_2 = a`` makes ``\psi = -\pi/2``: ``\sigma_z = -p`` and
``\sigma_{xx} + \sigma_{yy} = -(1+2\nu)p``; in the plane off the crack,
``\sigma_z`` is the classical
``(2p/\pi)\bigl[(\rho^2/a^2 - 1)^{-1/2} - \arcsin(a/\rho)\bigr]``. Below the
plane, ``z < 0``, the field follows by symmetry: the faces open symmetrically
under ``p`` (``\sigma_{xz}``, ``\sigma_{yz}`` odd in ``z``, the other stresses even),
antisymmetrically under ``\tau`` (the opposite parities). The package checks
these fields against the equations they must solve, at points above and below
the plane: equilibrium ``\underline{\operatorname{div}}\,\boldsymbol\sigma = \underline 0``,
the compatibility of Beltrami and Michell,
``\Delta\boldsymbol\sigma + \operatorname{\mathbf{grad}}\,\underline{\operatorname{grad}}\,\operatorname{tr}\boldsymbol\sigma/(1+\nu) = \boldsymbol 0``
(both by automatic differentiation, to the rounding of the arithmetic), and the
tractions ``-p`` and ``-\tau`` on the faces.

**The factors from a traction.** A circular crack whose faces carry a traction
``p(\underline x)``, ``\tau(\underline x)``, not uniform, has at the point of
angle ``\varphi`` of its front

```math
\begin{aligned}
K_{\mathrm I} &= \frac{1}{\pi^{3/2}\sqrt a}\iint_{\text{disk}}
  \frac{\sqrt{a^2-\rho_0^2}}{\lambda^2}\,p\,\mathrm dS ,\\
K_{\mathrm{II}} + \mathrm i\,K_{\mathrm{III}} &= \frac{1}{\pi^{3/2}\sqrt a}\iint_{\text{disk}}
  \sqrt{a^2-\rho_0^2}\,\Bigl[\frac{\mathrm e^{-\mathrm i\varphi}\,\tau}{\lambda^2}\\
&\qquad+ \frac{\nu}{2-\nu}\,\frac{\mathrm e^{\mathrm i\varphi}(3a - \omega)\,\bar\tau}{a\,(a-\omega)^2}\Bigr]\mathrm dS ,
\end{aligned}
```

``\lambda`` the distance from the front point ``\underline E`` to the point
``(\rho_0, \varphi_0)`` of the disk and ``\omega = \rho_0\,\mathrm e^{\mathrm i(\varphi-\varphi_0)}``
(eqs. 2.5 and 2.6 of the article, after Fabrikant, here in the usual
normalization ``K = \lim\sqrt{2\pi s}\,\sigma``, ``\sqrt{2\pi}`` times theirs).
Both kernels are singular at ``\underline E``. In polar coordinates
``(\lambda, \xi)`` about ``\underline E``, ``\xi`` the angle from the inward
radius, the disk is ``|\xi| < \pi/2``, ``0 < \lambda < 2a\cos\xi``,
``a^2 - \rho_0^2 = \lambda(2a\cos\xi - \lambda)`` and ``\mathrm dS = \lambda\,\mathrm d\lambda\,\mathrm d\xi``,
so that the weight of mode I is ``\sqrt{(2a\cos\xi - \lambda)/\lambda}\,\mathrm d\lambda\,\mathrm d\xi``.
The change ``\lambda = 2a\cos\xi\,\sin^2(t/2)``, ``0 < t < \pi``, turns it into

```math
\sqrt{\frac{2a\cos\xi - \lambda}{\lambda}}\,\mathrm d\lambda = a\cos\xi\,(1 + \cos t)\,\mathrm dt ,
```

regular. In the second kernel, ``a - \omega = \lambda\,\mathrm e^{-\mathrm i\xi}`` (the
point is ``\underline E`` minus ``\lambda`` along the direction at ``\xi`` from the
inward radius), so that ``\lambda^2/(a-\omega)^2 = \mathrm e^{2\mathrm i\xi}`` and
``3a - \omega = 2a + \lambda\,\mathrm e^{-\mathrm i\xi}``: the bracket times
``\lambda^2`` is bounded, and both integrals are regular in ``(\xi, t)``. A uniform
traction gives back the factors of an isolated crack,
``K_{\mathrm I} = 2p\sqrt{a/\pi}``,
``K_{\mathrm{II}} = 4\tau\sqrt{a/\pi}\cos\varphi/(2-\nu)`` and
``K_{\mathrm{III}} = -4(1-\nu)\tau\sqrt{a/\pi}\sin\varphi/(2-\nu)`` for a shear
along ``\underline e_1``.

## 6. In the package

[`sif`](@ref) on a list of `center => crack` pairs, each crack a
[`RibbonCrack`](@ref) of a plane or a circular [`PennyCrack`](@ref) of a solid,
returns the factors of each crack (at its two tips, or along its front) and
its mean traction; the stiffness selects the field of §3 or §5. The syntax is
in [Cracks](@ref man-cracks), and the application
[Interacting cracks](@ref app-interacting-cracks) compares the method with the
exact solutions Kachanov quotes and with the values of Kachanov and Laures.

## Where to go next

Next in this chapter: [Cracks seen as fractures](@ref th-fracture-compliance) — the share of each crack family in the compliance under each scheme, read as the compliance of a set of fractures; sets of fractures, and three orthogonal ones.

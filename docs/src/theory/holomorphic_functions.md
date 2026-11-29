# [Holomorphic functions and conformal maps](@id th-holomorphic-functions)

!!! info "Before this page"
    Only the calculus of functions of two real variables. The page supports
    [Complex potentials of plane elasticity](@ref th-complex-potentials) and
    [Holes given by a conformal map](@ref th-conformal-mapping).

A point of the plane, of coordinates ``(x,y)``, is the complex number
``z=x+\mathrm{i}\,y``, of conjugate ``\bar z=x-\mathrm{i}\,y``. The
plane problems of elasticity are solved with the functions of ``z`` that have a
derivative in the complex sense and with the maps they define. This appendix
gives the part of their theory that those solutions use: the derivatives
(section 1), harmonic and biharmonic functions (sections 2 and 3), the
integrals along a contour, which give the theorems of Cauchy and of the
residues (section 4), the Cauchy integrals and their values on the contour, a
closed curve or the real axis (section 5), their special forms on the unit circle (section 6), the logarithm
(section 7) and the conformal maps (section 8). The proofs are given when they
are short, and the sections of [Muskhelishvili](@cite muskhelishvili1977) are
quoted otherwise.

## 1. Derivatives with respect to ``z`` and ``\bar z``

A function ``f(x,y)`` with complex values is differentiated along the two
operators

```math
\frac{\partial}{\partial z}=\frac12\Bigl(\frac{\partial}{\partial x}-\mathrm{i}\,\frac{\partial}{\partial y}\Bigr),
\qquad
\frac{\partial}{\partial\bar z}=\frac12\Bigl(\frac{\partial}{\partial x}+\mathrm{i}\,\frac{\partial}{\partial y}\Bigr) .
```

They act as if ``z`` and ``\bar z`` were independent variables:
``\partial z/\partial z=\partial\bar z/\partial\bar z=1`` and
``\partial\bar z/\partial z=\partial z/\partial\bar z=0``; the rules of the
product and of the chain hold; the conjugation exchanges them,
``\overline{\partial f/\partial z}=\partial\bar f/\partial\bar z``. Their
product is a quarter of the Laplacian:

```math
4\,\frac{\partial^2}{\partial z\,\partial\bar z}
=\Bigl(\frac{\partial}{\partial x}-\mathrm{i}\,\frac{\partial}{\partial y}\Bigr)\Bigl(\frac{\partial}{\partial x}+\mathrm{i}\,\frac{\partial}{\partial y}\Bigr)
=\frac{\partial^2}{\partial x^2}+\frac{\partial^2}{\partial y^2}=\Delta .
```

For an increment ``h=h_x+\mathrm{i}\,h_y``, with ``h_x=(h+\bar h)/2`` and
``h_y=(h-\bar h)/(2\mathrm{i})``,

```math
f(z+h)-f(z)=\frac{\partial f}{\partial x}\,h_x+\frac{\partial f}{\partial y}\,h_y+o(\lvert h\rvert)
=\frac{\partial f}{\partial z}\,h+\frac{\partial f}{\partial\bar z}\,\bar h+o(\lvert h\rvert) .
```

**Holomorphic functions.** The ratio ``(f(z+h)-f(z))/h`` has a limit that does
not depend on the direction of ``h`` if and only if the coefficient of
``\bar h`` vanishes. A function is holomorphic in a domain when, at every
point of it,

```math
\frac{\partial f}{\partial\bar z}=0 ,
\qquad\text{and then}\qquad
f'(z)=\frac{\partial f}{\partial z}=\frac{\partial f}{\partial x}=-\mathrm{i}\,\frac{\partial f}{\partial y} .
```

With ``f=P+\mathrm{i}\,Q``, the real and imaginary parts of
``\partial f/\partial\bar z=0`` are the Cauchy–Riemann equations

```math
\frac{\partial P}{\partial x}=\frac{\partial Q}{\partial y},
\qquad
\frac{\partial P}{\partial y}=-\frac{\partial Q}{\partial x} .
```

Polynomials of ``z``, the exponential, ``1/z`` away from the origin and their
sums, products and compositions are holomorphic; ``\bar z`` is not. The
conjugate of a holomorphic function, ``\overline{f(z)}``, is a function of
``\bar z`` alone:
``\partial\overline{f(z)}/\partial z=\overline{\partial f/\partial\bar z}=0``
and ``\partial\overline{f(z)}/\partial\bar z=\overline{f'(z)}``.

The Jacobian matrix of ``(x,y)\mapsto(P,Q)`` for
``f(z)=\mathrm{e}^{z}+1/z`` satisfies the two equations, its first column is
``f'``, and the Laplacian of ``P`` vanishes:

```@example thholo
using ForwardDiff

h(z) = exp(z) + 1 / z                             # holomorphic away from the origin
X(x) = (w = h(complex(x[1], x[2])); [real(w), imag(w)])
x = [0.7, -0.4]
J = ForwardDiff.jacobian(X, x)                    # ∂(P, Q)/∂(x, y)
HP = ForwardDiff.hessian(x -> X(x)[1], x)
z₀ = complex(x[1], x[2])
(J[1, 1] - J[2, 2], J[1, 2] + J[2, 1], complex(J[1, 1], J[2, 1]) - (exp(z₀) - 1 / z₀^2), HP[1, 1] + HP[2, 2])
```

## 2. Harmonic functions

The real and the imaginary parts of a holomorphic function are harmonic:
``\Delta f=4\,\partial(\partial f/\partial\bar z)/\partial z=0``, and the
Laplacian is a real operator, so that ``\Delta P=\Delta Q=0``. The two are
called conjugate: each determines the other, up to a constant, through the
Cauchy–Riemann equations.

**Conversely**, on a simply connected domain, every real harmonic function
``P`` is the real part of a holomorphic function. The function
``g=2\,\partial P/\partial z`` is holomorphic, since
``\partial g/\partial\bar z=\Delta P/2=0``. On a simply connected domain a
holomorphic function has a primitive ``f``, ``f'=g`` (Cauchy's theorem). Then
``\partial(P-\operatorname{Re}f)/\partial z=g/2-f'/2=0``; the function
``P-\operatorname{Re}f`` is real, so that its derivative with respect to
``\bar z``, the conjugate of the former, vanishes too: it is a constant, which
is added to ``f``. On a domain with a hole the primitive may take another value
after one turn around it (section 7).

## 3. Biharmonic functions

The stress function of plane elasticity satisfies ``\Delta\Delta F=0``
([Complex potentials of plane elasticity](@ref th-complex-potentials)). On a
simply connected domain, every real biharmonic function is

```math
F=\operatorname{Re}\bigl[\bar z\,\varphi(z)+\chi(z)\bigr] ,
```

with ``\varphi`` and ``\chi`` holomorphic: the form of Goursat
([Muskhelishvili](@cite muskhelishvili1977), section 31, equation (31.2)). It
follows from ``\Delta\Delta F=16\,\partial^4F/\partial z^2\partial\bar z^2=0``
by integrating twice.

- Let ``G=\partial^2F/\partial z\,\partial\bar z=\Delta F/4``, real. It is
  harmonic, so that ``2\,\partial G/\partial z`` is holomorphic (section 2);
  let ``\varphi`` be a function whose second derivative is
  ``2\,\partial G/\partial z``. Then ``G-\operatorname{Re}\varphi'`` is real and
  its derivative with respect to ``z`` vanishes: it is a constant, added to
  ``\varphi'`` by a term proportional to ``z`` in ``\varphi``. Thus
  ``\Delta F=4\operatorname{Re}\varphi'(z)``.
- The function ``\operatorname{Re}(\bar z\,\varphi)=\tfrac12(\bar z\,\varphi+z\,\bar\varphi)``
  has ``\partial^2/\partial z\,\partial\bar z=\tfrac12(\varphi'+\overline{\varphi'})=\operatorname{Re}\varphi'``.
  The difference ``F-\operatorname{Re}(\bar z\,\varphi)`` is therefore
  harmonic, the real part of a holomorphic ``\chi`` (section 2).

Conversely every such ``F`` is biharmonic, since ``\Delta F=4\operatorname{Re}\varphi'``
is harmonic. The check, with symbols, on ``z^3`` for the Cauchy–Riemann
equations and on ``\varphi=z^2``, ``\chi=z^4`` for the form of Goursat:

```@example thholo
import Symbolics

Symbolics.@variables x y
z = x + im * y
D₁, D₂ = Symbolics.Differential(x), Symbolics.Differential(y)
∂(D, F) = Symbolics.expand_derivatives(D(F))
Δ(F) = ∂(D₁, ∂(D₁, F)) + ∂(D₂, ∂(D₂, F))
cube = z * z * z
P, Q = real(cube), imag(cube)
Symbolics.simplify.((∂(D₁, P) - ∂(D₂, Q), ∂(D₂, P) + ∂(D₁, Q), Δ(P)); expand = true)
```

```@example thholo
φ, χ = z * z, z * z * z * z
F = real(conj(z) * φ + χ)
Symbolics.simplify.((Δ(Δ(F)), Δ(F) - 4real(2z)); expand = true)   # ΔΔF and ΔF - 4 Re φ′
```

## 4. Integrals along a contour: the theorems of Cauchy and of the residues

The potentials of elasticity are found by integrating holomorphic functions
along the contour of a hole. Let ``L`` be a closed contour, simple and smooth
by pieces, ``S^+`` the bounded region it encloses and ``S^-`` the unbounded one
outside. ``L`` is run in the positive direction, the one that leaves ``S^+`` on
the left, that is counterclockwise for a circle. Along it,
``\mathrm{d}z=\mathrm{d}x+\mathrm{i}\,\mathrm{d}y``.

![A closed contour L run counterclockwise, the region S⁺ on its left and S⁻ outside; poles z₁, …, zₙ inside, each cut out by a small circle Cₖ](../assets/theory/cauchy_residues.svg)

**Green's formula in complex form.** For ``f`` continuously differentiable on
``S^+`` and up to ``L``, Green's formula
``\oint_L P\,\mathrm{d}x+Q\,\mathrm{d}y=\iint_{S^+}(\partial Q/\partial x-\partial P/\partial y)\,\mathrm{d}x\,\mathrm{d}y``
with ``P=f`` and ``Q=\mathrm{i}f`` gives

```math
\oint_L f\,\mathrm{d}z
=\iint_{S^+}\Bigl(\mathrm{i}\,\frac{\partial f}{\partial x}-\frac{\partial f}{\partial y}\Bigr)\mathrm{d}x\,\mathrm{d}y
=2\mathrm{i}\iint_{S^+}\frac{\partial f}{\partial\bar z}\,\mathrm{d}x\,\mathrm{d}y .
```

**Cauchy's theorem.** If ``f`` is holomorphic in ``S^+`` and continuous up to
``L``, the right-hand side vanishes:

```math
\oint_L f(z)\,\mathrm{d}z=0 .
```

The proof above assumes ``f'`` continuous, which is the case of every function
of this documentation; Goursat's argument removes the assumption. The theorem
is what makes a primitive exist on a simply connected domain (section 2): the
integral from a fixed point to ``z`` does not depend on the path.

**Cauchy's formula.** Let ``z`` be a point of ``S^+``. The function
``f(t)/(t-z)`` of ``t`` is holomorphic in ``S^+`` except at ``z``. Cut out a
small circle ``C_\varepsilon`` of center ``z`` and radius ``\varepsilon``: on
the region between ``L`` and ``C_\varepsilon``, whose boundary is ``L`` run
positively and ``C_\varepsilon`` run clockwise, the theorem gives
``\oint_L=\oint_{C_\varepsilon}``, both run counterclockwise. With
``t=z+\varepsilon\,\mathrm{e}^{\mathrm{i}\theta}``,
``\mathrm{d}t=\mathrm{i}\,\varepsilon\,\mathrm{e}^{\mathrm{i}\theta}\,\mathrm{d}\theta``,

```math
\frac{1}{2\pi\mathrm{i}}\oint_{C_\varepsilon}\frac{f(t)}{t-z}\,\mathrm{d}t
=\frac{1}{2\pi}\int_0^{2\pi}f\bigl(z+\varepsilon\,\mathrm{e}^{\mathrm{i}\theta}\bigr)\,\mathrm{d}\theta
\xrightarrow[\varepsilon\to 0]{}f(z),
```

and the left-hand side does not depend on ``\varepsilon``:

```math
f(z)=\frac{1}{2\pi\mathrm{i}}\oint_L\frac{f(t)}{t-z}\,\mathrm{d}t\qquad(z\in S^+) .
```

![Left: the region between L, run counterclockwise, and the small circle C_ε around z, run clockwise, the region on the left of both. Right: a cut joins C_ε to L, and its two sides are run in opposite directions](../assets/theory/cauchy_formula.svg)

A cut from ``C_\varepsilon`` to ``L`` (right) makes the region simply
connected; its two sides, run in opposite directions, cancel.

**The residue theorem.** Let now ``f`` be holomorphic in ``S^+`` except at the
points ``z_1,\dots,z_n``, where it has poles. Near ``z_k``, ``f`` is the sum of
a function holomorphic at ``z_k`` and of its principal part,

```math
G_k(z)=\frac{c_{k,1}}{z-z_k}+\frac{c_{k,2}}{(z-z_k)^2}+\dots+\frac{c_{k,p_k}}{(z-z_k)^{p_k}} ,
```

``p_k`` being the order of the pole. Cut out a small circle ``C_k`` around each
pole, as in the figure. Cauchy's theorem on the region that remains gives
``\oint_L f\,\mathrm{d}z=\sum_k\oint_{C_k}f\,\mathrm{d}z``, all run
counterclockwise. On ``C_k`` the holomorphic part integrates to zero, and with
``z=z_k+\varepsilon\,\mathrm{e}^{\mathrm{i}\theta}``

```math
\oint_{C_k}\frac{\mathrm{d}z}{(z-z_k)^{j}}
=\mathrm{i}\,\varepsilon^{1-j}\int_0^{2\pi}\mathrm{e}^{\mathrm{i}(1-j)\theta}\,\mathrm{d}\theta
=\begin{cases}2\pi\mathrm{i}, & j=1,\\ 0, & j\ge 2 .\end{cases}
```

Only the coefficient of ``1/(z-z_k)`` survives; it is the residue of ``f`` at
``z_k``, and

```math
\oint_L f(z)\,\mathrm{d}z=2\pi\mathrm{i}\sum_{k=1}^{n}\operatorname{Res}(f,z_k),
\qquad
\operatorname{Res}(f,z_k)=c_{k,1} .
```

The residue is read without expanding ``f``. Multiplying by
``(z-z_k)^{p_k}`` makes the function holomorphic at ``z_k``, with ``c_{k,1}`` as
coefficient of ``(z-z_k)^{p_k-1}``, so that

```math
\operatorname{Res}(f,z_k)=\frac{1}{(p_k-1)!}\,\lim_{z\to z_k}\frac{\mathrm{d}^{p_k-1}}{\mathrm{d}z^{p_k-1}}\Bigl[(z-z_k)^{p_k}f(z)\Bigr],
\qquad
\operatorname{Res}\Bigl(\frac{g}{h},z_k\Bigr)=\frac{g(z_k)}{h'(z_k)}
```

for a simple pole of a ratio whose denominator has a simple zero at ``z_k``.
Cauchy's formula is the case of a single simple pole, at ``z``, of residue
``f(z)``. The integral of a function with three poles, two simple and one double,
computed by the trapezoidal rule on a circle that encloses them, and the sum of
their residues:

```@example thholo
z₁, z₂, z₃ = 0.3 + 0.2im, -0.4 + 0.1im, 0.1 - 0.5im
g(z) = exp(z) / ((z - z₁) * (z - z₂) * (z - z₃)^2)
n = 400
ts = cis.(2π * (0:(n - 1)) / n)                    # the unit circle, dt = i t dθ
contour = sum(g(t) * im * t for t in ts) * 2π / n
res₁ = exp(z₁) / ((z₁ - z₂) * (z₁ - z₃)^2)
res₂ = exp(z₂) / ((z₂ - z₁) * (z₂ - z₃)^2)
g₃(z) = exp(z) / ((z - z₁) * (z - z₂))             # (z - z₃)² g, holomorphic at z₃
res₃ = g₃(z₃) * (1 - 1 / (z₃ - z₁) - 1 / (z₃ - z₂)) # its derivative at z₃
abs(contour - 2π * im * (res₁ + res₂ + res₃))
```

## 5. Cauchy integrals

A boundary condition gives the values of a function on the contour only. The
Cauchy integral builds from such values a function holomorphic off the
contour ([Muskhelishvili](@cite muskhelishvili1977), section 66): for ``f``
given on ``L``,

```math
F(z)=\frac{1}{2\pi\mathrm{i}}\int_L\frac{f(t)}{t-z}\,\mathrm{d}t ,
```

holomorphic in ``S^+`` and in ``S^-``, and zero at infinity. Whether it
returns ``f`` depends on the side, and the four cases are the tools of every
hole problem (Muskhelishvili's section 70, equations (70.1), (70.2), (70.1′)
and (70.2′)).

![The two cases of the Cauchy integral: z in S⁺ inside the contour L; z in S⁻, between L and a circle Γ_R that encloses both, R tending to infinity](../assets/theory/cauchy_integral_sides.svg)

**A function holomorphic inside.** If ``f`` is holomorphic in ``S^+`` and
continuous up to ``L``, Cauchy's formula and Cauchy's theorem give

```math
\frac{1}{2\pi\mathrm{i}}\oint_L\frac{f(t)}{t-z}\,\mathrm{d}t=
\begin{cases} f(z), & z\in S^+,\\ 0, & z\in S^- ,\end{cases}
```

the second because ``f(t)/(t-z)`` is then holomorphic in ``S^+``.

**A function holomorphic outside.** Let ``f`` be holomorphic in ``S^-``,
including at infinity, that is
``f(z)=f(\infty)+\frac{d_1}{z}+\frac{d_2}{z^2}+\cdots`` for ``\lvert z\rvert``
large, and continuous up to ``L``. Take first ``f(\infty)=0``, and a circle
``\Gamma_R`` of radius ``R`` that encloses ``L`` and ``z``. For ``z`` in
``S^-``, Cauchy's formula on the region between ``L`` and ``\Gamma_R`` reads
``f(z)=\frac{1}{2\pi\mathrm{i}}\oint_{\Gamma_R}\frac{f(t)}{t-z}\mathrm{d}t-\frac{1}{2\pi\mathrm{i}}\oint_L\frac{f(t)}{t-z}\mathrm{d}t``,
both run counterclockwise, ``L`` being run with that region on its right.
Since ``\lvert f(t)\rvert\le C/R`` on ``\Gamma_R``, the first integral is at most
``C/(R-\lvert z\rvert)``; it does not depend on ``R``, so it is zero. Adding
the constant ``f(\infty)``, whose integral is ``0`` for ``z\in S^-`` and
``f(\infty)`` for ``z\in S^+``,

```math
\frac{1}{2\pi\mathrm{i}}\oint_L\frac{f(t)}{t-z}\,\mathrm{d}t=
\begin{cases} f(\infty), & z\in S^+,\\ -f(z)+f(\infty), & z\in S^- ,\end{cases}
```

the first case following in the same way from Cauchy's theorem between ``L``
and ``\Gamma_R``. The minus sign comes from the direction of ``L``, which
leaves ``S^-`` on its right.

**Functions with poles.** The two results extend to functions that have
poles, by subtracting their principal parts (equations (70.3), (70.4), (70.3′)
and (70.4′)). Let ``f`` be holomorphic in ``S^+`` and continuous up to ``L``,
except at the points ``z_1,\dots,z_n`` of ``S^+`` where it has poles of
principal parts ``G_1,\dots,G_n``. Then
``f_0=f-\sum_kG_k`` is holomorphic in ``S^+``, and each ``G_k`` is holomorphic
in ``S^-`` and zero at infinity; the first pair of formulas applied to ``f_0``
and the second to each ``G_k`` give

```math
\frac{1}{2\pi\mathrm{i}}\oint_L\frac{f(t)}{t-z}\,\mathrm{d}t=
\begin{cases} f(z)-\displaystyle\sum_{k=1}^{n}G_k(z), & z\in S^+,\\[2mm] -\displaystyle\sum_{k=1}^{n}G_k(z), & z\in S^- .\end{cases}
```

Let ``f`` instead be holomorphic in ``S^-`` except at the points
``z_1,\dots,z_n`` of ``S^-`` and at infinity, where it has poles of principal
parts ``G_1,\dots,G_n`` and the polynomial
``G_\infty(z)=c_{\infty,0}+c_{\infty,1}\,z+\dots+c_{\infty,p}\,z^{p}``. Then
``f_0=f-\sum_kG_k-G_\infty`` is holomorphic in ``S^-`` and zero at infinity,
while the ``G_k`` and ``G_\infty`` are holomorphic in ``S^+``:

```math
\frac{1}{2\pi\mathrm{i}}\oint_L\frac{f(t)}{t-z}\,\mathrm{d}t=
\begin{cases} \displaystyle\sum_{k=1}^{n}G_k(z)+G_\infty(z), & z\in S^+,\\[2mm] -f(z)+\displaystyle\sum_{k=1}^{n}G_k(z)+G_\infty(z), & z\in S^- .\end{cases}
```

These formulas compute the integrals of the hole problems without any
quadrature: each integrand is split into parts holomorphic on one side.

**On the contour: the principal value.** At a point ``t_0`` of the contour the
integral diverges, and its value is defined by cutting out a small arc. Let
``L`` be an arc from ``a`` to ``b``, ``t_0`` a point of it, and ``t_1``,
``t_2`` the points of ``L`` at the distance ``\varepsilon`` from ``t_0``, before
and after it. The principal value is the limit, as ``\varepsilon\to0``, of the
integral over ``L`` without the arc ``t_1t_2`` (Muskhelishvili's section 67).
Writing
``f(t)=f(t_0)+(f(t)-f(t_0))``,

```math
\begin{aligned}
\frac{1}{2\pi\mathrm{i}}\int_{L\setminus t_1t_2}\frac{f(t)}{t-t_0}\,\mathrm{d}t
&=\frac{1}{2\pi\mathrm{i}}\int_{L\setminus t_1t_2}\frac{f(t)-f(t_0)}{t-t_0}\,\mathrm{d}t\\
&\quad+\frac{f(t_0)}{2\pi\mathrm{i}}\Bigl[\ln\frac{b-t_0}{t_2-t_0}+\ln\frac{t_1-t_0}{a-t_0}\Bigr] .
\end{aligned}
```

The first integrand is bounded when ``f`` is differentiable (Muskhelishvili
asks for a Hölder condition), and the integral tends to an ordinary one. In the
bracket, ``\ln\frac{b-t_0}{a-t_0}+\ln\frac{t_1-t_0}{t_2-t_0}``, the last ratio
tends to ``-1`` since ``t_1`` and ``t_2`` lie on either side of ``t_0`` at the
same distance, and its logarithm to ``\mathrm{i}\pi``, the logarithms taking
the determination that is continuous from the left of the arc. Hence (equation
(67.7))

```math
\mathrm{PV}\,\frac{1}{2\pi\mathrm{i}}\int_L\frac{f(t)}{t-t_0}\,\mathrm{d}t
=\frac12\,f(t_0)+\frac{f(t_0)}{2\pi\mathrm{i}}\,\ln\frac{b-t_0}{a-t_0}
+\frac{1}{2\pi\mathrm{i}}\int_L\frac{f(t)-f(t_0)}{t-t_0}\,\mathrm{d}t .
```

![An arc L from a to b; the small arc between t₁ and t₂ around t₀ is removed for the principal value, and z tends to t₀ from the left of the direction of travel, side +, or from its right, side −](../assets/theory/plemelj_arc.svg)

**The formulas of Plemelj.** The Cauchy integral ``F(z)`` has two limits at
``t_0``: ``F^+(t_0)`` when ``z`` comes from the left of the direction of
travel, ``F^-(t_0)`` from its right. With the same splitting,

```math
F(z)=\frac{1}{2\pi\mathrm{i}}\int_L\frac{f(t)-f(t_0)}{t-z}\,\mathrm{d}t
+\frac{f(t_0)}{2\pi\mathrm{i}}\Bigl[\ln\frac{b-z}{t_2-z}+\ln\frac{t_2-z}{t_1-z}+\ln\frac{t_1-z}{a-z}\Bigr] .
```

The first integral is continuous across ``L`` at ``t_0`` (Muskhelishvili's
section 68), and
the first and last logarithms tend to those of ``t_0``. The middle one is the
angle under which the arc ``t_1t_2`` is seen from ``z``: it tends to
``\pi`` when ``z`` comes from the left, to ``-\pi`` from the right, so that
``\ln\frac{t_2-z}{t_1-z}\to\pm\mathrm{i}\pi``. Comparing with the principal
value, in which the same terms gave ``\mathrm{i}\pi`` once,

```math
\begin{aligned}
F^{\pm}(t_0)&=\pm\frac12\,f(t_0)+\mathrm{PV}\,\frac{1}{2\pi\mathrm{i}}\int_L\frac{f(t)}{t-t_0}\,\mathrm{d}t,\\
F^+(t_0)-F^-(t_0)&=f(t_0),\\
\frac{F^+(t_0)+F^-(t_0)}{2}&=\mathrm{PV}\,\frac{1}{2\pi\mathrm{i}}\int_L\frac{f(t)}{t-t_0}\,\mathrm{d}t
\end{aligned}
```

(equations (68.2) to (68.5)). The Cauchy integral jumps by the density across
the contour, and its mean value on the contour is the principal value.

**Boundary values.** Not every function given on ``L`` is the boundary value
of a function holomorphic on one side: the real and imaginary parts of a
holomorphic function are conjugate (section 2), and one determines the other.
The Cauchy integral tells which (Muskhelishvili's section 73, equations (73.1)
and (73.2)):

- ``f`` is the boundary value of a function holomorphic in ``S^+`` if and only
  if ``\frac{1}{2\pi\mathrm{i}}\oint_L\frac{f(t)}{t-z}\,\mathrm{d}t=0`` for every
  ``z`` in ``S^-``;
- ``f`` is the boundary value of a function holomorphic in ``S^-``, including
  at infinity, if and only if
  ``\frac{1}{2\pi\mathrm{i}}\oint_L\frac{f(t)}{t-z}\,\mathrm{d}t=a``, a constant,
  for every ``z`` in ``S^+``; then ``a`` is the value of that function at
  infinity.

The conditions are necessary by the four cases above. They are sufficient: in
the first case the Cauchy integral ``F`` is zero in ``S^-``, so that
``F^-=0`` and, by Plemelj, ``F^+=f``; in the second,
``F(z)=-\frac{1}{2\pi\mathrm{i}}\oint_L\frac{f(t)}{t-z}\mathrm{d}t+a`` is
holomorphic in ``S^-``, zero in ``S^+`` and jumps by ``-f``, so that
``F^-=f``.

**On the real axis.** A function of time that vanishes before an instant has a
transform holomorphic in a half-plane, and the contour becomes the real axis
([Muskhelishvili](@cite muskhelishvili1977), sections 71 and 72). Run from
``-\infty`` to ``+\infty``, the axis leaves the upper half-plane ``S^+`` on its
left and the lower one ``S^-`` on its right.

![Left: the segment from −R to R closed in S⁻ by the half-circle C_R, the boundary of the half-disk run counterclockwise around z. Right: the real axis indented above t₀ by the half-circle C_ε, as z tends to t₀ from S⁻](../assets/theory/real_axis_contours.svg)

Let ``f`` be holomorphic in
``S^-``, continuous up to the axis, and tend to zero at infinity. For ``z`` in
``S^-``, close the segment ``[-R,R]`` by the half-circle ``C_R`` of radius
``R`` in ``S^-``; the boundary of the half-disc, run counterclockwise, is the
segment from ``R`` to ``-R`` followed by ``C_R``, and Cauchy's formula gives
``-\int_{-R}^{R}\frac{f(t)}{t-z}\,\mathrm{d}t+\int_{C_R}\frac{f(t)}{t-z}\,\mathrm{d}t=2\pi\mathrm{i}\,f(z)``.
The integral over ``C_R`` is at most ``\pi R\,\max_{C_R}\lvert f\rvert/(R-\lvert z\rvert)``,
which tends to zero, so that

```math
\frac{1}{2\pi\mathrm{i}}\int_{-\infty}^{+\infty}\frac{f(t)}{t-z}\,\mathrm{d}t=
\begin{cases} 0, & z\in S^+,\\ -f(z), & z\in S^- ,\end{cases}
```

the first case by Cauchy's theorem. The limit from ``S^-`` of a Cauchy
integral on the axis is its integral along the axis indented above ``t_0`` by
the half-circle ``C_\varepsilon`` (figure, right), which contributes the
half-residue ``-f(t_0)/2``. The formulas of Plemelj hold on the axis
as on an arc: the Cauchy integral ``F`` is zero on the side ``+`` and equal to
``-f`` on the side ``-``, so that ``F^+-F^-=f`` holds, while
``F^++F^-=-f(t_0)`` equals the principal value
``\frac{1}{\mathrm{i}\pi}\,\mathrm{PV}\!\int\frac{f(t)}{t-t_0}\,\mathrm{d}t``. Hence

```math
\begin{aligned}
f(t_0)&=\frac{\mathrm{i}}{\pi}\,\mathrm{PV}\!\int_{-\infty}^{+\infty}\frac{f(t)}{t-t_0}\,\mathrm{d}t ,\\
\operatorname{Re}f(t_0)&=-\frac1\pi\,\mathrm{PV}\!\int_{-\infty}^{+\infty}\frac{\operatorname{Im}f(t)}{t-t_0}\,\mathrm{d}t,\\
\operatorname{Im}f(t_0)&=\frac1\pi\,\mathrm{PV}\!\int_{-\infty}^{+\infty}\frac{\operatorname{Re}f(t)}{t-t_0}\,\mathrm{d}t :
\end{aligned}
```

the real and imaginary parts of ``f`` on the axis determine each other, a pair
of Hilbert transforms; for a function holomorphic in ``S^+`` the two signs
change. The function ``f(z)=1/(1+\mathrm{i}z)``, whose pole ``z=\mathrm{i}`` lies in
``S^+``, has ``\operatorname{Re}f=1/(1+t^2)`` and ``\operatorname{Im}f=-t/(1+t^2)``
on the axis; the principal value, written as an ordinary integral by pairing
``t_0\pm u``, gives the second from the first:

```@example thholo
using QuadGK
A(t) = 1 / (1 + t^2)                              # Re f on the axis
B_hilbert(t₀) = quadgk(u -> (A(t₀ + u) - A(t₀ - u)) / u, 0, Inf)[1] / π
[B_hilbert(t₀) - (-t₀ / (1 + t₀^2)) for t₀ in (-2.0, 0.3, 1.7)]
```

## 6. Series and Cauchy integrals on the unit circle

The domains of this documentation are the outside of a hole, mapped on the
outside of the unit disk (section 8). On the unit circle ``\gamma``, run
counterclockwise, the formulas of section 5 take simpler forms, and the series
give a second way to the same results.

**Laurent series.** A function ``f`` holomorphic for
``\lvert\zeta\rvert>1`` is the sum of its Laurent series

```math
f(\zeta)=\sum_{k=-\infty}^{+\infty}c_k\,\zeta^{k},
\qquad
c_k=\frac{1}{2\pi\mathrm{i}}\oint_{\lvert\zeta\rvert=r}\frac{f(\zeta)}{\zeta^{k+1}}\,\mathrm{d}\zeta\quad(r>1) .
```

If ``f`` is bounded by ``M`` at infinity, ``\lvert c_k\rvert\le M\,r^{-k}``
for every large ``r``: the coefficients of the positive powers vanish, and
``f=\sum_{k\ge0}c_k\,\zeta^{-k}``, with ``c_0=f(\infty)``. If ``f`` grows as
``\Gamma\,\zeta`` at most, one positive power remains, ``c_1=\Gamma``.

**Identification on the circle.** On the unit circle
``\zeta=\sigma=\mathrm{e}^{\mathrm{i}\theta}``, so that ``\bar\sigma=1/\sigma``
and the conjugate of a series is again a series of powers of ``\sigma``:

```math
\overline{f(\sigma)}=\sum_{k}\frac{\overline{c_k}}{\sigma^{k}} .
```

Since ``\frac{1}{2\pi}\int_0^{2\pi}\sigma^{k}\,\bar\sigma^{j}\,\mathrm{d}\theta=\delta_{kj}``,
a series ``\sum_kd_k\,\sigma^k`` that vanishes for every ``\theta`` has all
its coefficients zero. A boundary condition on the contour of a hole mixes a
function and the conjugate of another; written on the circle, it becomes a
relation between series of ``\sigma`` and is solved power by power. When the
map of the hole has a finite number of terms, the sums are finite
([Holes given by a conformal map](@ref th-conformal-mapping), section 3, and
the elliptic hole of [Complex potentials of plane elasticity](@ref th-complex-potentials)).

**Reflection in the circle.** Section 76 of Muskhelishvili gives the tool that
turns a conjugate into a holomorphic function. For a function ``F``, let
``\bar F(z)=\overline{F(\bar z)}``, the function of conjugate coefficients,
holomorphic where ``F`` is, in the reflected region (equation (76.2)), and

```math
F_\ast(\zeta)=\bar F\Bigl(\frac{1}{\zeta}\Bigr)=\overline{F\Bigl(\frac{1}{\bar\zeta}\Bigr)} .
```

``F_\ast`` is holomorphic outside ``\gamma`` when ``F`` is inside, and
conversely, since ``1/\bar\zeta`` is the image of ``\zeta`` in the circle. On
the circle ``1/\bar\sigma=\sigma``, so that ``F_\ast(\sigma)=\overline{F(\sigma)}``:
the reflection of a function takes on the circle the conjugate of its values
(equation (76.10)).

![The unit circle γ run counterclockwise between the disk S⁺ and the outside S⁻; the point σ = e^{iθ} approached from inside, F⁺(σ), and from outside, F⁻(σ); a point ζ and its image 1/ζ̄ in the circle](../assets/theory/unit_circle.svg)

**Boundary values on the circle.** The conditions of section 5, applied to the
conjugate of ``f``, read (equations (76.12) and (76.13)):

- ``f`` is the boundary value of a function ``F`` holomorphic inside
  ``\gamma`` if and only if
  ``\frac{1}{2\pi\mathrm{i}}\oint_\gamma\frac{\overline{f(\sigma)}}{\sigma-\zeta}\,\mathrm{d}\sigma=\bar a``
  for every ``\zeta`` inside ``\gamma``, with ``a=F(0)``;
- ``f`` is the boundary value of a function ``F`` holomorphic outside
  ``\gamma`` if and only if
  ``\frac{1}{2\pi\mathrm{i}}\oint_\gamma\frac{\overline{f(\sigma)}}{\sigma-\zeta}\,\mathrm{d}\sigma=0``
  for every ``\zeta`` outside ``\gamma``.

For the first, the second condition of section 5 applied to ``\bar f`` says
that ``G(\zeta)=-\frac{1}{2\pi\mathrm{i}}\oint_\gamma\frac{\overline{f(\sigma)}}{\sigma-\zeta}\mathrm{d}\sigma+\bar a``
is holomorphic outside ``\gamma``, with ``G(\infty)=\bar a`` and boundary value
``\overline{f}``; its reflection ``F=G_\ast`` is holomorphic inside, with
``F(0)=a`` and ``F^+(\sigma)=\overline{G^-(\sigma)}=f(\sigma)``, and Cauchy's
formula gives it as
``F(\zeta)=\frac{1}{2\pi\mathrm{i}}\oint_\gamma\frac{f(\sigma)}{\sigma-\zeta}\mathrm{d}\sigma``.
For the second, ``G(\zeta)=\frac{1}{2\pi\mathrm{i}}\oint_\gamma\frac{\overline{f(\sigma)}}{\sigma-\zeta}\mathrm{d}\sigma``
is holomorphic inside with boundary value ``\overline{f}``, and ``F=G_\ast`` is
holomorphic outside with ``F^-=f``. Conjugating the integral at
``1/\bar\zeta``, with ``\bar\sigma=1/\sigma`` and
``\mathrm{d}\bar\sigma=-\mathrm{d}\sigma/\sigma^2``,

```math
\begin{aligned}
F(\zeta)&=-\frac{1}{2\pi\mathrm{i}}\oint_\gamma\frac{f(\sigma)\,\mathrm{d}\bar\sigma}{\bar\sigma-1/\zeta}
=-\frac{\zeta}{2\pi\mathrm{i}}\oint_\gamma\frac{f(\sigma)}{\sigma\,(\sigma-\zeta)}\,\mathrm{d}\sigma\\
&=-\frac{1}{2\pi\mathrm{i}}\oint_\gamma\frac{f(\sigma)}{\sigma-\zeta}\,\mathrm{d}\sigma+F(\infty),\\
F(\infty)&=\frac{1}{2\pi\mathrm{i}}\oint_\gamma\frac{f(\sigma)}{\sigma}\,\mathrm{d}\sigma ,
\end{aligned}
```

by ``\frac{\zeta}{\sigma(\sigma-\zeta)}=\frac{1}{\sigma-\zeta}-\frac{1}{\sigma}``:
Cauchy's formula for the outside, with the value at infinity it needs
(equations (76.14), (76.14′) and (76.15)). The value at infinity is also the
integral of ``f(\sigma)/(\sigma-\zeta_0)`` for any ``\zeta_0`` inside, by the
first case of section 5.

**Conjugates multiplied by a power.** The boundary conditions of the holes
bring the integrals of ``\sigma^{\pm k}\,\overline{\varphi(\sigma)}``, which
follow from the formulas with poles. If
``\varphi(\zeta)=\sum_{i\ge0}a_i\,\zeta^{i}`` is holomorphic inside
``\gamma``, ``\sigma^k\,\overline{\varphi(\sigma)}`` is the boundary value of
``\zeta^k\bar\varphi(1/\zeta)=\sum_i\overline{a_i}\,\zeta^{k-i}``, holomorphic
outside ``\gamma`` except at infinity, where its principal part is the
polynomial ``\sum_{i=0}^{k}\overline{a_i}\,\zeta^{k-i}``; for ``\zeta`` inside,
the integral is that polynomial (equation (76.17)):

```math
\frac{1}{2\pi\mathrm{i}}\oint_\gamma\frac{\sigma^k\,\overline{\varphi(\sigma)}}{\sigma-\zeta}\,\mathrm{d}\sigma
=\sum_{i=0}^{k}\overline{a_i}\,\zeta^{k-i}\qquad(\lvert\zeta\rvert<1) .
```

If ``\varphi(\zeta)=\sum_{i\ge0}a_i/\zeta^{i}`` is holomorphic outside,
``\overline{\varphi(\sigma)}/\sigma^{k}`` is the boundary value of
``\bar\varphi(1/\zeta)/\zeta^{k}=\sum_i\overline{a_i}\,\zeta^{i-k}``, holomorphic
inside except at ``0``, where its principal part is
``\sum_{i=0}^{k-1}\overline{a_i}/\zeta^{k-i}``; for ``\zeta`` outside,

```math
\frac{1}{2\pi\mathrm{i}}\oint_\gamma\frac{\overline{\varphi(\sigma)}}{\sigma^{k}\,(\sigma-\zeta)}\,\mathrm{d}\sigma
=-\sum_{i=0}^{k-1}\frac{\overline{a_i}}{\zeta^{k-i}}\qquad(\lvert\zeta\rvert>1) .
```

The integral, computed by the trapezoidal rule on the circle, for a function
holomorphic outside with a pole inside the disk, and for the last formula:

```@example thholo
g(ζ) = 2 + 1 / (ζ - 0.4im) + 0.3 / ζ^2            # holomorphic outside the circle, g(∞) = 2
n = 64
σs = cis.(2π * (0:(n - 1)) / n)
cauchy(f, ζ) = sum(f(σ) * σ / (σ - ζ) for σ in σs) / n   # dσ = i σ dθ
ζₒ, ζᵢ = 1.6 * cis(0.4), 0.5 * cis(-1.0)
a = [0.7 + 0.2im, -0.3im, 0.5, 0.1 - 0.4im]
φₒ(ζ) = sum(a[i + 1] / ζ^i for i in 0:3)           # holomorphic outside
k = 2
(abs(cauchy(g, ζₒ) - (2 - g(ζₒ))), abs(cauchy(g, ζᵢ) - 2),
    abs(cauchy(σ -> conj(φₒ(σ)) / σ^k, ζₒ) + sum(conj(a[i + 1]) / ζₒ^(k - i) for i in 0:(k - 1))))
```

## 7. The logarithm, and potentials that are not single-valued

The function ``\log z=\ln\lvert z\rvert+\mathrm{i}\arg z`` is holomorphic in
the plane without the origin, of derivative ``1/z``, but it is not
single-valued: after one counterclockwise turn around the origin its value has
increased by ``2\pi\mathrm{i}``. Outside a hole, let ``f'`` be holomorphic and
single-valued, of Laurent coefficients ``d_k``. Integrating term by term,

```math
f(\zeta)=d_{-1}\log\zeta+\sum_{k\ne-1}\frac{d_k}{k+1}\,\zeta^{k+1}+\text{const},
```

and ``f`` is single-valued if and only if ``d_{-1}=0``, that is
``\oint f'\,\mathrm{d}\zeta=0``. The potentials of plane elasticity outside a
hole have such a term, proportional to the resultant of the forces applied to
the hole, and it vanishes for a free hole
([Complex potentials of plane elasticity](@ref th-complex-potentials),
section 3).

![Left: one counterclockwise turn around the origin adds 2πi to log z; a cut along the negative real axis, across which arg z jumps from π to −π, makes it single-valued. Right: around a hole, the integral of f′ on a closed contour is 2πi d₋₁](../assets/theory/logarithm.svg)

## 8. Conformal maps

Let ``z=\omega(\zeta)`` be holomorphic and one-to-one on a domain, with
``\omega'\ne0``. Near a point, ``\mathrm{d}z=\omega'(\zeta)\,\mathrm{d}\zeta``:
every small segment is turned by ``\arg\omega'(\zeta)`` and stretched by
``\lvert\omega'(\zeta)\rvert``, the same for all directions. Two curves keep the
angle at which they cross, and a small figure keeps its shape: the map is
conformal ([Muskhelishvili](@cite muskhelishvili1977), section 47).

The outside of a hole is the image of the outside of the unit disk by

```math
z=\omega(\zeta)=R\,\Bigl(\zeta+\sum_{k=1}^{N}m_k\,\zeta^{-k}\Bigr),\qquad\lvert\zeta\rvert\ge1 ,
```

which keeps the point at infinity at infinity; the condition that makes it
one-to-one, and the shapes it gives, are in
[Holes given by a conformal map](@ref th-conformal-mapping), section 2.

**Curvilinear coordinates.** With ``\zeta=\rho\,\mathrm{e}^{\mathrm{i}\theta}``,
the images of the circles ``\rho=\text{const}`` and of the rays
``\theta=\text{const}`` cover the outside of the hole, the contour being
``\rho=1`` ([Muskhelishvili](@cite muskhelishvili1977), section 49,
equation (49.1)). Their tangents are

```math
\frac{\partial z}{\partial\rho}=\mathrm{e}^{\mathrm{i}\theta}\,\omega'(\zeta)=\frac{\zeta\,\omega'(\zeta)}{\rho},
\qquad
\frac{\partial z}{\partial\theta}=\mathrm{i}\,\zeta\,\omega'(\zeta)=\mathrm{i}\,\rho\,\frac{\partial z}{\partial\rho} :
```

the two families cross at right angles, and the ratio of the lengths is
``\rho``. The unit vector ``\underline{e}_\rho`` of increasing ``\rho`` is the
complex number ``\mathrm{e}^{\mathrm{i}\alpha}`` and ``\underline{e}_\theta``
is ``\mathrm{i}\,\mathrm{e}^{\mathrm{i}\alpha}``, with

```math
\mathrm{e}^{\mathrm{i}\alpha}=\frac{\zeta\,\omega'(\zeta)}{\rho\,\lvert\omega'(\zeta)\rvert} ,
```

so that a vector of components ``(A_x,A_y)`` has, in the frame
``(\underline{e}_\rho,\underline{e}_\theta)``, the components
``A_\rho+\mathrm{i}\,A_\theta=\mathrm{e}^{-\mathrm{i}\alpha}(A_x+\mathrm{i}\,A_y)``
(Muskhelishvili's equations (49.3) and (49.4)). The contour, ``\rho=1``, has
``\underline{e}_\theta`` for tangent and ``\underline{e}_\rho`` for normal,
pointing away from the hole.

**The ellipse.** The map ``\omega(\zeta)=R\,(\zeta+m/\zeta)`` with
``0\le m<1`` gives

```math
x=R\,\Bigl(\rho+\frac{m}{\rho}\Bigr)\cos\theta,
\qquad
y=R\,\Bigl(\rho-\frac{m}{\rho}\Bigr)\sin\theta
```

(Muskhelishvili's section 48, equations (48.16) to (48.18)). The circle ``\rho`` becomes the
ellipse of semi-axes ``R(\rho\pm m/\rho)``, whose foci, at
``\pm2R\sqrt m``, do not depend on ``\rho``; eliminating ``\rho``, the ray
``\theta`` becomes the branch of the hyperbola

```math
\frac{x^2}{4mR^2\cos^2\theta}-\frac{y^2}{4mR^2\sin^2\theta}=1
```

of the same foci. The contour is the ellipse of semi-axes ``R(1+m)`` along
``\underline{e}_x`` and ``R(1-m)`` along ``\underline{e}_y``. A complex
coefficient ``m=\lvert m\rvert\,\mathrm{e}^{2\mathrm{i}\beta}`` turns it by
``\beta``, since
``\zeta+m/\zeta=\mathrm{e}^{\mathrm{i}\beta}(\zeta'+\lvert m\rvert/\zeta')`` with
``\zeta'=\mathrm{e}^{-\mathrm{i}\beta}\zeta``. For ``m=1`` the ellipse
flattens into the segment ``[-2R,2R]``, at whose ends ``\omega'`` vanishes.

![The polar grid of the outside of the unit disk and its image by the map of an ellipse: confocal ellipses and hyperbolas crossing at right angles](../assets/theory/holomorphic_map.svg)

The tangents of the image grid at a point, computed by automatic
differentiation of ``(\rho,\theta)\mapsto(x,y)``, are orthogonal, in the
ratio ``\rho``, and the first one is along ``\mathrm{e}^{\mathrm{i}\alpha}``;
the images of a ray lie on the hyperbola:

```@example thholo
m = 0.35
ω(ζ) = ζ + m / ζ
dω(ζ) = 1 - m / ζ^2
Z(q) = (w = ω(q[1] * cis(q[2])); [real(w), imag(w)])   # (ρ, θ) ↦ (x, y)
ρ, θ = 1.4, 0.6
J = ForwardDiff.jacobian(Z, [ρ, θ])
∂ρ, ∂θ = J[:, 1], J[:, 2]
ζ = ρ * cis(θ)
eα = ζ * dω(ζ) / (ρ * abs(dω(ζ)))
(sum(∂ρ .* ∂θ), hypot(∂θ...) / hypot(∂ρ...) - ρ, abs(complex(∂ρ...) / hypot(∂ρ...) - eα))
```

```@example thholo
[real(w)^2 / (4m * cos(θ)^2) - imag(w)^2 / (4m * sin(θ)^2) for w in ω.((1.0, 1.5, 2.5) .* cis(θ))]
```

## Where to go next

[Complex potentials of plane elasticity](@ref th-complex-potentials) writes
every solution of plane elasticity with two holomorphic functions, solves the
circular and the elliptic holes with the Cauchy integrals of sections 5 and 6,
and extends the method to
an anisotropic matrix. [Holes given by a conformal map](@ref th-conformal-mapping)
applies it to a map of any number of terms, and
[Conformal holes](@ref man-conformal-holes) gives the syntax; the cells of the
plane in which these holes are placed are described in
[Problems of the plane](@ref th-plane-problems). The Cauchy integrals on the
real axis of section 5 serve again in
[Causality and the relations of Kramers and Kronig](@ref th-kramers-kronig),
where the variable is a frequency.

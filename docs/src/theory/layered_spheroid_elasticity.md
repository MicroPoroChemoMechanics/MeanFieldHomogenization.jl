# [The elastic confocal spheroid — Papkovich–Neuber in `(ϕ, p, q)`](@id th-spheroid-elasticity)

!!! info "Before this page"
    [Layered spheroid — confocal harmonic series](@ref th-layered-spheroid),
    whose chart and Legendre machinery are reused here, and
    [Layered sphere](@ref th-layered-sphere), whose per-interface transfer
    matrices have no confocal elastic counterpart.

[The confocal spheroid](@ref th-layered-spheroid) solves conduction. This page
solves the **axisymmetric elastic** problem in the same chart: the
Papkovich–Neuber representation and its gauge, the displacement and stress
operators it produces, the structural fact that decides how the conditions are
matched, and the solver those add up to.

!!! note "What this covers, and what it does not"
    **All three elementary problems**, so the full transversely isotropic strain
    concentration tensor exists and the mean-field schemes consume it — see
    [the solver](@ref th-spheroid-elastic-solver) and
    [what a scheme needs](@ref th-spheroid-elastic-scheme). **Prolate and
    oblate** alike, the latter through the complex substitution
    ``q = i\tau``, ``c = -i\bar c``, exactly as on the conduction side.

    Case I is the one **derived in full** below, because its operators are the
    ones written out here; cases II and III reuse them unchanged and differ
    only in their mode lists.

    **Perfect, spring and membrane interfaces**, and the default axis
    ``\underline e_3``. A spring or a membrane does not fit the exact projection
    of a perfect interface; each is solved by a truncated one, whose convergence
    is measured ([spring](@ref th-spheroid-imperfect),
    [membrane](@ref th-spheroid-membrane)).

## 1. Why this is a derivation and not a transcription

The pieces exist separately, and none of them is the piece needed here.

- A **uniform** spheroid with an interphase or an imperfect interface is
  published: [duanRSPA2005](@citet) give the
  Papkovich–Neuber representation and the three elementary problems.
- The **confocal multilayer** transfer-matrix formalism is published, but for
  the scalar Laplace equation: [barthelemyBignonnetIJES2020](@citet), itself imported *from* elasticity
  after [herve1993](@citet) and [herveLuanco2014](@citet).
- The **operators** — ``\underline u`` and ``\boldsymbol\sigma`` expressed on
  the potentials, in the spheroidal frame — are in neither. Duan's (2.2) states
  the representation and refers to [love1927](@citet) for the rest.

So they are derived below, from the chart, and every claim is checked by a
`@example` block rather than asserted. The heavier checks live in
`test/LayeredSpheroids/test_pn_symbolic.jl`, which runs in CI.

## 2. The representation, and one set of operators for all three problems

With ``\mu`` the shear modulus and ``\nu`` Poisson ratio, Papkovich–Neuber
writes the displacement on four harmonic potentials. The same representation holds for an aging viscoelastic solid, with Volterra kernels in place of the moduli ([Papkovich–Neuber in aging linear viscoelasticity](@ref th-papkovich-neuber-alv)), and the spheroid of this page is solved with aging layers in [The confocal layered spheroid](@ref th-visco-layered-spheroid). Collecting the last three
into ``\underline\varphi = (\varphi_1,\varphi_2,\varphi_3)`` and writing
``\Phi = \varphi_0 + \underline x\cdot\underline\varphi``:

```math
2\mu\,\underline u = \underline{\operatorname{grad}}\,\Phi - 4(1-\nu)\,\underline\varphi .
```

**The stress follows in closed form, and this is what makes the three elementary
problems share one implementation.** Each ``\varphi_i`` being harmonic,
``\Delta\Phi = 2\operatorname{div}\,\underline\varphi``, so the trace collapses
and

```math
\begin{gathered}
\operatorname{tr}\boldsymbol\varepsilon
   = -\frac{1-2\nu}{\mu}\operatorname{div}\,\underline\varphi,
\\
\boxed{\;\begin{aligned}\boldsymbol\sigma &= -2\nu\,(\operatorname{div}\,\underline\varphi)\,\boldsymbol 1
+ \operatorname{\mathbf{grad}}\,\underline{\operatorname{grad}}\,\Phi\\
&\quad - 4(1-\nu)\,\operatorname{sym}(\operatorname{\mathbf{grad}}\,\underline\varphi).\end{aligned}\;}
\end{gathered}
```

Nothing in either statement refers to a particular case. Checked for four
*arbitrary* harmonic potentials — in the Cartesian chart, where no metric factor
can hide anything:

```@example spheroid_elastic
using TensND, SymPyPythonCall, LinearAlgebra
S = coorsys_spheroidal()
ϕ, p, q = coordinates(S)
c = symbols("c", positive = true)
μ = symbols("mu", positive = true)
ν = symbols("nu", real = true)
λ = 2μ * ν / (1 - 2ν)
nothing # hide
```

```@example spheroid_elastic
Cart = coorsys_cartesian()
X, Y, Z = coordinates(Cart)
f = ntuple(i -> SymFunction("f$(i-1)")(X, Y, Z), 4)
φv = Tens([f[2], f[3], f[4]])
Φc = f[1] + X * f[2] + Y * f[3] + Z * f[4]
uc = (grad(Φc, Cart) - 4 * (1 - ν) * φv) / (2μ)
εc = symgrad(uc, Cart)
PTc = Dict(X => Sym(2)//7, Y => Sym(3)//5, Z => Sym(11)//9, μ => Sym(7)//3, ν => Sym(1)//4)
atomc(e) = foldl((a, g) -> subs(a, g[1] => g[2]),
    [(diff(f[i], v...), symbols("w$(i)_$(join(string.(v)))"))
     for i in 1:4 for v in ((X, 2), (Y, 2), (X, 1, Y, 1), (X, 1, Z, 1), (Y, 1, Z, 1),
                            (X,), (Y,), (Z,))] ∪ [(f[i], symbols("w$(i)_0")) for i in 1:4];
    init = e)
harmc(e) = foldl((a, g) -> subs(a, diff(g, Z, 2) => -diff(g, X, 2) - diff(g, Y, 2)), f; init = e)
simplify(expand(subs(atomc(harmc(tr(εc) + (1 - 2ν) * divergence(φv, Cart) / μ)), PTc...)))
```

Zero — and `test/LayeredSpheroids/test_pn_symbolic.jl` carries the same check on
all six components of ``\boldsymbol\sigma``.

### The series, in the notation of Barthélémy & Bignonnet

The conduction page expands the temperature as
[barthelemyBignonnetIJES2020](@citet) does, and elasticity keeps that convention:
in layer ``\ell``,

```math
\begin{aligned}
\varphi_i^{(\ell)} = \sum_{n,m} P_n^m(p)\Big\{
   &\big[a^{i,m}_{\ell,n}P_n^m(q) + b^{i,m}_{\ell,n}Q_n^m(q)\big]\cos m\varphi
\\
 &+ \big[c^{i,m}_{\ell,n}P_n^m(q) + d^{i,m}_{\ell,n}Q_n^m(q)\big]\sin m\varphi\Big\}.
\end{aligned}
```

``P_n^m(p)P_n^m(q)`` has a finite limit as ``q\to1`` and is a **regular**
harmonic; ``P_n^m(p)Q_n^m(q)`` blows up on the focal segment and is an
**irregular** one. A core carries only regular harmonics, the matrix only
irregular ones plus the remote field. So a letter encodes
*(regularity, azimuthal parity)* — ``a`` regular-cos, ``b`` irregular-cos, ``c``
regular-sin, ``d`` irregular-sin — and the superscript ``i`` is the extra index
elasticity needs, conduction having a single field where this has four
potentials.

### The gauge

The representation is redundant by one function, and the gauge is fixed problem
by problem, after [duanRSPA2005](@citet):

| | remote loading | active potentials | order ``m`` |
|:--|:--|:--|:--:|
| **I** | axisymmetric (``\varepsilon_{33}``, ``\varepsilon_{11}=\varepsilon_{22}``) | ``\varphi_0, \varphi_3`` — ``\varphi_1=\varphi_2=0`` | ``0`` |
| **II** | transverse shear (``\varepsilon_{12}``) | ``\varphi_0, \varphi_3`` at ``m=2``; ``(\varphi_1,\varphi_2)`` from one ``\Psi`` at ``m=1`` | ``2, 1`` |
| **III** | longitudinal shear (``\varepsilon_{13}``) | ``\varphi_0, \varphi_3`` at ``m=1``; ``\varphi_1`` at ``m=0``; **plus two rigid-body rotations** | ``1, 0`` |

The rotations in case III are not decoration: Duan attributes to their omission
the error in [riccardi1999](@citet).

**Case I is what follows.** The gauge is the simplest of the three, and the one
whose fields are axisymmetric — which turns out to give two structural checks
at no extra cost.

## 3. Case I — the operators

Write ``\Phi = \varphi_0 + z\,\varphi_3`` for the combined potential, and use the
chart's own abbreviations
``\bar p = \sqrt{1-p^2}``, ``\bar q = \sqrt{q^2-1}``, ``w = \sqrt{q^2-p^2}``,
with ``z = c\,p\,q``.

```@example spheroid_elastic
e₃ = Tens([Sym(0), Sym(0), Sym(1)])
φ₀ = SymFunction("phi0")(p, q)
φ₃ = SymFunction("phi3")(p, q)
Φ  = φ₀ + c * p * q * φ₃

u = (grad(Φ, S) - 4 * (1 - ν) * φ₃ * e₃) / (2μ)
ε = symgrad(u, S)
σ = λ * tr(ε) * one(ε) + 2μ * ε
nothing # hide
```

### Axisymmetry is structural

Nothing above imposes ``\partial_\varphi = 0`` on the *fields*; it is imposed on
the potentials. The azimuthal displacement and the azimuthal traction come out
zero on their own — which is the check that the gauge is the right one:

```@example spheroid_elastic
𝐞 = normalized_basis(S)
uc = components(u, 𝐞, (:cont,))
sc = components(σ, 𝐞, (:cont, :cont))
simplify.([uc[1], sc[1, 3]])          # u_ϕ , σ_ϕq
```

### The displacement

```math
\begin{aligned}
u_p &= \frac{\bar p}{2\mu\,c\,w}\Big[\partial_p\varphi_0
      + c\,p\,q\,\partial_p\varphi_3 + c\,q\,(4\nu-3)\,\varphi_3\Big],
\\
u_q &= \frac{\bar q}{2\mu\,c\,w}\Big[\partial_q\varphi_0
      + c\,p\,q\,\partial_q\varphi_3 + c\,p\,(4\nu-3)\,\varphi_3\Big].
\end{aligned}
```

The ``c`` in the denominator is the Lamé coefficient's — ``\chi_p = c\,w/\bar p``,
so ``(\underline{\operatorname{grad}}\,f)_p = (\bar p / c\,w)\,\partial_p f``. Dropping it costs a factor
``c`` that no dimensional argument would catch, since the two terms in the
bracket stay mutually consistent either way.

The check compares at an exact rational point rather than by `simplify`: the
chart writes ``\bar p/w`` where the formula above writes
``\sqrt{1-p^2}/\sqrt{q^2-p^2}``, and SymPy will not recombine radicals without
being told their signs — the same caveat as on
[the conduction page](@ref th-spheroid-chart).

```@example spheroid_elastic
PT = Dict(p => Sym(2)//7, q => Sym(11)//5, c => Sym(3)//2,
          μ => Sym(7)//3, ν => Sym(1)//4, ϕ => Sym(2)//9)
atomize(e) = foldl((a, d) -> subs(a, d[1] => d[2]), [
        (diff(φ, p, np, q, nq), symbols("a$(k)_$(np)$(nq)"))
        for (k, φ) in ((0, φ₀), (3, φ₃)) for (np, nq) in ((1, 1), (1, 0), (0, 1))
    ] ∪ [(φ₀, symbols("a0_00")), (φ₃, symbols("a3_00"))]; init = e)
at_point(e) = simplify(expand(subs(atomize(e), PT...)))

# The compact form of σ below rests on `∇²Φ = 2 ∂_z φ₃`, so checking it means
# imposing harmonicity first. In this chart and at `m = 0`, `Δφ = 0` reads
# `(1-p²)φ_pp - 2p φ_p + (q²-1)φ_qq + 2q φ_q = 0`, which eliminates every
# p-derivative of order ≥ 2; differentiating it once in p and once in q gives
# the third-order eliminations that `div σ` needs.
D(φ, np, nq) = (np == 0 && nq == 0) ? φ : diff(φ, p, np, q, nq)
rules(φ) = [
    D(φ, 3, 0) => (4p * D(φ, 2, 0) + 2D(φ, 1, 0) -
                   (q^2 - 1) * D(φ, 1, 2) - 2q * D(φ, 1, 1)) / (1 - p^2),
    D(φ, 2, 1) => (2p * D(φ, 1, 1) - (q^2 - 1) * D(φ, 0, 3) -
                   4q * D(φ, 0, 2) - 2D(φ, 0, 1)) / (1 - p^2),
    D(φ, 2, 0) => (2p * D(φ, 1, 0) - (q^2 - 1) * D(φ, 0, 2) - 2q * D(φ, 0, 1)) / (1 - p^2),
]
harmonic(e) = foldl((a, r) -> subs(a, r), vcat(rules(φ₀), rules(φ₃),
                                               rules(φ₀), rules(φ₃)); init = e)
atomize3(e) = foldl((a, d) -> subs(a, d[1] => d[2]), [
        (D(φ, np, nq), symbols("b$(k)_$(np)$(nq)"))
        for (k, φ) in ((0, φ₀), (3, φ₃))
        for (np, nq) in ((1, 2), (0, 3), (1, 1), (0, 2), (1, 0), (0, 1), (0, 0))
    ]; init = e)
reduce_h(e) = expand(subs(atomize3(harmonic(e)), PT...))

w = sqrt(q^2 - p^2)
u_p_ref = sqrt(1 - p^2) / (2μ * c * w) *
    (diff(φ₀, p) + c * p * q * diff(φ₃, p) + c * q * (4ν - 3) * φ₃)
u_q_ref = sqrt(q^2 - 1) / (2μ * c * w) *
    (diff(φ₀, q) + c * p * q * diff(φ₃, q) + c * p * (4ν - 3) * φ₃)
at_point.([uc[2] - u_p_ref, uc[3] - u_q_ref])
```

### The stress, without coordinates

Written out in the chart, ``\sigma_{qq}`` runs to ten lines. The structure
behind it is one. Because ``\varphi_3`` is harmonic,
``\Delta\Phi = 2\,\partial_z\varphi_3``, so the trace collapses:

```math
\begin{gathered}
\operatorname{tr}\boldsymbol\varepsilon = -\frac{1-2\nu}{\mu}\,\partial_z\varphi_3,
\\
\boxed{\;\boldsymbol\sigma = -2\nu\,(\partial_z\varphi_3)\,\boldsymbol 1
 + \operatorname{\mathbf{grad}}\,\underline{\operatorname{grad}}\,\Phi - 4(1-\nu)\,\underline e_3\stackrel{s}{\otimes}\underline{\operatorname{grad}}\,\varphi_3.\;}
\end{gathered}
```

Every spheroidal component is a projection of that single equation:

```math
\sigma_{qq} = -2\nu\,\partial_z\varphi_3 + (\operatorname{\mathbf{grad}}\,\underline{\operatorname{grad}}\,\Phi)_{qq}
              - 4(1-\nu)\,(\underline e_3\!\cdot\!\underline e_q)(\underline{\operatorname{grad}}\,\varphi_3)_q,
```
```math
\sigma_{pq} = (\operatorname{\mathbf{grad}}\,\underline{\operatorname{grad}}\,\Phi)_{pq}
   - 2(1-\nu)\Big[(\underline e_3\!\cdot\!\underline e_p)(\underline{\operatorname{grad}}\,\varphi_3)_q
                + (\underline e_3\!\cdot\!\underline e_q)(\underline{\operatorname{grad}}\,\varphi_3)_p\Big],
```

with the three geometric factors

```math
\underline e_3\!\cdot\!\underline e_p = \frac{q\,\bar p}{w},\qquad
\underline e_3\!\cdot\!\underline e_q = \frac{p\,\bar q}{w},\qquad
\partial_z\varphi_3 = \frac{q(1-p^2)\,\partial_p\varphi_3 + p(q^2-1)\,\partial_q\varphi_3}
                           {c\,(q^2-p^2)}.
```

Both boxed statements, checked:

```@example spheroid_elastic
∇φ₃  = grad(φ₃, S)
∂zφ₃ = ∇φ₃ ⋅ e₃
σ_cf = -2ν * ∂zφ₃ * one(ε) + hess(Φ, S) - 2 * (1 - ν) * (e₃ ⊗ ∇φ₃ + ∇φ₃ ⊗ e₃)
cd, cc = canonical_components(σ), canonical_components(σ_cf)
[reduce_h(tr(ε) + (1 - 2ν) * ∂zφ₃ / μ);
 [reduce_h(cd[i, j] - cc[i, j]) for i in 1:3 for j in i:3]]
```

## [4. Why the tangential condition carries a factor ``1-p^2``](@id th-spheroid-banding)

This is the structural point, and it is what separates the elastic problem from
the conduction one.

A confocal interface is a surface ``q = \text{const}``, so a matching condition
must hold for **every** ``p``, and each side carries a Legendre series in ``p``.
Whether the transfer matrix comes out *banded* or *triangular* is decided by
which multiplier acts on ``P_n(p)``:

```math
(1-p^2)\,P_n' = \frac{n(n+1)}{2n+1}\big(P_{n-1} - P_{n+1}\big),
\qquad
p\,P_n = \frac{(n+1)P_{n+1} + n\,P_{n-1}}{2n+1},
```

each reaching one degree either way, while a **bare** derivative reaches all the
way down,

```math
P_n' = (2n-1)P_{n-1} + (2n-5)P_{n-3} + \cdots
```

Now look at the two displacement conditions. A confocal interface leaves the
*geometry* unchanged across it — ``\bar p``, ``\bar q``, ``w`` and ``c`` are
shared by both sides — so every purely geometric prefactor cancels from a
matching condition, and what must be continuous is

```math
\begin{aligned}
\frac{U_q}{\mu} &= \frac{1}{\mu}\Big[\partial_q\varphi_0 + c\,p\,q\,\partial_q\varphi_3
                  + c\,p\,(4\nu-3)\,\varphi_3\Big],
\\
\frac{U_p}{\mu} &= \frac{1}{\mu}\Big[\partial_p\Phi - 4c\,q\,(1-\nu)\,\varphi_3\Big].
\end{aligned}
```

``U_q`` carries **no** ``p``-derivative at all: only ``p\,P_n`` appears, so it is
banded to ``\pm 1`` as it stands. ``U_p`` carries ``\partial_p\Phi`` bare, and is
therefore triangular — every lower degree at once.

The cure is to match ``(1-p^2)\,U_p`` instead. That is legitimate twice over:
``1-p^2`` is shared geometry, and ``f \equiv 0`` on ``(-1,1)`` exactly when
``(1-p^2)f \equiv 0`` there. It is also the *natural* weight, being the one for
which the derivatives are orthogonal,

```math
\int_{-1}^{1}(1-p^2)\,P_n'(p)\,P_m'(p)\,\mathrm dp = \frac{2n(n+1)}{2n+1}\,\delta_{nm},
```

and it turns every bare ``P_n'`` into the banded combination above, leaving
``(1-p^2)U_p`` banded to ``\pm 2``.

So the pair actually matched is ``\big(u_q,\;(1-p^2)\,u_p\big)``, and the
transfer matrices are **banded — even across a perfect interface**, unlike
conduction, whose perfect-interface blocks are diagonal.

!!! note "The Cartesian components are not the answer either"
    It is tempting to sidestep the weighting by matching ``u_z`` and ``u_\rho``.
    Only half of that works. Since

    ```math
    \partial_z = \frac{q(1-p^2)\,\partial_p + p(q^2-1)\,\partial_q}{c\,(q^2-p^2)},
    \qquad
    \partial_\rho = \frac{\bar p\,\bar q\,\big(q\,\partial_q - p\,\partial_p\big)}{c\,(q^2-p^2)},
    ```

    ``\partial_z`` already packages ``\partial_p`` as ``(1-p^2)\partial_p`` and
    ``u_z`` is banded at no extra cost — but ``\partial_\rho`` carries ``p\,\partial_p``,
    and ``p\,P_n' = n\,P_n + P_{n-1}'`` puts the bare derivative straight back.
    The weighting is what matters, not the frame.

The identities, and the counter-examples so that none of this is taken on faith:

```@example spheroid_elastic
P(n) = n < 0 ? Sym(0) : sympy.legendre(n, p)
proj(e, k) = simplify(integrate(expand(e) * P(k) * Sym(2k + 1) // 2, (p, -1, 1)))
reach(f, n) = (d = convert(Int, sympy.degree(expand(f(n)), gen = p));
               [k for k in 0:d if !iszero(proj(f(n), k))])

banded = [(n, reach(m -> (1 - p^2) * diff(P(m), p), n), reach(m -> p * P(m), n),
              reach(m -> p * (1 - p^2) * diff(P(m), p), n)) for n in 3:4]
```

```@example spheroid_elastic
loose = [(n, reach(m -> diff(P(m), p), n), reach(m -> p * diff(P(m), p), n)) for n in 3:5]
```

The first table never strays more than two degrees from ``n``; the second
reaches degree ``0`` from ``n = 5``.

## [5. The four quantities a perfect interface matches](@id th-spheroid-interface)

Two of the four are displacements and two are tractions. Writing the traction
out needs the Hessian in the chart, and that too is extracted rather than
quoted — the expression is *linear* in the derivatives of ``F``, so each
coefficient is unambiguous:

```math
(\underline{\operatorname{grad}}\,F)_p = \frac{\bar p\,F_{,p}}{c\,w},\qquad
(\underline{\operatorname{grad}}\,F)_q = \frac{\bar q\,F_{,q}}{c\,w},\qquad
(\operatorname{\mathbf{grad}}\,\underline{\operatorname{grad}}\,F)_{\varphi\varphi} = \frac{q F_{,q} - p F_{,p}}{c^2 w^2},
```
```math
\begin{aligned}
(\operatorname{\mathbf{grad}}\,\underline{\operatorname{grad}}\,F)_{qq} &= \frac{\bar q^2 F_{,qq}}{c^2 w^2}
   + \frac{\bar p^2\,(q F_{,q} - p F_{,p})}{c^2 w^4},
\\
(\operatorname{\mathbf{grad}}\,\underline{\operatorname{grad}}\,F)_{pq} &= \frac{\bar p\,\bar q}{c^2}
   \left[\frac{F_{,pq}}{w^2} + \frac{p F_{,q} - q F_{,p}}{w^4}\right].
\end{aligned}
```

Projecting the boxed stress on ``\underline e_q`` and clearing the shared
factors gives

```math
c^2 w^4\,\sigma_{qq} = T_q,\qquad
c^2 w^4\,\sigma_{pq} = \bar p\,\bar q\;T_p,
```
```math
\begin{aligned}
T_q &= \bar q^2 w^2 \Phi_{,qq} + \bar p^2\big(q\Phi_{,q} - p\Phi_{,p}\big)
  - 2\nu c\,w^2\big(q\bar p^2\varphi_{3,p} + p\bar q^2\varphi_{3,q}\big)
\\
  &\quad {}- 4(1-\nu)\,c\,p\,\bar q^2 w^2\,\varphi_{3,q},
\end{aligned}
```
```math
T_p = w^2 \Phi_{,pq} + p\Phi_{,q} - q\Phi_{,p}
      - 2(1-\nu)\,c\,w^2\big(q\varphi_{3,q} + p\varphi_{3,p}\big).
```

Both hold for harmonic potentials; ``T_q`` uses ``\Delta\Phi = 2\partial_z\varphi_3``
and would be false without it.

**The conditions themselves.** A confocal interface shares its geometry, so
``\bar p``, ``\bar q``, ``w`` and ``c`` cancel, and what must be continuous
across ``q = q_\ell`` is

```math
\left[\frac{U_q}{\mu}\right] = 0,\quad
\left[\frac{(1-p^2)\,U_p}{\mu}\right] = 0,\quad
\big[\,T_q\,\big] = 0,\quad
\big[\,(1-p^2)\,T_p\,\big] = 0,
```
```math
U_p = \partial_p\Phi - 4cq(1-\nu)\varphi_3,\qquad
U_q = \partial_q\Phi - 4cp(1-\nu)\varphi_3.
```

The displacements carry ``1/\mu`` and the tractions do not: under
Papkovich–Neuber the stress comes out with no factor ``\mu`` at all, as the
boxed form shows. The ``(1-p^2)`` on the two tangential lines is the weight of
the previous section.

Everything above, checked at once:

```@example spheroid_elastic
pb, qb, w2 = sqrt(1 - p^2), sqrt(q^2 - 1), q^2 - p^2
U_p = diff(Φ, p) - 4c * q * (1 - ν) * φ₃
U_q = diff(Φ, q) - 4c * p * (1 - ν) * φ₃
T_q = qb^2 * w2 * diff(Φ, q, 2) + pb^2 * (q * diff(Φ, q) - p * diff(Φ, p)) -
    2ν * c * w2 * (q * pb^2 * diff(φ₃, p) + p * qb^2 * diff(φ₃, q)) -
    4 * (1 - ν) * c * p * qb^2 * w2 * diff(φ₃, q)
T_p = w2 * diff(Φ, p, 1, q, 1) + p * diff(Φ, q) - q * diff(Φ, p) -
    2 * (1 - ν) * c * w2 * (q * diff(φ₃, q) + p * diff(φ₃, p))

[at_point(uc[2] - pb * U_p / (2μ * c * sqrt(w2))),
 at_point(uc[3] - qb * U_q / (2μ * c * sqrt(w2))),
 reduce_h(c^2 * w2^2 * sc[3, 3] - T_q),
 at_point(c^2 * w2^2 * sc[2, 3] / (pb * qb) - T_p)]
```

## [6. A self-test of the chart, not a result](@id th-spheroid-selftest)

That ``\underline{\operatorname{div}}\,\boldsymbol\sigma = 0`` is **not** something this page
establishes. Papkovich–Neuber with harmonic potentials satisfies Navier's
equation identically — that is the whole content of the representation, it is
classical, and it is coordinate-free, so re-deriving it in a particular chart
proves nothing about elasticity.

What the check below *does* establish is that the machinery producing the
operators above is sound: TensND's spheroidal chart, the wiring of `grad`,
[`symgrad`](@extref TensND TensND.symgrad) and `divergence`, the transcription of the gauge ``\varphi_1=\varphi_2=0``
with its ``\underline e_3`` term, and the ``\lambda \leftrightarrow \nu``
conversion. Every expression on this page comes out of that same machinery, so
a non-zero residual here would have invalidated all of them. It is a test of the implementation, and is run for that reason.

In this chart and at ``m = 0``, harmonicity reads

```math
(1-p^2)\,\varphi_{,pp} - 2p\,\varphi_{,p} + (q^2-1)\,\varphi_{,qq} + 2q\,\varphi_{,q} = 0,
```

which eliminates every ``p``-derivative of order ``\ge 2``; differentiating it
once in ``p`` and once in ``q`` supplies the third-order eliminations that
``\underline{\operatorname{div}}\,\boldsymbol\sigma`` needs. Imposing only that:

```@example spheroid_elastic
dz = canonical_components(divergence(σ, S))[3]           # the axial component
reduce_h(dz)
```

Zero, as the theorem requires — and only the axial component is shown, to keep
the build short. `test/LayeredSpheroids/test_pn_symbolic.jl` checks the other
two, together with the chart itself and equilibrium for explicit harmonics.

## [7. One evaluator, and the cases as data](@id th-spheroid-one-evaluator)

The boxed stress refers to no particular case, so neither does the code. A
single routine turns one harmonic mode into ``\underline u`` and the traction
``\boldsymbol\sigma\cdot\underline e_q``; what distinguishes the three problems
is which modes are in the list, at which order ``m``, and what the remote field
is. Cases II and III therefore need no new derivation.

Two things make that practical.

**A mode is a product, so its derivatives are products.** A term
``P_n^m(p)\,R_n^m(q)\,T(m\varphi)`` has nothing in it to differentiate: the
``p`` and ``q`` factors come from the Legendre tables, their second derivatives
from the associated Legendre equation, and the azimuthal factor is a sine or a
cosine. What *does* need differentiating is ``\Phi``, because
``\underline x\cdot\underline\varphi`` multiplies a mode by a coordinate. That
one product is carried by a **second-order jet** — value, gradient and Hessian
traveling together, with `*` implementing Leibniz — rather than by
`ForwardDiff`, which would have to nest inside a solve that is itself
differentiated when one asks for a sensitivity.

**The check is a cross-check, not a self-test.** Case I has closed-form
operators of its own, and those were validated against Eshelby. The generic path
reproduces them to ``7\cdot10^{-15}`` over both potentials, both regularities,
degrees ``0`` to ``7`` and three points, and returns ``u_\varphi`` and
``\sigma_{\varphi q}`` as exact zeros. Two independent approaches agreeing is worth
considerably more than either one agreeing with itself.

### [No rigid-body rotations are needed](@id th-spheroid-no-rotation)

Duan adds two to case III and attributes to their omission the error in
[riccardi1999](@citet). They are not needed here, and the reason is that
the **full** four-potential set already spans them. A rotation about
``\underline e_2`` is

```math
\varphi_1 = A\,z,\qquad \varphi_3 = -A\,x
\quad\Longrightarrow\quad
\underline u \propto (z,\,0,\,-x),
```

the **antisymmetric** combination of the very two potentials whose *symmetric*
combination, ``\varphi_1 = \alpha z`` with ``\varphi_3 = +\alpha x``, is the
remote shear itself. Duan's extra unknowns are an artifact of a gauge that drops
one of the two, not a physical requirement. A rotation carries no strain, so its
traction must vanish identically — which is how the test states it — and the
Eshelby solution confirms the whole thing: case III reproduces the analytic answer
with no rotation in the unknown list.

### [One field-free combination per regular region](@id th-spheroid-field-free)

The symmetric combination above is the remote shear only once ``\varphi_0`` is
left out of it; with the right ``\varphi_0`` added, it moves nothing at all.
Papkovich–Neuber is redundant in a precise way: for **any** harmonic ``\zeta``,

```math
\begin{aligned}
\underline\varphi &= \underline{\operatorname{grad}}\,\zeta,\\
\varphi_0 &= 4(1-\nu)\,\zeta - \underline x\cdot\underline{\operatorname{grad}}\,\zeta\\
&\quad\Longrightarrow\quad
\Phi = \varphi_0 + \underline x\cdot\underline\varphi = 4(1-\nu)\,\zeta,\\
&\qquad\qquad
2\mu\,\underline u = \underline{\operatorname{grad}}\,\Phi - 4(1-\nu)\,\underline\varphi = \underline 0 .
\end{aligned}
```

The four potentials are harmonic, as they must be: ``\underline{\operatorname{grad}}\,\zeta`` is, and
``\Delta(\underline x\cdot\underline{\operatorname{grad}}\,\zeta) = 2\,\Delta\zeta + \underline x\cdot\underline{\operatorname{grad}}\,\Delta\zeta = 0``.

The families of a case admit such a ``\zeta`` only when ``\underline{\operatorname{grad}}\,\zeta`` has no
component outside the active potentials and their degrees:

- **case I** keeps ``\varphi_3`` alone, so ``\zeta`` depends on ``z`` only, and a
  harmonic ``\zeta(z)`` is ``z``, whose ``\varphi_3 = 1`` is of degree ``0``, outside
  the odd degrees of ``\varphi_3``: none;
- **case III** (``\cos``) has ``\varphi_2 = 0``, so ``\zeta = x\,h(z)``, harmonic
  for ``h'' = 0``; ``\zeta = x`` would need ``\varphi_1`` of degree ``0``, which is
  not in the list, and ``\zeta = xz`` remains, with ``\varphi_1 = z``,
  ``\varphi_3 = x`` and ``\varphi_0 = (2-4\nu)\,xz`` (``\zeta = yz`` for ``\sin``);
- **case II** has ``\varphi_3 = 0``: ``\zeta = xy`` (``\sin``) or
  ``(x^2-y^2)/2`` (``\cos``), which is exactly the tie of the pair
  ``(\varphi_1, \varphi_2)`` at degree 1, with ``\varphi_0 = (2-4\nu)\,\zeta``.

Each ``\zeta`` is a polynomial, so the combination lives in every region with
regular modes — the core and each inner shell — but not in the matrix. A single
inclusion carries one, which the pivoted factorization of `Float64` happened to
absorb; with an inner shell there are two, and they made the interface system
exactly singular (two
singular values at ``10^{-16}`` after the column scaling, a condition number of
``2\cdot10^{16}``): the concentration tensor came out to about ``10^{-6}`` only,
and differently for `Float64` and for dual numbers, whose factorizations pivot
differently.

The cure is to fix this last freedom as well: in each region with regular modes,
the regular column of degree 1 of ``\varphi_1`` (``\varphi_2``) in case III, or of
the tied pair in case II, is removed. Its coefficient in the combination is
``1``, whatever ``\nu``, so the remaining columns span the same fields with a
full-rank system; the coefficient of ``\varphi_0``, ``2-4\nu``, would vanish for
an incompressible layer. The condition number falls to about ``10^4``, `Float64`
and dual values agree to ``10^{-15}``, and the derivative matches an extrapolated
centered difference to ``10^{-11}``.

### [Two things that are not optional](@id th-spheroid-not-optional)

Both were found through a disagreement with the Eshelby solution, and both are easy to get wrong.

**Degree ``0`` of ``\varphi_0``.** Only its *regular* part is a constant and
therefore inert; the irregular one is ``P_0(p)Q_0(q) = \operatorname{arccoth} q``,
an essential mode. Dropping it does not merely lose accuracy — it makes the
case-I system **inconsistent**, least-squares residual ``10^{-1}``
instead of ``10^{-16}``, and the answer out by 10%. Its regular counterpart is
an exactly zero column, which the solver filters rather than tolerates:
``Float64`` QR survived it, a `ForwardDiff.Dual` element type did not.

**Parity.** Each case's remote field fixes the admissible parity of ``\Phi``
under ``p \to -p``, and the potentials inherit one parity each — ``\varphi_0``
even and ``\varphi_3`` odd in case I, and so on, a mode picking up
``(-1)^{n+m}``. Admitting both parities does not just waste columns: it splices
in the *other* problem of the same order, the one whose remote field is odd
where this one's is even, and the truncated system then leaks between them.

## [8. The solver, and what it is checked against](@id th-spheroid-elastic-solver)

`spheroid_strain_concentration` runs six solves and assembles the tensor;
`spheroid_elastic_coefficients` is the case-I-only entry, kept because its
independent closed forms are what the generic path is checked against.

Each solve assembles the conditions at **every** interface at once and solves
globally. There is no per-interface transfer matrix to chain: the degrees
couple, so the natural object is one system rather than a product of
``2\mathcal N\times2\mathcal N`` blocks.

The projections onto the Legendre degrees are computed by Gauss–Legendre
quadrature in ``p``. That is **exact**, not approximate — each condition is a
polynomial in ``p`` once the shared radicals are cleared, so a rule with enough
nodes integrates it to the last bit. Banding is what bounds the truncation
error, not how the matrix is built.

The azimuth needs no quadrature at all: every field component of a given case
carries **one** azimuthal harmonic, the same on both sides of an interface, so
it divides out of a matching condition and a single generic ``\varphi`` suffices.

The system is over-determined, and the extra rows are **redundant rather than
conflicting**: for a single inclusion the least-squares residual comes out at
``10^{-16}``. That residual is returned as a diagnostic — if it stops being
small for a single inclusion, something upstream is wrong, which is exactly how
the two defects in
[the previous section](@ref th-spheroid-not-optional) announced themselves.

### The Eshelby reference

A single homogeneous spheroid must be Eshelby — on **all 81 components** of the
concentration tensor, not on one scalar — and its interior series must collapse
to the handful of coefficients a uniform strain can carry. Both hold, prolate
and oblate:

| ``\omega`` | | max discrepancy vs Eshelby | residual |
|:--|:--|:--|:--|
| 1.5, 2, 4, 10 | prolate | ``8\cdot10^{-15}`` | ``\le 2\cdot10^{-14}`` |
| 0.7, 0.4, 0.2 | oblate | ``6\cdot10^{-15}`` | ``\le 2\cdot10^{-15}`` |

For an oblate spheroid every intermediate is complex and the answer real; the
imaginary part comes out at ``8\cdot10^{-17}`` relative, and the code refuses
rather than truncates if it does not.

Then, on the assembly rather than on one solve: a shell given the core's own
moduli changes the answer by ``10^{-15}``, which certifies the chaining; the two
members of each shear pair agree, which nothing enforces; and through
`homogenize`, a single-layer spheroid degenerates onto the equivalent
`Ellipsoid` to ``2\cdot10^{-15}`` under both Dilute and Mori–Tanaka.

### Where `Float64` gives out

A layered spheroid converges geometrically, the residual falling by about a
factor ``3`` per unit of ``\mathcal N``. In `Float64` that stops paying at
``\mathcal N \approx 12``:

| ``\mathcal N`` | residual, `Float64` | residual, 256-bit | ``\lvert\Delta\rvert`` between them |
|:--:|:--|:--|:--|
| 8 | ``2.1\!\cdot\!10^{-5}`` | ``2.1\!\cdot\!10^{-5}`` | ``1\!\cdot\!10^{-16}`` |
| 12 | ``2.3\!\cdot\!10^{-7}`` | ``2.3\!\cdot\!10^{-7}`` | ``6\!\cdot\!10^{-16}`` |
| 16 | ``5.9\!\cdot\!10^{-8}`` *(stalls)* | ``2.8\!\cdot\!10^{-9}`` | ``3\!\cdot\!10^{-9}`` |

Raise the element type, not the truncation.

**This is not an empirical accident: it is the published criterion.**
Appendix C of [barthelemyBignonnetIJES2020](@citet) asks for
``\max\!\left(0.8\,(2\mathcal N - 1),\, 16\right)`` significant digits, so
double precision stops sufficing once ``0.8(2\mathcal N-1) > 16``, that is at
``\mathcal N = 11``. The measurement above puts the departure between
``\mathcal N = 12`` and ``14`` — the rule is a step or two conservative, as a
criterion should be, and it is the same mechanism: what runs out is the accuracy
of the coupling between degrees, not anything about elasticity.

## [9. What a homogenization scheme gets](@id th-spheroid-elastic-scheme)

A scheme consumes an inclusion's **volume-averaged strain concentration
tensor** ``\mathbb A``, defined by
``\langle\boldsymbol\varepsilon\rangle = \mathbb A : \boldsymbol E`` over the
whole composite inclusion. For a spheroid ``\mathbb A`` is transversely
isotropic about the axis, and the six-dimensional space of symmetric
second-order tensors splits into three subspaces it does not mix:

| subspace | dim | loading | fixes |
|:--|:--:|:--|:--|
| axisymmetric — ``\underline e_3\otimes\underline e_3``, ``\boldsymbol 1 - \underline e_3\otimes\underline e_3`` | 2 | **case I** | a ``2\times2`` block |
| transverse shear — ``\varepsilon_{11}-\varepsilon_{22}``, ``2\varepsilon_{12}`` | 2 | **case II** | one scalar |
| longitudinal shear — ``2\varepsilon_{13}``, ``2\varepsilon_{23}`` | 2 | **case III** | one scalar |

Six solves — the two members of each subspace, which are the same problem
rotated about the axis — fill all six coefficients. That the two members of a
pair agree is a check obtained at no extra cost, and nothing in it enforces
that agreement.

### Averaging without per-layer bookkeeping

The average is taken by the **divergence theorem**, which reduces it to a
surface integral on a confocal boundary:

```math
\langle\boldsymbol\varepsilon\rangle\,V
   = \oint_{q=q_N}\underline u\stackrel{s}{\otimes}\underline e_q\,\mathrm dS,
\qquad \mathrm dS = c^2\,\bar q\,w\,\mathrm dp\,\mathrm d\varphi .
```

With perfect interfaces ``\underline u`` is continuous, so the *interior*
boundaries cancel in pairs and only the outer surface survives — whatever
``N`` is, and with no volume integral anywhere. Across a spring the boundaries
do not cancel: they leave the opening ``[\![\underline u]\!]`` of the spring, and
the moment taken on the side of the matrix of the outer surface counts all the
openings, which is the convention of the package for a particle with
imperfect interfaces. A **single layer's** average is the difference of the two
moments on its own boundaries.

The stress has no such term. The particle is the union of its layers, and an
interface has no volume, so the average stress is that of the layers,
``\langle\boldsymbol\sigma\rangle = \mathbb A_{\sigma\varepsilon}:\boldsymbol E`` with

```math
\mathbb A_{\sigma\varepsilon} = \sum_k f_k\,\mathbb C_k:\mathbb A_k ,
```

whether the interfaces are perfect or springs. It is the tensor the
self-consistent schemes read, and not ``\mathbb C_1:\mathbb A`` for any single
``\mathbb C_1``. The stiffness contribution tensor follows from it and from the
average strain of the whole particle,

```math
\mathbb N_C = \mathbb A_{\sigma\varepsilon} - \mathbb C_0:\mathbb A
  = \sum_k f_k\,\mathbb C_k:\mathbb A_k - \mathbb C_0:\mathbb A ,
```

which reduces to ``\sum_k f_k\,(\mathbb C_k - \mathbb C_0):\mathbb A_k`` with perfect
interfaces; the layers having different moduli, it is irrecoverable from the
total alone. The inner term drops out on its own for the core: the confocal
surface degenerates to the focal segment there and ``\mathrm dS \propto \bar q``
vanishes with it.

With perfect interfaces the two approaches — layers from differences of their
own boundary moments, the total from one moment on the outer boundary — are
independent, so ``\sum_k f_k\mathbb A_k = \mathbb A`` is a check rather than a
restatement. It holds to the truncation accuracy.

## [10. The spring interface](@id th-spheroid-imperfect)

The conduction solver takes a Kapitza resistance or a surface conductance
directly, because the jump they impose projects exactly on the harmonics of the
interface. The elastic spring does not.

Take the normal part of a spring law, ``[u_q] = s_n\,\sigma_{qq}``. Substituting the
two verified forms ``u_q = \bar q\,U_q/(2\mu c w)`` and ``\sigma_{qq} = T_q/(c^2w^4)``:

```math
\frac{U_q^{+}}{\mu^{+}} - \frac{U_q^{-}}{\mu^{-}}
   \;=\; \frac{2\,s_n\,T_q}{c\,\bar q\,w^{3}} .
```

``w^{3} = (q^2-p^2)^{3/2}`` is an **odd** power of the metric factor. No
rearrangement removes it: clearing it from one side plants it on the other. The
condition therefore stops being a polynomial identity in ``p``, and with it go
both the exactness of the Gauss projection and
[the banding](@ref th-spheroid-banding). A perfect interface escapes this
because every geometric factor there is *shared* and cancels; a compliance is a
new length scale that does not.

What remains is what [kushch2018](@citet) does: expand the interface conditions
on the surface harmonics and truncate the infinite system that results. Here
the spring law ``[\![\underline u]\!] = \mathbf{S}\cdot\underline t``, with
``\mathbf{S} = s_n\,\underline e_q\otimes\underline e_q + s_t\,(\boldsymbol{1} - \underline e_q\otimes\underline e_q)``
and the traction ``\underline t = \boldsymbol\sigma\cdot\underline e_q`` continuous,
enters the displacement rows of the matching on the side of the matrix, as
``\underline u - \mathbf{S}\cdot\underline t``, and the rows are projected as before.
The projection is now a truncated one, which converges geometrically with the
number ``D`` of degrees per family. The exact contribution tensor has the major
symmetry, so its asymmetry measures the truncation:

```@example spheroid_elastic
using MeanFieldHomogenization: LayeredSpheroid, SpringInterface, property_contribution, mandel, CanonicalBasis
iso(μ, ν) = TensND.TensISO{3}(2μ * (1 + ν) / (1 - 2ν), 2μ)
C₀, C₁ = iso(1.0, 0.3), iso(100.0, 0.2)
oblate = LayeredSpheroid((1 / 3,), (1.0,), (C₁,); interfaces = (SpringInterface(10.0, 10.0),))
asymmetry(D) = (N = mandel(property_contribution(oblate, C₁, C₀; D), CanonicalBasis{3, Float64}());
    round(LinearAlgebra.norm(N - transpose(N)) / LinearAlgebra.norm(N); sigdigits = 2))
[(D, asymmetry(D)) for D in (6, 10, 16)]
```

The default is ``D = 16`` when an interface is imperfect, 6 otherwise. With
``\mu_1/\mu_0 = 100``, ``\nu_0 = 0.3``, ``\nu_1 = 0.2``, a fraction 0.3 and equal normal and
tangential stiffnesses ``D_s = 10\,\mu_0/l_1``, [kushch2018](@citet) reports for
aligned oblate spheroids of aspect ratio 1/3 the Maxwell estimate
``C_{11}/\mu_0 = 4.9851`` and ``C_{33}/\mu_0 = 3.1216``; Mori–Tanaka on the
same spheroid, which is that estimate for aligned spheroids, gives

```@example spheroid_elastic
using MeanFieldHomogenization: ParticleAssembly, MixedBC, Ellipsoid, add_matrix!, add_particle!, homogenize, MoriTanaka
asm = ParticleAssembly(; boundary = MixedBC(Ellipsoid(1 / cbrt(0.3), 1 / cbrt(0.3), 1 / (3 * cbrt(0.3)))))
add_matrix!(asm, Dict(:C => C₀))
add_particle!(asm, :p, (0.0, 0.0, 0.0), oblate, Dict(:C => C₁))
M = mandel(homogenize(asm, MoriTanaka(), :C), CanonicalBasis{3, Float64}())
import MeanFieldHomogenization
using JSON
row = only(r for r in JSON.parsefile(joinpath(pkgdir(MeanFieldHomogenization), "data", "literature", "kushch2018.json"))["tables"]["maxwell_aligned"]
    if r["D"] == 10.0 && isapprox(r["e"], 1 / 3))
(computed = round.((M[1, 1], M[3, 3]); digits = 4), published = (row["C11"], row["C33"]))
```

```@example spheroid_elastic
Main.show_literature("kushch2018") # hide
```

**A thin interphase** — an extra confocal layer — is the other way to model an
imperfect bond. But the two are not interchangeable, and the difference is
worth seeing. The normal thickness of a confocal shell is
``\chi_q\,\mathrm dq`` with ``\chi_q = c\,w/\bar q``, so

```math
\frac{\text{thickness at the equator}}{\text{thickness at the pole}}
  = \frac{q}{\sqrt{q^2-1}} = \omega ,
```

exactly the aspect ratio. A confocal coating on a 1:5 spheroid is five times
thicker around its waist than at its tips. This is "confocal surfaces are not
homothetic" stated in millimeters; it means a confocal interphase models a
compliance that **varies along the interface** rather than a uniform spring.

```@example spheroid_elastic
χ = lame_coefficients(S)
[simplify(subs(χ[3], p => 1)),                       # pole
 simplify(subs(χ[3], p => 0)),                       # equator
 simplify(subs(χ[3], p => 0) / subs(χ[3], p => 1) - q / sqrt(q^2 - 1))]
```

## [11. The membrane interface](@id th-spheroid-membrane)

A membrane is the dual of a spring: the displacement is continuous across it,
and the traction jumps. It is a film of vanishing thickness that resists being
stretched in its plane, [`MembraneInterface`](@ref)`(κs, μs)`, with the surface
moduli ``\kappa^{\mathrm s} = \lambda^{\mathrm s} + \mu^{\mathrm s}`` and
``\mu^{\mathrm s}`` (a force per unit length). The sphere carries it in closed
form, [mode by mode](@ref th-layered-sphere); on a spheroid it joins the
truncated projection of the spring.

**The law.** Let ``\boldsymbol P = \boldsymbol 1 - \underline e_q\otimes\underline e_q``
project on the tangent plane of the interface. The film sees the strain of the
solids in that plane, and answers by a surface stress, tangent too:

```math
\boldsymbol\varepsilon^{\mathrm s} = \boldsymbol P\cdot\boldsymbol\varepsilon\cdot\boldsymbol P ,
\qquad
\boldsymbol\sigma^{\mathrm s} = 2\mu^{\mathrm s}\,\boldsymbol\varepsilon^{\mathrm s}
   + \lambda^{\mathrm s}\,(\operatorname{tr}\boldsymbol\varepsilon^{\mathrm s})\,\boldsymbol P .
```

``\boldsymbol\varepsilon^{\mathrm s}`` involves only derivatives along the
interface, so it is the same on both sides. No residual surface tension is
considered: the law is the linear one, about a stress-free film.

**The jump.** Cut a piece ``\Sigma`` out of the film. It receives the traction
``\boldsymbol\sigma^{+}\cdot\underline e_q`` from the solid outside,
``-\boldsymbol\sigma^{-}\cdot\underline e_q`` from the solid inside, and along
its edge the force ``\boldsymbol\sigma^{\mathrm s}\cdot\underline\nu`` per unit
length, ``\underline\nu`` being the outward normal of the edge in the tangent
plane. The divergence theorem on the surface turns the edge term into
``\int_\Sigma \operatorname{div}_{\mathrm s}\boldsymbol\sigma^{\mathrm s}\,\mathrm dS``,
and ``\Sigma`` is arbitrary:

```math
[\![\boldsymbol\sigma]\!]\cdot\underline e_q + \operatorname{div}_{\mathrm s}\boldsymbol\sigma^{\mathrm s} = \underline 0 ,
\qquad
[\![\underline u]\!] = \underline 0 .
```

In the matching of [section 5](@ref th-spheroid-interface) the traction rows
therefore compare the inner traction with
``\underline t + \operatorname{div}_{\mathrm s}\boldsymbol\sigma^{\mathrm s}`` on the side
of the matrix, just as the displacement rows of a spring compare the inner
displacement with ``\underline u - \mathbf S\cdot\underline t``.

**The surface divergence.** On the *Cartesian* components of
``\boldsymbol\sigma^{\mathrm s}`` the divergence needs no connection
coefficient: with the scale factors ``\chi_\varphi = c\,\bar p\,\bar q`` and
``\chi_p = c\,w/\bar p`` of the two coordinates that run along the interface,

```math
\operatorname{div}_{\mathrm s}\boldsymbol\sigma^{\mathrm s}
  = \frac{1}{\chi_\varphi}\,\frac{\partial\boldsymbol\sigma^{\mathrm s}}{\partial\varphi}\cdot\underline e_\varphi
  + \frac{1}{\chi_p}\,\frac{\partial\boldsymbol\sigma^{\mathrm s}}{\partial p}\cdot\underline e_p .
```

The strain of a mode comes from the Hessian of its potentials, which the
evaluator of [section 7](@ref th-spheroid-one-evaluator) already carries; the
two derivatives above are taken by dual numbers in ``(\varphi, p)``. The curvature
of the spheroid is in there without being written: the derivative of
``\boldsymbol P`` along the surface is what gives the divergence its normal
component, ``-\boldsymbol\sigma^{\mathrm s}:\boldsymbol b`` with ``\boldsymbol b`` the
curvature tensor. On a sphere of radius ``r`` under a uniform radial
displacement ``u_r``, ``\boldsymbol\sigma^{\mathrm s} = 2\kappa^{\mathrm s}(u_r/r)\,\boldsymbol P``
and ``\operatorname{div}_{\mathrm s}\boldsymbol P = -(2/r)\,\underline e_r``, hence
``[\![\sigma_{rr}]\!] = 4\kappa^{\mathrm s}u_r/r^2``: the law of the layered sphere.

**The stress the film carries.** The average stress of a particle is defined
from the tractions on its boundary,
``V\,\langle\boldsymbol\sigma\rangle = \oint_{\partial\Omega}(\boldsymbol\sigma\cdot\underline n)\otimes\underline x\,\mathrm dS``.
In each solid ``\operatorname{div}\boldsymbol\sigma = \underline 0``, so the
integral of ``\boldsymbol\sigma`` over a layer is the same moment taken on its
two faces. Adding the layers leaves, on each membrane ``\Gamma``, the moment of
the jump, which the law above and an integration by parts on the closed surface
turn into the integral of the surface stress
(``\operatorname{grad}_{\mathrm s}\underline x = \boldsymbol P``):

```math
\oint_\Gamma \bigl([\![\boldsymbol\sigma]\!]\cdot\underline e_q\bigr)\otimes\underline x\,\mathrm dS
 = -\oint_\Gamma \operatorname{div}_{\mathrm s}\boldsymbol\sigma^{\mathrm s}\otimes\underline x\,\mathrm dS
 = \oint_\Gamma \boldsymbol\sigma^{\mathrm s}\,\mathrm dS ,
\qquad
\langle\boldsymbol\sigma\rangle = \sum_k f_k\,\mathbb C_k:\langle\boldsymbol\varepsilon\rangle_k
   + \frac{1}{V}\sum_{\Gamma}\oint_\Gamma\boldsymbol\sigma^{\mathrm s}\,\mathrm dS .
```

The film is part of what the particle carries. The strain has no such term,
the displacement being continuous.

**What it is checked against.** Three references, none of which uses the
code path above. The surface divergence is recomputed in Cartesian coordinates
from the displacement alone (the test suite, to ``10^{-9}``). A membrane without
stiffness gives the perfect interface to the last bit. And a nearly spherical
spheroid tends to the sphere with the same membranes, the gap being of the
order of the eccentricity, on the strain and on the stress alike:

```@example spheroid_elastic
using MeanFieldHomogenization: LayeredSphere, MembraneInterface, gradient_gradient_concentration, flux_gradient_concentration
film = (MembraneInterface(0.7, 0.4),)
gap(f, ε) = (ball = f(LayeredSphere((cbrt(1 + ε),), (C₁,); interfaces = film), C₁, C₀);
    round(LinearAlgebra.norm(f(LayeredSpheroid((1 + ε,), (1.0,), (C₁,); interfaces = film), C₁, C₀) - ball) / LinearAlgebra.norm(ball); sigdigits = 2))
[(ε, gap(gradient_gradient_concentration, ε), gap(flux_gradient_concentration, ε)) for ε in (1.0e-2, 1.0e-3)]
```

Away from the sphere the truncation is measured as for the spring, by the
asymmetry of the contribution tensor. Leaving the stress of the film out of the
average breaks that symmetry at once, which checks the last formula:

```@example spheroid_elastic
prolate = LayeredSpheroid((3.0,), (1.0,), (C₁,); interfaces = film)
asym(N) = round(LinearAlgebra.norm(N - transpose(N)) / LinearAlgebra.norm(N); sigdigits = 2)
canon(t) = mandel(t, CanonicalBasis{3, Float64}())
with_film = [(D, asym(canon(property_contribution(prolate, C₁, C₀; D)))) for D in (6, 10, 16)]
r = MeanFieldHomogenization.LayeredSpheroids.spheroid_layer_strain_concentration(prolate, C₀)
without_film = asym(canon(property_contribution(prolate, C₁, C₀) - r.surface))
(; with_film, without_film)
```

## [12. Appendix — the two formulas from BB2020 this page leans on](@id th-spheroid-elastic-appendix)

Recalled because the argument above uses them, not for completeness; the chart
itself is on [the conduction page](@ref th-spheroid-chart).

**Orthogonality (appendix B).** The projections that turn a matching condition
into equations are Legendre projections, and two orthogonality relations do the
work — the plain one for a condition already free of ``p``-derivatives, and the
weighted one that
[the tangential condition](@ref th-spheroid-banding) is built around:

```math
\begin{aligned}
\int_{-1}^{1} P_n(p)\,P_m(p)\,\mathrm dp &= \frac{2}{2n+1}\,\delta_{nm},
\\
\int_{-1}^{1} (1-p^2)\,P_n'(p)\,P_m'(p)\,\mathrm dp &= \frac{2n(n+1)}{2n+1}\,\delta_{nm}.
\end{aligned}
```

The second is why ``1-p^2`` is the *natural* weight there rather than a
convenient one.

**Precision (appendix C).** Keeping ``\mathcal N`` terms means a highest degree
of ``2\mathcal N - 1``, and the coupling between degrees has to be computed to

```math
\max\!\left(0.8\,(2\mathcal N - 1),\; 16\right)\ \text{significant digits}
```

which is what [the ceiling measured above](@ref th-spheroid-elastic-solver)
runs into. Both relations, checked:

```@example spheroid_elastic
[simplify(integrate(P(3) * P(3), (p, -1, 1)) - Sym(2) // 7),
 simplify(integrate(P(2) * P(4), (p, -1, 1))),
 simplify(integrate((1 - p^2) * diff(P(3), p)^2, (p, -1, 1)) - Sym(2 * 3 * 4) // 7),
 simplify(integrate((1 - p^2) * diff(P(2), p) * diff(P(4), p), (p, -1, 1)))]
```

## 13. What is left to implement

Two pieces are left:

- **Pointwise fields.** The solver returns the harmonic amplitudes, so
  ``\underline u``, ``\boldsymbol\varepsilon`` and ``\boldsymbol\sigma`` at a
  point are a matter of summing modes — the conduction side already offers
  that through `local_temperature` and its siblings.
- **An arbitrary axis.** The elementary problems are written about
  ``\underline e_3``; a spheroid tilted in the global frame needs the result
  rotated, which the solver does not yet do for you.

[The roadmap](@ref dev-elastic-spheroid) carries the numerical traps that apply
throughout.

## Where to go next

The last pattern of the chapter,
[Layered ellipsoid](@ref th-layered-ellipsoid), gives the three axes of the
confocal layers distinct lengths, in conduction, where no series is needed.
The finite-element counterpart of the layered spheroid, calibrated against the
confocal solutions and carried to nested spheroids with freely chosen
semi-axes, is the tutorial
[A layered spheroid, meshed](@ref tut-axi-layered-spheroid).

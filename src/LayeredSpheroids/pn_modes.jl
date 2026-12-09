# =============================================================================
#  pn_modes.jl — one Papkovich–Neuber harmonic mode, and the fields it makes.
#
#  The three elementary problems of Duan et al. (2005) differ only in WHICH
#  potentials are active, at which order `m`, and what the remote field is. The
#  operators are the same for all three, because Papkovich–Neuber is:
#
#      2μ u = ∇Φ - 4(1-ν) φ⃗,          Φ = φ₀ + x⃗·φ⃗,   φ⃗ = (φ₁, φ₂, φ₃)
#      σ    = -2ν (div φ⃗) 𝟙 + ∇∇Φ - 4(1-ν) sym(∇φ⃗)
#
#  both verified symbolically for four arbitrary harmonic potentials (see
#  `test/LayeredSpheroids/test_pn_symbolic.jl`). So there is one evaluator, and
#  the cases are data.
#
#  WHY A JET AND NOT AUTOMATIC DIFFERENTIATION. A mode is a product of three
#  univariate functions, `Pₙᵐ(p) · Rₙᵐ(q) · T(mφ)`, so every derivative of it is
#  a product of tabulated pieces — nothing to differentiate. What does need
#  differentiating is `Φ`, whose `x⃗·φ⃗` term multiplies a mode by a coordinate.
#  A second-order jet carries value, gradient and Hessian through that product
#  by Leibniz, exactly, in whatever element type is in play, and without
#  nesting `ForwardDiff` inside a solve that may itself be differentiated.
# =============================================================================

"""
    Jet2{T}

Value, gradient and Hessian of a scalar function of ``(\\varphi, p, q)``, carried
together so that products differentiate themselves.

`d` = ``(\\partial_\\varphi, \\partial_p, \\partial_q)`` and `h` = ``(\\partial_{\\varphi\\varphi}, \\partial_{pp}, \\partial_{qq}, \\partial_{\\varphi p}, \\partial_{\\varphi q}, \\partial_{pq})``.
"""
struct Jet2{T}
    v::T
    d::NTuple{3, T}
    h::NTuple{6, T}
end

Jet2{T}(v) where {T} = Jet2{T}(T(v), ntuple(_ -> zero(T), 3), ntuple(_ -> zero(T), 6))
Base.eltype(::Jet2{T}) where {T} = T
Base.zero(::Type{Jet2{T}}) where {T} = Jet2{T}(zero(T))

Base.:+(a::Jet2{T}, b::Jet2{T}) where {T} =
    Jet2{T}(a.v + b.v, a.d .+ b.d, a.h .+ b.h)
Base.:-(a::Jet2{T}) where {T} = Jet2{T}(-a.v, .-a.d, .-a.h)
Base.:-(a::Jet2{T}, b::Jet2{T}) where {T} = a + (-b)
Base.:*(s::Number, a::Jet2{T}) where {T} = Jet2{T}(s * a.v, s .* a.d, s .* a.h)
Base.:*(a::Jet2, s::Number) = s * a

Base.convert(::Type{Jet2{T}}, a::Jet2{T}) where {T} = a
Base.convert(::Type{Jet2{T}}, a::Jet2) where {T} =
    Jet2{T}(T(a.v), T.(a.d), T.(a.h))
Base.promote_rule(::Type{Jet2{A}}, ::Type{Jet2{B}}) where {A, B} = Jet2{promote_type(A, B)}

# Leibniz. The Hessian slots are ordered (φφ, pp, qq, φp, φq, pq), so the
# mixed ones pair the two distinct first derivatives.
const _MIX = ((1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3))

function Base.:*(a::Jet2, b::Jet2)
    T = promote_type(eltype(a), eltype(b))
    return convert(Jet2{T}, a) * convert(Jet2{T}, b)
end

function Base.:*(a::Jet2{T}, b::Jet2{T}) where {T}
    v = a.v * b.v
    d = ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 3)
    h = ntuple(
        k -> let (i, j) = _MIX[k]
            a.h[k] * b.v + a.v * b.h[k] + a.d[i] * b.d[j] + a.d[j] * b.d[i]
        end, 6
    )
    return Jet2{T}(v, d, h)
end

"""
    _coord_jets(ϕ, p, q, c) -> (x, y, z)

The Cartesian coordinates as jets in ``(\\varphi, p, q)``:
``x = c\\,\\bar p\\,\\bar q\\cos\\varphi``, ``y = c\\,\\bar p\\,\\bar q\\sin\\varphi``, ``z = c\\,p\\,q``, with ``\\bar p = \\sqrt{1-p^2}``,
``\\bar q = \\sqrt{q^2-1}``. These are what multiply ``\\varphi_1, \\varphi_2, \\varphi_3`` inside ``\\Phi``.
"""
function _coord_jets(ϕ, p, q, c, ::Type{T}) where {T}
    z0 = zero(T)
    pb, qb = sqrt(one(T) - T(p)^2), sqrt(T(q)^2 - one(T))
    # ρ = c p̄ q̄ and its derivatives; p̄' = -p/p̄, q̄' = q/q̄
    ρ = c * pb * qb
    ρp = c * (-p / pb) * qb
    ρq = c * pb * (q / qb)
    ρpp = c * qb * (-(one(T)) / pb - p^2 / pb^3)
    ρqq = c * pb * (one(T) / qb - q^2 / qb^3)
    ρpq = c * (-p / pb) * (q / qb)
    cϕ, sϕ = cos(T(ϕ)), sin(T(ϕ))
    # x = ρ cos φ
    xj = Jet2{T}(
        ρ * cϕ, (-ρ * sϕ, ρp * cϕ, ρq * cϕ),
        (-ρ * cϕ, ρpp * cϕ, ρqq * cϕ, -ρp * sϕ, -ρq * sϕ, ρpq * cϕ)
    )
    yj = Jet2{T}(
        ρ * sϕ, (ρ * cϕ, ρp * sϕ, ρq * sϕ),
        (-ρ * sϕ, ρpp * sϕ, ρqq * sϕ, ρp * cϕ, ρq * cϕ, ρpq * sϕ)
    )
    zj = Jet2{T}(
        c * p * q, (z0, c * q, c * p),
        (z0, z0, z0, z0, z0, c)
    )
    return xj, yj, zj
end

"""
    PNMode(potential, regularity, n, m, trig)

One harmonic mode of one Papkovich–Neuber potential.

- `potential ∈ 0:3` — which of ``\\varphi_0, \\varphi_1, \\varphi_2, \\varphi_3`` it belongs to.
- `regularity ∈ (:regular, :irregular)` — the ``q``-dependence, in Barthélémy &
  Bignonnet's own words (2020, §2): ``P_n^m(p)\\,P_n^m(q)`` has a finite limit as
  ``q \\to 1`` and is a **regular** harmonic, ``P_n^m(p)\\,Q_n^m(q)`` blows up there and is
  an **irregular** one. A core admits only regular harmonics, the matrix only
  irregular ones plus the remote field.
- `n`, `m` — degree and order.
- `trig ∈ (:cos, :sin)` — the azimuthal factor ``\\cos m\\varphi`` or ``\\sin m\\varphi``.

## Amplitude naming

Barthélémy & Bignonnet write the series of layer ``\\ell`` as

```math
\\sum P_n^m(p)\\,\\Bigl\\{\\bigl[a^m_{\\ell,n} P_n^m(q) + b^m_{\\ell,n} Q_n^m(q)\\bigr]\\cos m\\varphi
 + \\bigl[c^m_{\\ell,n} P_n^m(q) + d^m_{\\ell,n} Q_n^m(q)\\bigr]\\sin m\\varphi\\Bigr\\}
```

so ``a, b, c, d`` mean *regular-cos, irregular-cos, regular-sin, irregular-sin* —
see [`bb_letter`](@ref). Conduction has one field; elasticity has four
potentials, so the letters carry a potential index as well,
``a^{i,m}_{\\ell,n}, \\dots, d^{i,m}_{\\ell,n}``.

!!! warning "A letter encodes `(regularity, trig)`, never a potential"
    Labeling case I's four families `:A, :B, :C, :D` for ``(\\varphi_0, \\mathrm{reg})``, ``(\\varphi_0, \\mathrm{irr})``, ``(\\varphi_3, \\mathrm{reg})``, ``(\\varphi_3, \\mathrm{irr})`` would
    collide with the convention above, where ``c`` and ``d`` are the *sine*
    families. The pair is therefore carried explicitly.
"""
struct PNMode
    potential::Int
    regularity::Symbol
    n::Int
    m::Int
    trig::Symbol
end

"""
    bb_letter(mode) -> Symbol

Barthélémy & Bignonnet's amplitude letter for a mode: `:a` regular-cos, `:b`
irregular-cos, `:c` regular-sin, `:d` irregular-sin. The potential index rides
alongside as a superscript and is not part of the letter.
"""
function bb_letter(mode::PNMode)
    reg = mode.regularity === :regular
    cs = mode.trig === :cos
    reg && cs && return :a
    !reg && cs && return :b
    reg && return :c
    return :d
end

"""
    _branch_kinds(m, regularity) -> (p_branch, q_branch)

Legendre table symbols for the two branches at order `m`. The ``p`` branch is
always of the first kind (``|p| \\le 1``); the ``q`` branch is ``P_n^m`` for a regular
harmonic, ``Q_n^m`` for an irregular one.
"""
@inline function _branch_kinds(m::Int, regularity::Symbol)
    reg = regularity === :regular
    m == 0 && return (:P0, reg ? :P0 : :Q0)
    m == 1 && return (:P1p, reg ? :P1 : :Q1)
    m == 2 && return (:P2p, reg ? :P2 : :Q2)
    throw(ArgumentError("PNMode: order m = $m is not tabulated (0, 1, 2 only)"))
end

"""
    _assoc_second(y, dy, x, n, m) -> y''

Second derivative from the associated Legendre equation,

```math
(1-x^2)\\,y'' - 2x\\,y' + \\Bigl[n(n+1) - \\frac{m^2}{1-x^2}\\Bigr]\\,y = 0,
```

which ``P_n^m`` and ``Q_n^m`` both satisfy on either branch. Nothing tabulates it.
"""
@inline function _assoc_second(y, dy, x, n::Int, m::Int)
    om = 1 - x^2
    return (2 * x * dy - (n * (n + 1) - m^2 / om) * y) / om
end

"""
    _LegendreAt{T}(p, q, Nmax)

The Legendre tables of one point ``(p, q)``, each kind built once for every
degree up to `Nmax` on first use, then read by every mode evaluated there: a
mode needs one degree, and building its table alone, per mode and per point,
made them most of the cost of the elastic solve. The tables do not depend on the
azimuth, so one cache serves a whole ring of quadrature points.

``Q_n^m`` comes from a downward recurrence started above `Nmax`, so it may differ
by a few ulp from a table built up to ``n`` alone (see [`legendre_degrees`](@ref)).
"""
struct _LegendreAt{T}
    p::T
    q::T
    Nmax::Int
    ptabs::Dict{Symbol, Tuple{Vector{T}, Vector{T}}}
    qtabs::Dict{Symbol, Tuple{Vector{T}, Vector{T}}}
end
_LegendreAt{T}(p, q, Nmax::Int) where {T} = _LegendreAt{T}(
    T(p), T(q), Nmax, Dict{Symbol, Tuple{Vector{T}, Vector{T}}}(), Dict{Symbol, Tuple{Vector{T}, Vector{T}}}()
)

# The value and derivative of degree `n` of one branch: from the point's cache,
# or, without one, from a table built for that degree alone.
@inline function _branch_value(kind::Symbol, x, n::Int, ::Nothing)
    v, d = legendre_degrees(kind, x, n:n)
    return v[1], d[1]
end
@inline function _branch_value(kind::Symbol, x, n::Int, tabs::Dict, Nmax::Int)
    tab, dtab = get!(() -> legendre_table(kind, x, Nmax), tabs, kind)
    return tab[n + 1], dtab[n + 1]
end
_p_value(kind, p, n, ::Nothing) = _branch_value(kind, p, n, nothing)
_q_value(kind, q, n, ::Nothing) = _branch_value(kind, q, n, nothing)
_p_value(kind, p, n, L::_LegendreAt) = _branch_value(kind, L.p, n, L.ptabs, L.Nmax)
_q_value(kind, q, n, L::_LegendreAt) = _branch_value(kind, L.q, n, L.qtabs, L.Nmax)

"""
    _mode_jet(mode, ϕ, p, q, ::Type{T}, tables = nothing) -> Jet2{T}

The mode's own potential as a jet: ``P_n^m(p)\\,R_n^m(q)\\,T(m\\varphi)`` with all nine
derivatives, each a product of tabulated univariate pieces, read from `tables`
(a [`_LegendreAt`](@ref) of the point) when one is given.
"""
function _mode_jet(mode::PNMode, ϕ, p, q, ::Type{T}, tables = nothing) where {T}
    kp, kq = _branch_kinds(mode.m, mode.regularity)
    n, m = mode.n, mode.m
    P, dP = _p_value(kp, T(p), n, tables)
    R, dR = _q_value(kq, T(q), n, tables)
    ddP = _assoc_second(P, dP, T(p), n, m)
    ddR = _assoc_second(R, dR, T(q), n, m)
    mϕ = m * T(ϕ)
    Tt, dTt = mode.trig === :cos ? (cos(mϕ), -m * sin(mϕ)) : (sin(mϕ), m * cos(mϕ))
    ddTt = -m^2 * Tt
    return Jet2{T}(
        P * R * Tt,
        (P * R * dTt, dP * R * Tt, P * dR * Tt),
        (P * R * ddTt, ddP * R * Tt, P * ddR * Tt, dP * R * dTt, P * dR * dTt, dP * dR * Tt)
    )
end

"""
    _chart_grad(j, p, q, c) -> (gφ, gp, gq)

Physical gradient components of a jet in the orthonormal chart frame:
``(\\underline{\\operatorname{grad}}\\,F)_\\varphi = F_\\varphi/(c\\,\\bar p\\,\\bar q)``, ``(\\underline{\\operatorname{grad}}\\,F)_p = \\bar p\\,F_p/(c\\,w)``, ``(\\underline{\\operatorname{grad}}\\,F)_q = \\bar q\\,F_q/(c\\,w)``,
with ``w = \\sqrt{q^2-p^2}``.
"""
@inline function _chart_grad(j::Jet2{T}, p, q, c) where {T}
    pb, qb, w = sqrt(one(T) - T(p)^2), sqrt(T(q)^2 - one(T)), sqrt(T(q)^2 - T(p)^2)
    return (j.d[1] / (c * pb * qb), pb * j.d[2] / (c * w), qb * j.d[3] / (c * w))
end

"""
    _chart_hess(j, p, q, c) -> NTuple{6}

Physical Hessian components in the chart frame, ordered
``(\\varphi\\varphi, pp, qq, \\varphi p, \\varphi q, pq)``. Extracted from the chart rather than quoted — the
expression is linear in the derivatives, so each coefficient is unambiguous,
and the six are checked in `test_pn_symbolic.jl`. With ``\\bar p^2 = 1-p^2``,
``\\bar q^2 = q^2-1``, ``w^2 = q^2-p^2`` and ``S = q F_q - p F_p``:

```math
\\begin{aligned}
c^2 H_{\\varphi\\varphi} &= F_{\\varphi\\varphi}/(\\bar p^2\\bar q^2) + S/w^2,\\\\
c^2 H_{pp} &= \\bar p^2 F_{pp}/w^2 + \\bar q^2 S/w^4,\\\\
c^2 H_{qq} &= \\bar q^2 F_{qq}/w^2 + \\bar p^2 S/w^4,\\\\
c^2 H_{\\varphi p} &= \\bigl[F_{\\varphi p} + p F_\\varphi/\\bar p^2\\bigr]/(w\\,\\bar q),\\\\
c^2 H_{\\varphi q} &= \\bigl[F_{\\varphi q} - q F_\\varphi/\\bar q^2\\bigr]/(\\bar p\\,w),\\\\
c^2 H_{pq} &= \\bar p\\,\\bar q\\,\\bigl[F_{pq}/w^2 + (p F_q - q F_p)/w^4\\bigr].
\\end{aligned}
```

Their trace is the spheroidal Laplacian, which is how they were first checked.
"""
@inline function _chart_hess(j::Jet2{T}, p, q, c) where {T}
    pb2, qb2, w2 = one(T) - T(p)^2, T(q)^2 - one(T), T(q)^2 - T(p)^2
    pb, qb, w = sqrt(pb2), sqrt(qb2), sqrt(w2)
    Fϕ, Fp, Fq = j.d
    Fϕϕ, Fpp, Fqq, Fϕp, Fϕq, Fpq = j.h
    S = q * Fq - p * Fp
    ic2 = one(T) / c^2
    return (
        ic2 * (Fϕϕ / (pb2 * qb2) + S / w2),
        ic2 * (pb2 * Fpp / w2 + qb2 * S / w2^2),
        ic2 * (qb2 * Fqq / w2 + pb2 * S / w2^2),
        ic2 * (Fϕp + p * Fϕ / pb2) / (w * qb),
        ic2 * (Fϕq - q * Fϕ / qb2) / (pb * w),
        ic2 * pb * qb * (Fpq / w2 + (p * Fq - q * Fp) / w2^2),
    )
end

"""
    _cartesian_in_chart(ϕ, p, q, ::Type{T}) -> NTuple{3,NTuple{3,T}}

``\\underline{e}_i\\cdot\\underline{e}_a`` for ``i = 1, 2, 3`` (Cartesian) and ``a = \\varphi, p, q`` (chart) — the chart's
own normalized basis, read column-wise. Needed because ``\\underline{\\varphi}`` is a vector of
CARTESIAN components while everything else lives in the chart frame.
"""
@inline function _cartesian_in_chart(ϕ, p, q, ::Type{T}) where {T}
    pb, qb, w = sqrt(one(T) - T(p)^2), sqrt(T(q)^2 - one(T)), sqrt(T(q)^2 - T(p)^2)
    cϕ, sϕ = cos(T(ϕ)), sin(T(ϕ))
    return (
        (-sϕ, -p * qb * cϕ / w, q * pb * cϕ / w),
        (cϕ, -p * qb * sϕ / w, q * pb * sϕ / w),
        (zero(T), q * pb / w, p * qb / w),
    )
end

# Φ = φ₀ + x φ₁ + y φ₂ + z φ₃ for a mode of the potential `i`: only the mode's
# own term survives.
_papkovich_scalar(jφ::Jet2, i::Int, ϕ, p, q, c, ::Type{T}) where {T} =
    i == 0 ? jφ : _coord_jets(ϕ, p, q, c, T)[i] * jφ

"""
    mode_fields(mode, ϕ, p, q, c, μ, ν, ::Type{T}, tables = nothing) -> (u, t)

Displacement and traction of one unit-amplitude mode, in the chart frame:
``\\underline{u} = (u_\\varphi, u_p, u_q)`` and ``\\underline{t} = \\boldsymbol{\\sigma}\\cdot\\underline{e}_q = (\\sigma_{\\varphi q}, \\sigma_{pq}, \\sigma_{qq})``.

This is the single evaluator all three elementary problems go through. What
distinguishes them is which modes are in the list, not how a mode is turned
into fields.
"""
function mode_fields(mode::PNMode, ϕ, p, q, c, μ, ν, ::Type{T}, tables = nothing) where {T}
    jφ = _mode_jet(mode, ϕ, p, q, T, tables)
    i = mode.potential
    Φj = _papkovich_scalar(jφ, i, ϕ, p, q, c, T)
    gΦ = _chart_grad(Φj, p, q, c)
    H = _chart_hess(Φj, p, q, c)

    # The `·q` column of the Hessian, in the slot order (φφ, pp, qq, φp, φq, pq):
    # (H_φq, H_pq, H_qq) = (H[5], H[6], H[3]).
    Hq = (H[5], H[6], H[3])

    if i == 0
        # `φ⃗ = 0`: this mode lives in `φ₀` alone, so `σ = ∇∇Φ`.
        return ntuple(a -> gΦ[a] / (2 * μ), 3), Hq
    end

    e = _cartesian_in_chart(ϕ, p, q, T)[i]  # ê_i · e_a
    gφ = _chart_grad(jφ, p, q, c)           # ∇φ_i in the chart frame
    fourν = 4 * (1 - ν)
    # `φ⃗ = φ_i ê_i`, so its chart components are `φ_i (ê_i·e_a)`.
    u = ntuple(a -> (gΦ[a] - fourν * jφ.v * e[a]) / (2 * μ), 3)
    # `div φ⃗ = ∇φ_i · ê_i`, and `sym(∇φ⃗)_{aq} = ½[(∇φ_i)_a e_q + (∇φ_i)_q e_a]`.
    divφ = gφ[1] * e[1] + gφ[2] * e[2] + gφ[3] * e[3]
    δ_q = (zero(T), zero(T), one(T))
    t = ntuple(
        a -> -2 * ν * divφ * δ_q[a] + Hq[a] -
            fourν * (gφ[a] * e[3] + gφ[3] * e[a]) / 2, 3
    )
    return u, t
end

"""
    mode_surface_strain(mode, ϕ, p, q, c, μ, ν, ::Type{T}, tables = nothing) -> (ε_φφ, ε_pp, ε_φp)

Strain of one unit-amplitude mode in the tangent plane of the confocal surface
through the point, in the chart frame: the components of
``2\\mu\\,\\boldsymbol{\\varepsilon} = \\operatorname{grad}\\operatorname{grad}\\Phi -
4(1-\\nu)\\operatorname{sym}\\operatorname{grad}\\underline{\\varphi}`` along
``\\underline{e}_\\varphi`` and ``\\underline{e}_p``. It is what a membrane interface
reads ([`MembraneInterface`](@ref)).
"""
function mode_surface_strain(mode::PNMode, ϕ, p, q, c, μ, ν, ::Type{T}, tables = nothing) where {T}
    jφ = _mode_jet(mode, ϕ, p, q, T, tables)
    i = mode.potential
    H = _chart_hess(_papkovich_scalar(jφ, i, ϕ, p, q, c, T), p, q, c)
    Ht = (H[1], H[2], H[4])
    i == 0 && return Ht ./ (2 * μ)
    e = _cartesian_in_chart(ϕ, p, q, T)[i]
    gφ = _chart_grad(jφ, p, q, c)
    sym = (gφ[1] * e[1], gφ[2] * e[2], (gφ[1] * e[2] + gφ[2] * e[1]) / 2)
    return (Ht .- 4 * (1 - ν) .* sym) ./ (2 * μ)
end

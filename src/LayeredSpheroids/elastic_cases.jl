# =============================================================================
#  elastic_cases.jl — the three elementary problems, and the strain
#  concentration tensor they add up to.
#
#  `pn_modes.jl` turns one harmonic mode into `u` and the traction; this file
#  says WHICH modes each elementary problem uses, what its remote field is, and
#  how the six independent remote strains give the concentration tensor a
#  mean-field scheme consumes.
#
#  THE DECOMPOSITION. For a spheroid the concentration tensor is transversely
#  isotropic about the axis, and the six-dimensional space of symmetric
#  second-order tensors splits into three subspaces it does not mix:
#
#      axisymmetric      (2)  ê₃⊗ê₃ and 𝟙 - ê₃⊗ê₃        case I
#      transverse shear  (2)  ε₁₁-ε₂₂ and 2ε₁₂           case II
#      longitudinal      (2)  2ε₁₃ and 2ε₂₃              case III
#
#  Each case is run twice (the two members of its subspace, related by a
#  rotation about the axis and distinguished only by `cos` against `sin`), so
#  six solves fill the tensor — and the two members of a pair must agree, which
#  is a free check on the whole construction.
#
#  NO RIGID-BODY ROTATIONS ARE NEEDED, and that is worth stating because Duan
#  et al. (2005) add two to case III and attribute to their omission the error
#  in Riccardi & Montheillet (1999). With the FULL four-potential set a rigid
#  rotation about ê₂ is already spanned: `φ₁ = A z`, `φ₃ = -A x` gives
#  `u ∝ (z, 0, -x)`, the antisymmetric combination of the very two potentials
#  whose symmetric combination is the remote shear. Duan's extra unknowns are
#  an artifact of a gauge that drops one of them, not a physical requirement.
#  The Eshelby oracle confirms it: case III lands on the analytic answer to
#  `1e-15` with no rotation in the unknown list.
#
#  ONE FIELD-FREE COMBINATION PER REGULAR REGION, removed before the solve.
#  Papkovich–Neuber potentials are not unique: for any harmonic `ζ`,
#  `φ⃗ = ∇ζ`, `φ₀ = 4(1-ν) ζ - x⃗·∇ζ` give `Φ = 4(1-ν) ζ` and hence `u = 0`.
#  With the families of a case, `φ⃗ = ∇ζ` must stay inside the active
#  potentials, which leaves one `ζ` in each shear case and none in case I
#  (see `_gauge_group`). It is a polynomial, so it lives in every region with
#  regular modes — the core and each inner shell — and makes those columns
#  exactly dependent: two singular values at `1e-16` for two layers, a solve
#  that returned the concentration to `1e-6` only, differently for `Float64`
#  and for duals. Dropping one column of that combination in each such region
#  spans the same fields with a full-rank system.
# =============================================================================

"""
    ModeGroup(parts, degrees)

Modes that share a single amplitude, and the degrees they run over.

`parts` is a list of `(potential, m, trig, weight)`. Most groups have one part.
Case II needs more: its remote field ties ``\\varphi_1`` and ``\\varphi_2`` together — Duan's
"``(\\varphi_1,\\varphi_2)`` from a single ``\\Psi`` at ``m=1``" — and without
the tie the interface system is underdetermined, eight families answering six
conditions.
"""
struct ModeGroup
    parts::Vector{Tuple{Int, Int, Symbol, Float64}}
    degrees::Vector{Int}
end

ModeGroup(pot::Int, m::Int, trig::Symbol, degrees) =
    ModeGroup([(pot, m, trig, 1.0)], collect(degrees))

"""
    TransverseShearCase(trig)

Case II: a remote transverse shear. `trig = :sin` loads ``2\\varepsilon_{12}``,
`trig = :cos` loads ``\\varepsilon_{11}-\\varepsilon_{22}``; the two are the same
problem rotated by ``45^\\circ`` about the axis.

Active potentials are ``\\varphi_0, \\varphi_3`` at order ``m = 2`` and the tied pair ``(\\varphi_1, \\varphi_2)`` at
``m = 1``.
"""
struct TransverseShearCase
    trig::Symbol
end

"""
    LongitudinalShearCase(trig)

Case III: a remote shear between the axis and a transverse direction.
`trig = :cos` loads ``2\\varepsilon_{13}``, `trig = :sin` loads
``2\\varepsilon_{23}``.

Active potentials are ``\\varphi_0, \\varphi_3`` at order ``m = 1`` and ``\\varphi_1`` (resp. ``\\varphi_2``) at
``m = 0``. No rigid-body rotation is added — see this file's header.
"""
struct LongitudinalShearCase
    trig::Symbol
end

const ElasticCase = Union{AxisymmetricCase, TransverseShearCase, LongitudinalShearCase}

"""
    _case_groups(case, D) -> Vector{ModeGroup}

The unknown families of one region, `D` degrees each.

**Parity is part of the answer, not a detail.** Under ``p \\to -p`` (that is,
``z \\to -z``) a mode picks up ``(-1)^{n+m}``, and each case's remote field fixes which
parity of ``\\Phi`` is admissible; the potentials then inherit one parity each. Case I
puts ``\\varphi_0`` on the even degrees and ``\\varphi_3`` on the odd ones, and so on. Admitting
both parities does **not** merely waste columns: it splices in the *other*
problem of the same order — the one whose remote field is odd where this one's
is even — and the truncated system then leaks between them. That mistake put
case I out by 10% while leaving cases II and III exact, whose higher orders
happen to be less forgiving of it.
"""
_case_groups(::AxisymmetricCase, D::Int) = [
    # `φ₀` on the even degrees, degree 0 INCLUDED. Only its *regular* part is a
    # constant and therefore inert; the irregular one is `P₀(p)Q₀(q) =
    # arccoth q`, an essential mode — dropping it makes the interface system
    # genuinely inconsistent rather than merely rank-deficient, with a residual
    # of `1e-1` instead of `1e-16`. The regular degree-0 column is exactly
    # zero, which the least-squares solve absorbs.
    ModeGroup(0, 0, :cos, 0:2:(2D)),
    ModeGroup(3, 0, :cos, 1:2:(2D - 1)),     # φ₃ odd
]

_case_groups(cs::TransverseShearCase, D::Int) = [
    ModeGroup(0, 2, cs.trig, 2:2:(2D)),
    ModeGroup(3, 2, cs.trig, 3:2:(2D + 1)),
    # The tie. For `:sin` the remote is `φ₁ = A y`, `φ₂ = A x`; for `:cos` it is
    # `φ₁ = A x`, `φ₂ = -A y`. Same `A` either way.
    ModeGroup(
        cs.trig === :sin ?
            [(1, 1, :sin, 1.0), (2, 1, :cos, 1.0)] :
            [(1, 1, :cos, 1.0), (2, 1, :sin, -1.0)],
        collect(1:2:(2D - 1))
    ),
]

_case_groups(cs::LongitudinalShearCase, D::Int) = [
    ModeGroup(0, 1, cs.trig, 2:2:(2D)),
    ModeGroup(cs.trig === :cos ? 1 : 2, 0, :cos, 1:2:(2D - 1)),
    ModeGroup(3, 1, cs.trig, 1:2:(2D - 1)),
]

"""
    _gauge_group(case) -> Union{Nothing, Tuple{Int, Int}}

The `(group index, degree)` in [`_case_groups`](@ref) of the regular column
dropped from each region that has regular modes, or `nothing` when the case has
no field-free combination.

A harmonic `ζ` gives `u = 0` through `φ⃗ = ∇ζ`, `φ₀ = 4(1-ν) ζ - x⃗·∇ζ`. The
families of a case admit it only when `∇ζ` has no component outside the active
potentials and degrees:

- case I keeps `φ₃` alone, so `ζ = ζ(z)`, harmonic, is `z`, whose `φ₃ = 1` is of
  degree 0, outside the odd degrees: none;
- case II ties `(φ₁, φ₂)` at order 1 with `φ₃ = 0`: `ζ = xy` (`:sin`) or
  `(x² - y²)/2` (`:cos`), the tied pair at degree 1 and `φ₀ = (2-4ν) ζ`;
- case III has `φ₂ = 0` (`:cos`): `ζ = x h(z)` harmonic is `x(a + bz)`, and
  `ζ = x` falls outside the odd degrees of `φ₁`, so `ζ = xz` remains, with `φ₁`
  at degree 1 (`φ₂` for `:sin`, `ζ = yz`).

The dropped column is the one of the pair `(φ₁, φ₂)` or of `φ₁`/`φ₂` at degree 1:
its coefficient in the combination is 1, whatever `ν`, where the one of `φ₀`,
`2 - 4ν`, vanishes for an incompressible layer.
"""
_gauge_group(::AxisymmetricCase) = nothing
_gauge_group(::TransverseShearCase) = (3, 1)
_gauge_group(::LongitudinalShearCase) = (2, 1)

"""
    _case_remote(case, c, κ₀, μ₀, ε...) -> Vector{Pair}

Amplitudes of the remote uniform strain, as `(group index, degree) => value`.

Each case's remote field is two coefficients at most, which is why a single
homogeneous inclusion is an *exact* reference rather than a converged one. The
derivations are on the theory page; in each, ``\\Phi`` comes out with no ``\\varphi_0`` part
except in case I, and

- case I: ``\\varphi_0 = -\\tfrac{4}{3}\\,c^2\\mu_0\\,\\varepsilon_t\\,P_2(p)P_2(q)``,
  ``\\varphi_3 = \\gamma\\,c\\,P_1(p)P_1(q)``,
  ``\\gamma = -\\mu_0(\\varepsilon_a + 2\\varepsilon_t)/(1 - 2\\nu_0)``;
- case II: the tied pair at degree 1, amplitude ``-A\\,c``;
- case III: ``\\varphi_1`` (or ``\\varphi_2``) ``= \\alpha z`` at degree 1, ``\\varphi_3 = \\alpha x`` (or ``\\alpha y``) at degree 1,
  amplitudes ``\\alpha c`` and ``-\\alpha c``,

with ``A = \\alpha = \\mu_0\\,\\varepsilon/(2\\nu_0 - 1)``. The signs follow from
``\\rho = -c\\,P_1^1(p)P_1^1(q)`` and ``z = c\\,P_1(p)P_1(q)``.
"""
function _case_remote(::AxisymmetricCase, c, κ₀, μ₀, εa, εt)
    ν₀ = TensND.poisson_ratio(κ₀, μ₀)
    γ = -μ₀ * (εa + 2 * εt) / (1 - 2 * ν₀)
    return [(1, 2) => -4 * c^2 * μ₀ * εt / 3, (2, 1) => γ * c]
end

function _case_remote(::TransverseShearCase, c, κ₀, μ₀, ε)
    A = μ₀ * ε / (2 * TensND.poisson_ratio(κ₀, μ₀) - 1)
    return [(3, 1) => -A * c]
end

function _case_remote(::LongitudinalShearCase, c, κ₀, μ₀, ε)
    α = μ₀ * ε / (2 * TensND.poisson_ratio(κ₀, μ₀) - 1)
    return [(2, 1) => α * c, (3, 1) => -α * c]
end

"""
    _group_fields(group, regularity, n, ϕ, p, q, c, μ, ν, ::Type{T}, tables = nothing)

Unit-amplitude displacement and traction of one group, summing its parts. A
part whose order exceeds the degree contributes nothing, ``P_n^m`` vanishing there.
"""
function _group_fields(g::ModeGroup, reg::Symbol, n::Int, ϕ, p, q, c, μ, ν, ::Type{T}, tables = nothing) where {T}
    u = ntuple(_ -> zero(T), 3)
    t = ntuple(_ -> zero(T), 3)
    for (pot, m, trig, w) in g.parts
        n < m && continue
        uu, tt = mode_fields(PNMode(pot, reg, n, m, trig), ϕ, p, q, c, μ, ν, T, tables)
        u = _axpy3(u, w, uu)
        t = _axpy3(t, w, tt)
    end
    return u, t
end

# `a + w b` on 3-tuples, a function of its arguments: as a closure over `u` and
# `t`, which the loop above reassigns, it boxed both.
_axpy3(a::NTuple{3}, w, b::NTuple{3}) = ntuple(k -> a[k] + w * b[k], 3)

"""
    _elastic_block(groups, regularities, q, c, μ, ν, ϕ₀, xg, wg, tdegs, ::Type{T})

One region's contribution to the six conditions at ``q``, projected on `tdegs`.

The conditions are the continuity of ``\\underline{u}`` and of the traction
``\\boldsymbol{\\sigma}\\cdot\\underline{e}_q``, three components each. Displacements carry ``1/\\mu``; tractions do not,
Papkovich–Neuber's stress carrying no ``\\mu`` at all.

The azimuth is evaluated at a single generic `ϕ₀`, and that is exact rather
than a sampling: every field component of a given case carries ONE azimuthal
harmonic, and it is the same on both sides of the interface, so it divides out
of a matching condition. `ϕ₀` only has to avoid the zeros of ``\\sin m\\varphi`` and
``\\cos m\\varphi``.

The **tangential** rows carry a factor ``1 - p^2``, for the reason
[the banding argument](@ref th-spheroid-banding) gives: a bare ``P_n'`` reaches
every lower degree, so a truncated projection of it loses information, while
``(1-p^2)\\,P_n'`` reaches one. The weight is legitimate — ``1-p^2`` is shared geometry
across a confocal interface, and it is the weight for which the ``P_n'`` are
orthogonal. Leaving it out is not a small error: it puts case I out by 10%,
while cases II and III survive because their ``P_n^m`` with ``m \\ge 1`` already carry
``(1-p^2)^{m/2}``.
"""
function _elastic_block(
        groups, regs, q, c, μ, ν, ϕ₀, xg, wg, tdegs, ::Type{T}; interface = PerfectInterface{T}()
    ) where {T}
    cols = [(gi, r, n) for gi in eachindex(groups) for r in regs for n in groups[gi].degrees]
    nt = length(tdegs)
    M = zeros(T, 6 * nt, length(cols))
    maxdeg = maximum(tdegs)
    Pp = [legendre_degrees(:P0, x, 0:maxdeg) for x in xg]
    nmax = maximum(n for (_, _, n) in cols)
    tabs = [_LegendreAt{T}(x, q, nmax) for x in xg]
    for (j, (gi, r, n)) in enumerate(cols)
        for (g, x) in enumerate(xg)
            u, t = _group_fields(groups[gi], r, n, ϕ₀, x, q, c, μ, ν, T, tabs[g])
            u, t = _matched_fields(u, t, interface, groups[gi], r, n, ϕ₀, x, q, c, μ, ν, T)
            # (u_φ, u_p, u_q, σ_φq, σ_pq, σ_qq); the two tangential pairs get
            # the `1 - p²` weight, the normal ones do not.
            pb2 = one(T) - x^2
            vals = (
                pb2 * u[1], pb2 * u[2], u[3],
                pb2 * t[1], pb2 * t[2], t[3],
            )
            for (rr, k) in enumerate(tdegs)
                cc = wg[g] * Pp[g][1][k + 1] * (2k + 1) / 2
                for s in 1:6
                    M[(s - 1) * nt + rr, j] += cc * vals[s]
                end
            end
        end
    end
    return M, cols
end

# Degrees kept per harmonic family by default. Perfect interfaces make the
# matching conditions polynomial identities, exact at any number of degrees for
# a single layer; a spring makes them a truncated projection, which converges
# geometrically: the major asymmetry of the contribution tensor, zero for the
# exact solution, is 3e-4 at 6 degrees and 6e-8 at 16 for an oblate spheroid of
# aspect ratio 1/3.
_default_degrees(s::LayeredSpheroid) = all(i -> i isa PerfectInterface, s.interfaces) ? 6 : 16

# The largest shear modulus of the problem: the scale of its stresses under a
# unit strain.
_stress_scale(s::LayeredSpheroid, C₀) =
    maximum(TensND.primal(last(TensND.k_mu(C))) for C in (C₀, s.moduli...))

# The interfaces across which the displacement is continuous.
const _Bonded = Union{PerfectInterface, MembraneInterface}

# Factor by which the springs of the spheroid magnify the rounding of the
# matching conditions: the largest compliance times the largest shear modulus
# on either side, 1 for perfect interfaces.
_rounding_amplification(s::LayeredSpheroid, C₀) =
    max(1, maximum(_compliance(i) for i in s.interfaces) * _stress_scale(s, C₀))
_compliance(::_Bonded) = 0
_compliance(i::SpringInterface) = TensND.primal(max(i.sn, i.st))

# The displacement and the traction that the inner side of an interface sees,
# from the field (u, t) of its outer side: the same through a perfect
# interface; u − 𝐒·t and t through a spring of compliances
# 𝐒 = sₙ e_q⊗e_q + sₜ (𝟏 − e_q⊗e_q), whose opening is [u] = 𝐒·t, t = σ·e_q
# being continuous; u and t + divˢ σˢ through a membrane (`elastic_membrane.jl`).
# The components are (φ, p, q); the trailing arguments locate the mode, which
# only a membrane needs.
_matched_fields(u, t, ::PerfectInterface, args...) = (u, t)
_matched_fields(u, t, s::SpringInterface, args...) =
    ((u[1] - s.st * t[1], u[2] - s.st * t[2], u[3] - s.sn * t[3]), t)

"""
    _equilibrated_solve(A, b)

Least-squares solve of `A x = b` with `A`'s columns scaled to unit norm first.

**Why the scaling is there.** The columns are amplitudes of Papkovich–Neuber
potentials evaluated at an interface, so a *growing* mode of degree ``n`` scales
like ``q^n`` and a decaying one like ``q^{-n-1}``. As the spheroid approaches a
sphere the focal distance goes to zero and ``q \\to \\infty``, so the column magnitudes
span ``q^{2n+1}``: at ``\\omega = 0.999``, ``q \\approx 22`` and degrees to 9, that is ``10^{25}``, and
the factorization has nothing left to work with. Measured against the
closed-form Eshelby result on a single layer — where the confocal machinery must
reproduce it exactly — the answer was good to `3e-15` at ``|1-\\omega| \\ge 0.3`` and a
*total* loss at `1e-3`, while conduction on the identical chart stayed at
`1e-15`.

**Why scaling is the right remedy.** The degeneracy is in the basis's
normalization, not in the problem: as ``q \\to \\infty`` the spheroidal harmonics tend to
spherical ones, which are perfectly independent. So scaling each column to unit
norm is a **change of unknowns** — exact in exact arithmetic, the solution
unchanged — and it is the one that minimizes the 2-norm condition number over
all diagonal column scalings to within ``\\sqrt{n}`` (van der Sluis).

**Columns only.** Equilibrating rows would reweight the residual of an
overdetermined least squares and so change *which* solution is returned; scaling
columns only reparameterizes the unknowns and cannot.

An element type that is not hard-numeric takes the plain solve: the arithmetic
there is exact, so there is nothing to condition, and a symbolic column norm
would blow up every expression downstream of it. `real(eltype(A))` and not
`eltype(A)`, because an oblate spheroid carries `Complex` entries and is still
numeric.
"""
function _equilibrated_solve(A::AbstractMatrix, b::AbstractVecOrMat)
    is_hard_numeric(real(eltype(A))) || return A \ b
    d = [sqrt(sum(abs2, @view A[:, j])) for j in axes(A, 2)]
    As = similar(A)
    for j in axes(A, 2)
        @views As[:, j] .= A[:, j] ./ d[j]
    end
    return (As \ b) ./ d
end

"""
    _solve_elastic(s, C₀, case, remote; D, ngauss, ϕ₀) -> NamedTuple

Assemble and solve one elementary problem on the whole stack.

Returns `(; amplitudes, groups, residual)`, where `amplitudes[ℓ]` are the
unknowns of region ``\\ell`` (`1:N` the layers, `N+1` the matrix) in the order
`_elastic_block` lists its columns.

Like the case-I solver, the system is over-determined and solved in least
squares: the extra rows are redundant rather than conflicting, and `residual`
says so — it comes out at machine precision for a single inclusion, where the
series collapses to two coefficients and the answer is exact.
"""
function _solve_elastic(
        s::LayeredSpheroid{T, N, Q}, C₀, case::ElasticCase, remote;
        D::Int = _default_degrees(s), ngauss::Int = 0, ϕ₀ = 0.37,
    ) where {T, N, Q}
    for ℓ in 1:N
        layer_interface(s, ℓ) isa Union{PerfectInterface, SpringInterface, MembraneInterface} || throw(
            ArgumentError(
                "elastic confocal spheroid: the interfaces are perfect, springs " *
                    "(SpringInterface) or membranes (MembraneInterface); got " *
                    "$(nameof(typeof(layer_interface(s, ℓ)))) " *
                    "at the interface $(ℓ)"
            )
        )
    end

    κμ = ntuple(k -> TensND.k_mu(layer_modulus(s, k)), Val(N))
    κ₀, μ₀ = TensND.k_mu(C₀)
    # `Q` itself, not `real(Q)`: an oblate spheroid carries `q = iτ` and
    # `c = -i c̄`, and the whole solve goes through in `Complex` arithmetic — the
    # same substitution the conduction side uses. Discarding the imaginary part
    # is what made oblate unsupported.
    Tp = promote_type(
        T, Q, typeof(κ₀), typeof(μ₀), typeof(ϕ₀),
        ntuple(k -> typeof(κμ[k][1]), N)..., ntuple(k -> typeof(κμ[k][2]), N)...,
        interfaces_eltype(s.interfaces), typeof(last(first(remote)))
    )

    groups = _case_groups(case, D)
    # Both parities have to be tested: the normal conditions project onto the
    # even degrees and the tangential ones onto the odd, so a set covering only
    # `D` degrees supplies half the equations the unknowns need.
    tdegs = collect(0:(2D + 1))
    n_gauss = ngauss > 0 ? ngauss : 6D + 12
    xg, wg = QuadGK.gauss(_quad_eltype(Tp), n_gauss)
    c = s.c
    qs = s.q

    regs = _regions(N)
    cols, offs = _region_columns(groups, regs)
    nrow = 6 * length(tdegs) * N
    A = zeros(Tp, nrow, offs[end])
    rhs = zeros(Tp, nrow)

    for ℓ in 1:N
        nt = 6 * length(tdegs)
        rows = (nt * (ℓ - 1) + 1):(nt * ℓ)
        κi, μi = κμ[ℓ]
        κo, μo = ℓ < N ? κμ[ℓ + 1] : (κ₀, μ₀)
        νi, νo = TensND.poisson_ratio(κi, μi), TensND.poisson_ratio(κo, μo)
        intf = layer_interface(s, ℓ)
        Mi, _ = _elastic_block(groups, regs[ℓ], qs[ℓ], c, μi, νi, ϕ₀, xg, wg, tdegs, Tp)
        Mo, _ = _elastic_block(groups, regs[ℓ + 1], qs[ℓ], c, μo, νo, ϕ₀, xg, wg, tdegs, Tp; interface = intf)
        A[rows, (offs[ℓ] + 1):offs[ℓ + 1]] .= Mi
        A[rows, (offs[ℓ + 1] + 1):offs[ℓ + 2]] .= -Mo
        if ℓ == N
            for ((gi, n), amp) in remote
                Mr, _ = _elastic_block(
                    [groups[gi]], (:regular,), qs[ℓ], c, μo, νo, ϕ₀, xg, wg, tdegs, Tp; interface = intf
                )
                rhs[rows] .+= amp * Mr[:, findfirst(==(n), groups[gi].degrees)]
            end
        end
    end

    # Drop the identically zero columns before solving. There is at least one:
    # the REGULAR degree-0 mode of `φ₀` is a constant potential, so it moves
    # nothing and its column is exactly zero. `Float64` QR tolerated that; with
    # a `ForwardDiff.Dual` element type it raised `SingularException`. Filtering
    # is both the fix and better conditioning, and it catches any other null
    # direction a future case might introduce.
    # The field-free combination of `_gauge_group` is removed too, in every
    # region that has regular modes (all but the matrix).
    keep = _kept_columns(case, groups, regs, offs, N, A)
    # The column scaling lives in `_equilibrated_solve`, whose docstring says
    # why it is a change of unknowns and not a tolerance.
    solk = _equilibrated_solve(A[:, keep], rhs)
    sol = zeros(Tp, size(A, 2))
    sol[keep] .= solk
    nr = sqrt(sum(abs2, rhs))
    residual = sqrt(sum(abs2, A * sol - rhs)) / (nr > 0 ? nr : one(nr))
    amplitudes = [[(col, sol[offs[ℓ] + i]) for (i, col) in enumerate(cols[ℓ])] for ℓ in 1:(N + 1)]
    return (; amplitudes, groups, residual)
end

# The regularities of the regions `1:N+1`: the core regular, each shell both,
# the matrix irregular (its regular part is the remote field).
_regions(N::Int) = [ℓ == 1 ? (:regular,) : ℓ ≤ N ? (:regular, :irregular) : (:irregular,) for ℓ in 1:(N + 1)]

# The columns `(gi, r, n)` of each region, in the order `_elastic_block` lists
# them, and the offsets of the regions in the global system.
function _region_columns(groups, regs)
    cols = [[(gi, r, n) for gi in eachindex(groups) for r in reg for n in groups[gi].degrees] for reg in regs]
    return cols, cumsum(vcat(0, length.(cols)))
end

# The columns the solve keeps: the identically zero ones of `A` and the
# field-free gauge combination are dropped, for the reasons given where the
# elastic system is solved.
function _kept_columns(case, groups, regs, offs, N, A)
    gauge = _gauge_columns(_gauge_group(case), groups, regs, offs, N)
    return [j for j in axes(A, 2) if !(j in gauge) && any(!iszero, @view A[:, j])]
end

# The global indices of the gauge column in regions `1:N`, each listing its
# columns `(gi, r, n)` in the order `_elastic_block` does.
_gauge_columns(::Nothing, groups, regs, offs, N) = Int[]
function _gauge_columns((g, n)::Tuple{Int, Int}, groups, regs, offs, N)
    return [
        offs[ℓ] + i for ℓ in 1:N for (i, col) in enumerate(
                (gi, r, k) for gi in eachindex(groups) for r in regs[ℓ] for k in groups[gi].degrees
            ) if col == (g, :regular, n)
    ]
end

"""
    _surface_moment(groups, amps, q, c, μ, ν, ::Type{T}; np, nϕ) -> 3×3

The unnormalized surface moment on one confocal surface,

```math
\\oint_{q}\\underline u\\stackrel{s}{\\otimes}\\underline e_q\\,\\mathrm dS,
\\qquad \\mathrm dS = c^2\\,\\bar q\\,w\\,\\mathrm dp\\,\\mathrm d\\varphi .
```

Averages are built from these by `_avg_strain`; nothing here is divided
by a volume, so the same routine serves a shell and the whole inclusion.
"""
function _surface_moment(
        groups, amps, q, c, μ, ν, ::Type{T}; np::Int = 40, nϕ::Int = 48
    ) where {T}
    xg, wg = QuadGK.gauss(_quad_eltype(T), np)
    E = zero(SMatrix{3, 3, T})
    qb = sqrt(q^2 - one(q))
    dϕ = 2 * T(π) / nϕ
    nmax = maximum(n for ((_, _, n), _) in amps)
    for (ip, x) in enumerate(xg)
        w = sqrt(q^2 - x^2)
        wp = c^2 * qb * w * wg[ip] * dϕ
        tabs = _LegendreAt{T}(x, q, nmax)   # shared by the whole ring
        for k in 0:(nϕ - 1)
            ϕ = 2 * T(π) * k / nϕ
            # `R` takes chart components to Cartesian ones; its last column is `e_q`.
            e = _cartesian_in_chart(ϕ, x, q, T)
            R = transpose(SMatrix{3, 3, T}(e[1]..., e[2]..., e[3]...))
            uc = sum(
                amp * SVector(_group_fields(groups[gi], r, n, ϕ, x, q, c, μ, ν, T, tabs)[1])
                    for ((gi, r, n), amp) in amps;
                init = zero(SVector{3, T})
            )
            U, eq = R * uc, R[:, 3]
            E += wp * (U * transpose(eq) + eq * transpose(U)) / 2
        end
    end
    return E
end

"""
Confocal volume up to ``q``: ``\\tfrac{4\\pi}{3}\\,c^3\\,q(q^2-1)``, and 0 at ``q = 1``.

Real and nonnegative as it stands, for a prolate spheroid and for an oblate one
(``q = \\mathrm{i}\\tau``, ``c = -\\mathrm{i}\\,\\bar c``: ``c^3 q (q^2-1) = \\bar c^3 \\tau(\\tau^2+1)``), so it is
taken by `real`, not `abs`: the modulus of a complex zero has no derivative, and
gave `NaN` partials to every oblate concentration differentiated by duals.
"""
@inline _confocal_volume(q, c) = real(4 * c^3 * q * (q^2 - one(q)) * π / 3)

"""
    _avg_strain(groups, amps, q_out, q_in, c, μ, ν, ::Type{T}; kw...) -> 3×3

Volume-averaged strain over one confocal shell ``q_{\\mathrm{in}} < q \\le q_{\\mathrm{out}}``, as the
difference of two surface moments,

```math
\\langle\\boldsymbol\\varepsilon\\rangle_k \\, V_k
   = \\oint_{q=q_{\\mathrm{out}}} \\underline u\\stackrel{s}{\\otimes}\\underline e_q\\,\\mathrm dS
   - \\oint_{q=q_{\\mathrm{in}}}  \\underline u\\stackrel{s}{\\otimes}\\underline e_q\\,\\mathrm dS .
```

Pass `q_in = 1` for the core: the confocal surface degenerates to the focal
segment there and ``\\mathrm{d}S = c^2\\,\\bar q\\,w\\,\\mathrm{d}p\\,\\mathrm{d}\\varphi`` vanishes with
``\\bar q``, so the term drops out on its own.

For the **whole** inclusion take `q_in = 1` and the outermost layer's
amplitudes: the inner boundaries cancel in pairs, or leave the openings of their
springs, and only the outer surface survives, whatever ``N`` is
(`_whole_strain` reads the matrix side when the outer interface is a spring).
"""
function _avg_strain(
        groups, amps, q_out, q_in, c, μ, ν, ::Type{T}; kw...
    ) where {T}
    E = _surface_moment(groups, amps, q_out, c, μ, ν, T; kw...)
    return _shell_average(E, groups, amps, q_out, q_in, c, μ, ν, T; kw...)
end

# The average over the shell from the moment `E` of its outer surface.
function _shell_average(E, groups, amps, q_out, q_in, c, μ, ν, ::Type{T}; kw...) where {T}
    # `abs`, not `>`: the degenerate inner limit is `q = 1` for a prolate
    # spheroid and `q = 0` for an oblate one (`q = iτ` with `τ → 0`), and
    # `dS ∝ q̄ = √(q²-1)` vanishes at both.
    if abs(_confocal_volume(q_in, c)) > eps(float(real(T)))
        E = E .- _surface_moment(groups, amps, q_in, c, μ, ν, T; kw...)
    end
    return E ./ (_confocal_volume(q_out, c) - _confocal_volume(q_in, c))
end

# Average strain of the whole particle, its interfaces opened: by the
# divergence theorem, the moment of the displacement on the side of the matrix
# of the outer surface. Through a bonded outer interface that is the moment
# of the outer layer, whose inner boundaries hold the openings of the springs
# within; through a spring, the matrix side differs, and its field is the
# decaying modes plus the remote ones.
_whole_strain(::_Bonded, r, remote, s, μN, νN, μ₀, ν₀, ::Type{T}) where {T} =
    _avg_strain(r.groups, r.amplitudes[end - 1], s.q[end], one(s.q[end]), s.c, μN, νN, T)
function _whole_strain(::SpringInterface, r, remote, s, μN, νN, μ₀, ν₀, ::Type{T}) where {T}
    outside = vcat(r.amplitudes[end], [((gi, :regular, n), amp) for ((gi, n), amp) in remote])
    return _avg_strain(r.groups, outside, s.q[end], one(s.q[end]), s.c, μ₀, ν₀, T)
end

# The same, the moment `E` of the outer layer on the outer surface being known:
# through a perfect interface it is the only integral the average needs.
_whole_strain(::_Bonded, E, r, remote, s, μN, νN, μ₀, ν₀, ::Type{T}) where {T} =
    _shell_average(E, r.groups, r.amplitudes[end - 1], s.q[end], one(s.q[end]), s.c, μN, νN, T)
_whole_strain(itf::SpringInterface, E, r, remote, s, μN, νN, μ₀, ν₀, ::Type{T}) where {T} =
    _whole_strain(itf, r, remote, s, μN, νN, μ₀, ν₀, T)

"""
    _realify(M, ::Type{T}; scale) -> Matrix

Drop a numerically zero imaginary part, or refuse.

An oblate spheroid is solved through the complex substitution ``q = \\mathrm{i}\\tau``,
``c = -\\mathrm{i}\\,\\bar c``, so every intermediate is `Complex` while the answer is real. The
imaginary part comes out at `1e-16` relative; anything larger means the
substitution has been misapplied somewhere, and returning half an answer would
be worse than stopping. `scale` is the real scale the rounding is measured
against, that of `M` by default, and `amplification` the factor by which the
matching conditions magnify the rounding: a spring of compliance ``s`` enters
them as ``s\\,\\underline{t}``, so its rounding is ``s\\,\\mu`` times that of a perfect
interface (`_rounding_amplification`).
"""
function _realify(M::AbstractMatrix{<:Complex}, ::Type{T}; scale = maximum(abs ∘ real, M), amplification = 1) where {T}
    tol = 1000 * eps(real(float(T))) * max(scale, one(scale)) * amplification
    maximum(abs ∘ imag, M) ≤ tol || throw(
        ArgumentError(
            "elastic confocal spheroid: the oblate substitution left an " *
                "imaginary part of $(maximum(abs ∘ imag, M)) against a real scale " *
                "of $scale — that is a bug, not a tolerance to widen"
        )
    )
    return real.(M)
end
_realify(M::AbstractMatrix, ::Type; scale = nothing, amplification = 1) = M

"""
    _basis_loadings(::Type{T}) -> Vector{Tuple{case, args, E}}

The six independent remote strains that fill the concentration tensor, each
with the elementary problem that solves it and the strain tensor it is:

| loading | case | remote strain |
|:--|:--|:--|
| 1 | `AxisymmetricCase`, `(1,0)` | ``\\underline{e}_3\\otimes\\underline{e}_3`` |
| 2 | `AxisymmetricCase`, `(0,1)` | ``\\boldsymbol{1} - \\underline{e}_3\\otimes\\underline{e}_3`` |
| 3 | `TransverseShearCase(:sin)` | ``\\underline{e}_1\\otimes\\underline{e}_2 + \\underline{e}_2\\otimes\\underline{e}_1`` |
| 4 | `TransverseShearCase(:cos)` | ``\\underline{e}_1\\otimes\\underline{e}_1 - \\underline{e}_2\\otimes\\underline{e}_2`` |
| 5 | `LongitudinalShearCase(:cos)` | ``\\underline{e}_1\\otimes\\underline{e}_3 + \\underline{e}_3\\otimes\\underline{e}_1`` |
| 6 | `LongitudinalShearCase(:sin)` | ``\\underline{e}_2\\otimes\\underline{e}_3 + \\underline{e}_3\\otimes\\underline{e}_2`` |

Loadings 3–4 and 5–6 are the same problem rotated about the axis, so their
responses must match up to that rotation — which is a check the assembly gets
at no extra cost.
"""
function _basis_loadings(::Type{T}) where {T}
    sym(f) = TensND.Tens(TensND.SymmetricTensor{2, 3}((i, j) -> T(f(i, j))))
    return [
        (AxisymmetricCase(), (one(T), zero(T)), sym((i, j) -> i == j == 3 ? 1 : 0)),
        (AxisymmetricCase(), (zero(T), one(T)), sym((i, j) -> i == j && i != 3 ? 1 : 0)),
        (TransverseShearCase(:sin), (one(T),), sym((i, j) -> (i, j) in ((1, 2), (2, 1)) ? 1 : 0)),
        (TransverseShearCase(:cos), (one(T),), sym((i, j) -> i == j == 1 ? 1 : (i == j == 2 ? -1 : 0))),
        (LongitudinalShearCase(:cos), (one(T),), sym((i, j) -> (i, j) in ((1, 3), (3, 1)) ? 1 : 0)),
        (LongitudinalShearCase(:sin), (one(T),), sym((i, j) -> (i, j) in ((2, 3), (3, 2)) ? 1 : 0)),
    ]
end

"""
    spheroid_strain_concentration(s::LayeredSpheroid, C₀; D, kw...) -> (; A, residuals)

Volume-averaged strain concentration tensor ``\\mathbb{A}`` of an elastic `n`-layer
confocal spheroid in an infinite isotropic matrix `C₀`, defined by
``\\langle\\boldsymbol{\\varepsilon}\\rangle = \\mathbb{A}:\\boldsymbol{E}`` over the whole composite inclusion.

This is what a mean-field scheme consumes. It is assembled from **six** solves,
one per independent remote strain — `_basis_loadings` lists them — each
averaged by the surface integral of `_avg_strain`. The result is
returned as a general fourth-order tensor rather than a `TensTI{4}`: it *is*
transversely isotropic about the spheroid's axis, but the tests check that
rather than the type asserting it, and ``\\mathbb{A}`` has no major symmetry to exploit.

Returns `(; A, residuals)`, `residuals` being the six least-squares residuals —
diagnostics, machine-precision for a single inclusion.

!!! note "The axis"
    ``\\mathbb{A}`` comes out in the global frame, so a spheroid whose `axis` is not ``\\underline{e}_3``
    is not yet handled here: the elementary problems are written about ``\\underline{e}_3``.
    Build the spheroid with the default axis and rotate the result.
"""
function spheroid_strain_concentration(
        s::LayeredSpheroid{T, N, Q}, C₀; D::Int = _default_degrees(s), kw...
    ) where {T, N, Q}
    isapprox(s.axis[3], one(T); atol = sqrt(eps(float(real(T))))) || throw(
        ArgumentError(
            "spheroid_strain_concentration: the elementary problems are written " *
                "about ê₃; got axis = $(s.axis). Build with the default axis and " *
                "rotate the result."
        )
    )
    κ₀, μ₀ = TensND.k_mu(C₀)
    κμ = ntuple(k -> TensND.k_mu(layer_modulus(s, k)), Val(N))
    # The LAYER moduli belong in this promotion, and leaving them out is the
    # same defect v0.10.1 fixed on the conduction side: a single `Dual` layer
    # among `Float64` ones then meets a `Float64` buffer and throws.
    Tp = promote_type(
        T, Q, typeof(κ₀), typeof(μ₀),
        ntuple(k -> typeof(κμ[k][1]), N)..., ntuple(k -> typeof(κμ[k][2]), N)...,
        interfaces_eltype(s.interfaces)
    )
    c = s.c
    q_N = s.q[N]
    κN, μN = κμ[N]
    νN = TensND.poisson_ratio(κN, μN)

    loads = _basis_loadings(Tp)
    Xc = Matrix{Tp}(undef, 6, 6)
    Yc = Matrix{Tp}(undef, 6, 6)
    resids = Vector{Tp}(undef, 6)
    for (k, (case, args, E)) in enumerate(loads)
        remote = _case_remote(case, c, κ₀, μ₀, args...)
        r = _solve_elastic(s, C₀, case, remote; D, kw...)
        εav = _whole_strain(layer_interface(s, N), r, remote, s, μN, νN, μ₀, TensND.poisson_ratio(κ₀, μ₀), Tp)
        Xc[:, k] .= mandel(E)
        Yc[:, k] .= mandel(TensND.Tens(TensND.SymmetricTensor{2, 3}((i, j) -> εav[i, j])))
        resids[k] = r.residual
    end
    amplification = _rounding_amplification(s, C₀)
    return (; A = from_mandel(_realify(Yc * inv(Xc), Tp; amplification)), residuals = real.(resids))
end

"""
    spheroid_layer_strain_concentration(s, C₀; D, kw...) -> (; A, layers, residuals)

Per-layer strain concentration tensors of an elastic confocal spheroid, plus
their volume-weighted sum.

`layers[k]` is ``\\mathbb{A}_k`` with ``\\langle\\boldsymbol{\\varepsilon}\\rangle_k = \\mathbb{A}_k:\\boldsymbol{E}`` averaged over layer ``k`` alone, and
`A` is ``\\sum_k f_k\\,\\mathbb{A}_k``. The two are computed independently — the layers from
differences of surface moments on their own boundaries, `A` from a single
moment on the outer one — so their agreement is a check rather than a
restatement.

Per-layer averages are what a **stiffness contribution tensor** needs:
``\\mathbb{N} = \\sum_k f_k\\,(\\mathbb{C}_k - \\mathbb{C}_0):\\mathbb{A}_k`` cannot be recovered from the total alone,
the layers having different moduli.
"""
function spheroid_layer_strain_concentration(
        s::LayeredSpheroid{T, N, Q}, C₀; D::Int = _default_degrees(s), kw...
    ) where {T, N, Q}
    isapprox(s.axis[3], one(T); atol = sqrt(eps(float(real(T))))) || throw(
        ArgumentError(
            "spheroid_layer_strain_concentration: the elementary problems are " *
                "written about ê₃; got axis = $(s.axis)."
        )
    )
    κ₀, μ₀ = TensND.k_mu(C₀)
    κμ = ntuple(k -> TensND.k_mu(layer_modulus(s, k)), Val(N))
    Tp = promote_type(
        T, Q, typeof(κ₀), typeof(μ₀),
        ntuple(k -> typeof(κμ[k][1]), N)..., ntuple(k -> typeof(κμ[k][2]), N)...,
        interfaces_eltype(s.interfaces)
    )
    c = s.c
    qs = s.q

    loads = _basis_loadings(Tp)
    Xc = Matrix{Tp}(undef, 6, 6)
    Yl = [Matrix{Tp}(undef, 6, 6) for _ in 1:N]
    Yt = Matrix{Tp}(undef, 6, 6)
    Ys = zeros(Tp, 6, 6)
    V = _confocal_volume(qs[N], c)
    resids = Vector{Tp}(undef, 6)

    for (kk, (case, args, E)) in enumerate(loads)
        remote = _case_remote(case, c, κ₀, μ₀, args...)
        r = _solve_elastic(s, C₀, case, remote; D, kw...)
        Xc[:, kk] .= mandel(E)
        E_out = zero(SMatrix{3, 3, Tp})
        for ℓ in 1:N
            κℓ, μℓ = κμ[ℓ]
            νℓ = TensND.poisson_ratio(κℓ, μℓ)
            q_in = ℓ == 1 ? one(qs[1]) : qs[ℓ - 1]
            E_out = _surface_moment(r.groups, r.amplitudes[ℓ], qs[ℓ], c, μℓ, νℓ, Tp)
            εk = _shell_average(E_out, r.groups, r.amplitudes[ℓ], qs[ℓ], q_in, c, μℓ, νℓ, Tp)
            Yl[ℓ][:, kk] .= mandel(TensND.Tens(TensND.SymmetricTensor{2, 3}((i, j) -> εk[i, j])))
            τ = _surface_stress_moment(r.groups, r.amplitudes[ℓ], qs[ℓ], c, μℓ, νℓ, layer_interface(s, ℓ), Tp) / V
            Ys[:, kk] .+= mandel(TensND.Tens(TensND.SymmetricTensor{2, 3}((i, j) -> τ[i, j])))
        end
        # The moment of the outer layer on the outer surface, just computed,
        # is that of the whole particle.
        κN, μN = κμ[N]
        εt = _whole_strain(
            layer_interface(s, N), E_out, r, remote, s, μN, TensND.poisson_ratio(κN, μN), μ₀, TensND.poisson_ratio(κ₀, μ₀), Tp
        )
        Yt[:, kk] .= mandel(TensND.Tens(TensND.SymmetricTensor{2, 3}((i, j) -> εt[i, j])))
        resids[kk] = r.residual
    end

    iX = inv(Xc)
    # The rounding of a layer is that of the whole problem: a layer whose strain
    # is far below the remote one (a spheroid held by a soft spring) is judged
    # against the scale of the total, not its own.
    At = Yt * iX
    scale = maximum(abs ∘ real, At)
    amplification = _rounding_amplification(s, C₀)
    return (;
        A = from_mandel(_realify(At, Tp; amplification)),
        layers = ntuple(ℓ -> from_mandel(_realify(Yl[ℓ] * iX, Tp; scale, amplification)), Val(N)),
        surface = from_mandel(_realify(Ys * iX, Tp; scale = scale * _stress_scale(s, C₀), amplification)),
        residuals = real.(resids),
    )
end

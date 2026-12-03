# ═════════════════════════════════════════════════════════════════════════════
#  Complete integrals via AGM (Abramowitz & Stegun 17.6, NIST DLMF 19.8)
# ═════════════════════════════════════════════════════════════════════════════

function _ell_K_agm(m::T) where {T <: Number}
    a = one(T)
    b = sqrt(one(T) - m)
    tol = _agm_tol(T)
    left = _agm_extra_steps(T)
    for _ in 1:60
        a_new = (a + b) / 2
        b_new = sqrt(a * b)
        a, b = a_new, b_new
        (left = _agm_steps_left(T, a, b, tol, left)) < 0 && break
    end
    return T(π) / (2 * a)
end

function _ell_E_agm(m::T) where {T <: Number}
    a = one(T)
    b = sqrt(one(T) - m)
    # (1/2) · 2⁰ · c₀², with c₀² = m itself: the square of √m has no
    # derivative at m = 0.
    s = m / 2
    p = one(T)                               # running 2ⁿ
    tol = _agm_tol(T)
    left = _agm_extra_steps(T)
    for _ in 1:60
        a_new = (a + b) / 2
        b_new = sqrt(a * b)
        c_new = (a - b) / 2
        p *= 2
        s += p * c_new^2 / 2
        a, b = a_new, b_new
        (left = _agm_steps_left(T, a, b, tol, left)) < 0 && break
    end
    K_val = T(π) / (2 * a)
    return K_val * (one(T) - s)
end

# ─── Steps owed after the value has converged ────────────────────────────────
#
# The stopping test reads the value. With cₙ₊₁ = cₙ²/(4aₙ₊₁), a derivative of
# order k of cₙ₊₁ is a sum of products of derivatives of cₙ whose orders add up
# to k: each further step brings one more order of derivative to the precision
# of the value (at m = 0, c₁ vanishes while c₁′ = 1/4). One step is therefore
# run per level of nested dual.
_agm_extra_steps(::Type{<:Number}) = 0
_agm_extra_steps(::Type{<:ForwardDiff.Dual{<:Any, V}}) where {V} = 1 + _agm_extra_steps(V)

"""
    _agm_steps_left(::Type{T}, a, b, tol, left) -> Int

The number of steps still owed after this one, given `left` before it; negative
when the iteration stops (the value has converged and the steps of
`_agm_extra_steps(T)` have run).
"""
_agm_steps_left(::Type{T}, a, b, tol, left) where {T <: Number} = _agm_converged(T, a, b, tol) ? left - 1 : left

# ─── Which scalar types can be *compared* ────────────────────────────────────
#
# `is_hard_numeric` used to be defined here. It is a predicate on scalar TYPES
# with nothing elliptic about it, and TensND — which owns `ApproxType`, its
# tolerance-side companion — is its natural home, so it now lives in
# `TensND/src/array_utils.jl` and is re-exported by this module for the eight
# sub-modules that reach it through `using ..Elliptic`.
#
# Known consumers: `_agm_converged` below, the stopping tests of `ell_RF` and
# `ell_RD`, `Core._sort_axes_and_basis`, `Core._classify_shape_2d/3d`,
# `Core._one_semi_axis` (Newton potentials), the `Ellipsoid` constructors,
# `Cracks._classify_crack`,
# `Cracks._elliptic_CS`,
# `Laminates.add_layer!` / `validate_laminate`, `Schemes.validate_rve`,
# `Viscoelasticity._checkable`.

# ─── Tolerances — tuned per scalar type ──────────────────────────────────────

# A tolerance at the working precision where comparisons return a `Bool`; none
# for a complex or a symbolic scalar, which runs the fixed 60 iterations.
_agm_tol(::Type{T}) where {T <: AbstractFloat} = 10 * eps(T)
_agm_tol(::Type{<:ForwardDiff.Dual{<:Any, V}}) where {V} = _agm_tol(V)   # precision of the value
_agm_tol(::Type{T}) where {T <: Number} = is_hard_numeric(T) ? _agm_tol(float(T)) : 0.0

"""
    _agm_converged(::Type{T}, a, b, tol) -> Bool

Whether the AGM iteration has converged. Always returns a *hard* `Bool`, so it
can drive `&&`.

`T <: Real` is **not** a sufficient test for "this scalar compares to a
tolerance": `Symbolics.Num <: Real`, yet `<` on a `Num` yields a symbolic
inequality rather than a `Bool`, and using it in a boolean context throws. (The
same wrong predicate once made `Cracks._elliptic_CS` return `NaN` on a symbolic
penny and `Cracks._ti_aligned` throw on a symbolic TI reference.)
`TensND.is_hard_numeric` (documented in TensND) is the predicate: a `ForwardDiff.Dual` compares, a
`Num`, a `SymPyPythonCall.Sym` or a complex number does not, and never signals
convergence: it runs the fixed 60 iterations.
"""
function _agm_converged(::Type{T}, a, b, tol) where {T <: Number}
    is_hard_numeric(T) || return false
    denom = abs(a)
    return iszero(denom) ? abs(a - b) < tol : abs(a - b) < tol * denom
end

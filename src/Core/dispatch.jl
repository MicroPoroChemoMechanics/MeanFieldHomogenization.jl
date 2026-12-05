# =============================================================================
#  dispatch.jl
#
#  Centralized `_resolve_algo(Val(method), incl, C₀)` dispatch — single
#  place where the symbol `:auto` / `:residues` / `:decuhr` is translated
#  into an [`AbstractAlgorithm`](@ref) instance, taking into account the
#  material symmetry class (TensND type of `C₀`) *and* the inclusion
#  class (`AbstractEllipsoidalInclusion` vs `AbstractCrack`).
#
#  Rules
#  -----
#  - Isotropic matrix (`TensISO`) of any order, any dimension  → Analytical
#  - 2D stiffness / conductivity (any inclusion)               → Analytical
#  - 3D conductivity (2nd-order tensor)                        → Analytical
#  - 3D anisotropic elasticity (4th-order `AbstractTens{4,3}`) :
#      * `AbstractEllipsoidalInclusion`, `:auto`  → NestedQuadGK
#      * `AbstractEllipsoidalInclusion`, `:residues` → Residue (explicit only)
#      * `AbstractEllipsoidalInclusion`, `:decuhr` / `:nestedquadgk` → as named
#      * `AbstractCrack`, TI + aligned with n̂     → Analytical
#      * `AbstractCrack`, `:auto`                 → same cubature rule as above
#      * `AbstractCrack`, `:residues`             → Residue (explicit only)
#
#  The rules that depend on the *inclusion* class are injected at the end
#  of the file so that they can refer to the abstract types defined in
#  `abstractions.jl` without introducing cycles.
#
#  Every dispatch method lists BOTH the inclusion and the TensND type as
#  method parameters.  Matching all three axes (method symbol × inclusion
#  class × material symmetry) in a single signature avoids the
#  classical "diamond" ambiguity between the inclusion-refined and the
#  symmetry-refined specializations.
# =============================================================================

# ─── The symbols of the `method` keyword ─────────────────────────────────────

# What a Hill or crack kernel understands. Where the closed form is the only
# algorithm (isotropic reference, plane elasticity, conduction) each of them
# selects it; any other symbol is a mistake, refused by name.
const _KERNEL_METHODS = (:auto, :analytical, :residues, :decuhr, :nestedquadgk)

_closed_form(::Val{M}) where {M} = M in _KERNEL_METHODS ? Analytical() : _unknown_method(M, _KERNEL_METHODS)

_unknown_method(M::Symbol, known) = throw(
    ArgumentError("unknown method :$M; expected one of " * join((":" * String(k) for k in known), ", "))
)

# ─── TensISO (any kind) → Analytical — most specific on symmetry ───────────

_resolve_algo(m::Val, ::AbstractInclusion, ::TensND.TensISO) = _closed_form(m)
_resolve_algo(::Val{:auto}, ::AbstractInclusion, ::TensND.TensISO) = Analytical()
_resolve_algo(::Val{:residues}, ::AbstractInclusion, ::TensND.TensISO) = Analytical()
_resolve_algo(::Val{:decuhr}, ::AbstractInclusion, ::TensND.TensISO) = Analytical()
_resolve_algo(::Val{:nestedquadgk}, ::AbstractInclusion, ::TensND.TensISO) = Analytical()

# Specific inclusion + TensISO — keep the same rule (needed to avoid
# ambiguity with the inclusion-refined 3D-aniso methods below).
_resolve_algo(m::Val, ::AbstractEllipsoidalInclusion, ::TensND.TensISO) = _closed_form(m)
_resolve_algo(::Val{:auto}, ::AbstractEllipsoidalInclusion, ::TensND.TensISO) = Analytical()
_resolve_algo(::Val{:residues}, ::AbstractEllipsoidalInclusion, ::TensND.TensISO) = Analytical()
_resolve_algo(::Val{:decuhr}, ::AbstractEllipsoidalInclusion, ::TensND.TensISO) = Analytical()
_resolve_algo(::Val{:nestedquadgk}, ::AbstractEllipsoidalInclusion, ::TensND.TensISO) = Analytical()

_resolve_algo(m::Val, ::AbstractCrack, ::TensND.TensISO) = _closed_form(m)
_resolve_algo(::Val{:auto}, ::AbstractCrack, ::TensND.TensISO) = Analytical()
_resolve_algo(::Val{:residues}, ::AbstractCrack, ::TensND.TensISO) = Analytical()
_resolve_algo(::Val{:decuhr}, ::AbstractCrack, ::TensND.TensISO) = Analytical()
_resolve_algo(::Val{:nestedquadgk}, ::AbstractCrack, ::TensND.TensISO) = Analytical()

# ─── 2D elasticity → Analytical ──────────────────────────────────────────────

_resolve_algo(m::Val, ::AbstractInclusion, ::TensND.AbstractTens{4, 2}) = _closed_form(m)
_resolve_algo(m::Val, ::AbstractEllipsoidalInclusion, ::TensND.AbstractTens{4, 2}) = _closed_form(m)

# ─── Conductivity (2nd-order) → Analytical ───────────────────────────────────

_resolve_algo(m::Val, ::AbstractInclusion, ::TensND.AbstractTens{2, 3}) = _closed_form(m)
_resolve_algo(m::Val, ::AbstractEllipsoidalInclusion, ::TensND.AbstractTens{2, 3}) = _closed_form(m)
_resolve_algo(m::Val, ::AbstractInclusion, ::TensND.AbstractTens{2, 2}) = _closed_form(m)
_resolve_algo(m::Val, ::AbstractEllipsoidalInclusion, ::TensND.AbstractTens{2, 2}) = _closed_form(m)

# ─── 3D anisotropic elasticity ───────────────────────────────────────────────

# `:auto` picks a CUBATURE, never the residue algorithm — the same choice
# ECHOES makes with its `NUMINT` default. The residue algorithm is available
# on an explicit `method = :residues`.
#
# Between the two cubatures, `NestedQuadGK` is the default. On every case
# measured it is both the faster and the more accurate: against closed forms,
# and against tight references checked by a second algorithm, it is within
# ~1e-13 where `DECUHR` is within 1e-11 to 1e-8, at three to seven times less
# cost (docs/src/developer/benchmarks.md). It is type-generic, which is what
# makes AD through a self-consistent iteration with a generically-anisotropic
# running estimate possible, and it needs no weak dependency, so the default
# does not change with what the session has loaded. `DECUHR` remains available
# as `method = :decuhr`.
_aniso_default_algo(::TensND.AbstractTens) = NestedQuadGK()

# Ellipsoidal inclusions — 3D anisotropic default (see `_aniso_default_algo`)
_resolve_algo(::Val{:auto}, ::AbstractEllipsoidalInclusion, C₀::TensND.AbstractTens{4, 3}) = _aniso_default_algo(C₀)
_resolve_algo(::Val{:residues}, ::AbstractEllipsoidalInclusion, ::TensND.AbstractTens{4, 3}) = Residue()
_resolve_algo(::Val{:decuhr}, ::AbstractEllipsoidalInclusion, ::TensND.AbstractTens{4, 3}) = DECUHR()
_resolve_algo(::Val{:nestedquadgk}, ::AbstractEllipsoidalInclusion, ::TensND.AbstractTens{4, 3}) = NestedQuadGK()

# ─── Cylinder dispatch — anisotropic elasticity (3D) routes to the dedicated
# 1D transverse-plane quadrature.  The residue algorithm is not applicable
# to a cylinder (acoustic polynomial degenerates), so `:residues` silently
# falls back to `CylinderQuadrature`.  The rules are injected by the
# Elasticity sub-module (see `Elasticity.jl`) to avoid a Core→Elasticity
# dependency — this file only declares the infrastructure.

# Generic inclusion fallback (also used by `AbstractCrack` before the
# TI-aligned refinement injected from the `Cracks` sub-module).
_resolve_algo(::Val{:auto}, ::AbstractInclusion, C₀::TensND.AbstractTens{4, 3}) = _aniso_default_algo(C₀)
_resolve_algo(::Val{:residues}, ::AbstractInclusion, ::TensND.AbstractTens{4, 3}) = Residue()
_resolve_algo(::Val{:decuhr}, ::AbstractInclusion, ::TensND.AbstractTens{4, 3}) = DECUHR()
_resolve_algo(::Val{:nestedquadgk}, ::AbstractInclusion, ::TensND.AbstractTens{4, 3}) = NestedQuadGK()

# Any other shape of reference: the closed form, for a known symbol.
_resolve_algo(m::Val, ::AbstractInclusion, ::TensND.AbstractTens) = _closed_form(m)

# ─── Public helper ───────────────────────────────────────────────────────────

"""
    _resolve_algo(Val(method), incl, C₀) -> AbstractAlgorithm

Translate a method symbol (`:auto`, `:residues`, `:decuhr`) into the
concrete [`AbstractAlgorithm`](@ref) instance, taking the inclusion
class and the TensND symmetry class of `C₀` into account.  Centralized
here so that every high-level entry point (`hill_tensor`,
`cod_tensor`, `inverse_property_contribution`, `sif`, `dif`) shares a single
truth table — new dispatch rules are added as new methods of this
function.
"""
_resolve_algo

"""
    _with_method(f, method::Symbol, args...) -> f(Val(method), args...)

Call `f` with the method symbol lifted to the `Val` that selects its algorithm.
`:auto`, the default and what most callers forward, is lifted at compile time
provided the literal reaches this call: the entry points are inlined down to it,
since Julia 1.12 propagates a keyword default for inference only, and compiles a
non-inlined body for a run-time `Symbol` whose other branch boxes the result.
Any other symbol costs one dynamic dispatch on its `Val`, negligible next to the
numerical kernel it selects. `f` takes the `Val` first and does both the
resolution and the kernel call, so nothing past that one dispatch runs on a type
known only at run time.
"""
@inline _with_method(f::F, method::Symbol, args...) where {F} =
    method === :auto ? f(Val(:auto), args...) : f(Val(method), args...)

# =============================================================================
#  contribution_helpers.jl — phase-level dilute contribution helpers shared
#  by Dilute / DiluteDual / Mori-Tanaka / Maxwell / PCW / SC / Diff schemes.
#
#  Each phase carries either a `VolumeFraction` (solid inclusion) or a
#  `CrackDensity` (flat crack); the contribution tensors and their
#  geometry-specific prefactors differ accordingly. The helpers below pick
#  the right combination at dispatch time.
# =============================================================================

# ── Stiffness / conductivity contribution ────────────────────────────────────
#
#  Solid inclusion (VolumeFraction)
#    elasticity   : Δ_solid = f · property_contribution(geom, C_i, C₀)
#    conductivity : Δ_solid = f · property_contribution(geom, K_i, K₀)
#
#  Flat crack (CrackDensity)
#    elasticity   : Δ_crack = (4π/3 or π) · ε · property_contribution(crack, C₀)
#    conductivity : Δ_crack = (4π/3 or π) · ε · property_contribution(crack, K₀)
#
#  Dispatch on the tensor order (`AbstractTens{4}` vs `AbstractTens{2}`, in any dimension)
#  picks the method of `property_contribution`.

# Whether `P_i` may multiply the orientation-averaged concentration instead of
# being averaged with it: the average is trivial, or `P_i` is isotropic and
# commutes with every rotation. A disjunction over two arguments, which dispatch
# would spell with a fourth, ambiguity-breaking method.
_average_commutes(sym::AbstractSymmetrize, P_i) = sym isa NoSymmetrize || P_i isa TensND.TensISO

"""
    _phase_stress_strain_average(rve, name, prop, P₀, A_dil; kw...)

Average stress per unit remote strain of phase `name`,
``\\langle\\mathbb{C}:\\boldsymbol{\\varepsilon}\\rangle_i`` — the stress-strain
concentration tensor ``\\mathbb{B}`` of [echoes](@citet), as opposed to the
strain concentration tensor ``\\mathbb{A}`` (`A_dil`).

The two must be kept distinct.
``\\langle\\mathbb{C}:\\boldsymbol{\\varepsilon}\\rangle_i = \\mathbb{C}_i:\\langle\\boldsymbol{\\varepsilon}\\rangle_i``
requires **both**:

  * ``\\mathbb{C}_i`` uniform inside the phase — false for a `LayeredSphere`, where the
    average is assembled layer by layer through `flux_gradient_concentration`
    (``\\sum_k f_k\\,\\mathbb{C}_k:\\mathbb{A}_k``);
  * the orientation average to commute with ``\\mathbb{C}_i`` — false for an anisotropic
    ``\\mathbb{C}_i`` carrying an ISO/TI orientation distribution, since
    ``\\langle\\mathbb{R}\\star(\\mathbb{C}_i:\\mathbb{A}_i)\\rangle \\ne \\mathbb{C}_i:\\langle\\mathbb{R}\\star\\mathbb{A}_i\\rangle``
    for a rotation ``\\mathbb{R}``.  The product must then be formed on the
    **un-symmetrized** ``\\mathbb{A}_i`` and averaged afterwards.

The shortcut `P_i ⊡ A_dil` is therefore taken only when the orientation average
is trivial or `C_r` is isotropic (an isotropic tensor commutes with every
rotation, so the two orders coincide exactly).
"""
function _phase_stress_strain_average(
        rve::RVE, name::Symbol, prop::Symbol,
        P₀::TensND.AbstractTens{4},
        A_dil::TensND.AbstractTens{4}; kw...
    )
    geom = rve.phases[name].geometry
    P_i = phase_property(rve, name, prop)
    sym = phase_symmetrize(rve, name)
    if MFH_Core.is_homogeneous_inclusion(geom)
        _average_commutes(sym, P_i) && return P_i ⊡ A_dil
        P₀_proj = _project_matrix(P₀, sym)
        A_raw = MFH_Core.gradient_gradient_concentration(geom, P_i, P₀_proj; kw...)
        return _apply_symmetrize(P_i ⊡ A_raw, sym)
    end
    P₀_proj = _project_matrix(P₀, sym)
    return _apply_symmetrize(
        MFH_Core.flux_gradient_concentration(geom, P_i, P₀_proj; kw...), sym
    )
end

function _phase_stress_strain_average(
        rve::RVE, name::Symbol, prop::Symbol,
        P₀::TensND.AbstractTens{2},
        A_dil::TensND.AbstractTens{2}; kw...
    )
    geom = rve.phases[name].geometry
    P_i = phase_property(rve, name, prop)
    sym = phase_symmetrize(rve, name)
    if MFH_Core.is_homogeneous_inclusion(geom)
        _average_commutes(sym, P_i) && return P_i ⋅ A_dil
        P₀_proj = _project_matrix(P₀, sym)
        A_raw = MFH_Core.gradient_gradient_concentration(geom, P_i, P₀_proj; kw...)
        return _apply_symmetrize(P_i ⋅ A_raw, sym)
    end
    P₀_proj = _project_matrix(P₀, sym)
    return _apply_symmetrize(
        MFH_Core.flux_gradient_concentration(geom, P_i, P₀_proj; kw...), sym
    )
end

"""
    _phase_stiffness_contribution(rve, name, prop::Symbol, P₀; kw...)

Aggregate contribution of phase `name` to the dilute *stiffness*
correction at reference `P₀` for property `prop` (`:C` for elasticity,
`:K` for conductivity).
"""
function _phase_stiffness_contribution(
        rve::RVE, name::Symbol, prop::Symbol, P₀::TensND.AbstractTens; kw...
    )
    sym = phase_symmetrize(rve, name)
    return _stiffness_contribution(
        rve.amounts[name], rve, name, prop, _project_matrix(P₀, sym), sym; kw...
    )
end

# A phase with a volume: its contribution weighted by its fraction. A crack
# family: its contribution per unit density, times the density.
function _stiffness_contribution(
        ::AbstractAmount, rve, name, prop, P₀::TensND.AbstractTens{4}, sym; kw...
    )
    geom = rve.phases[name].geometry
    N = MFH_Core.property_contribution(geom, phase_property(rve, name, prop), P₀; kw...)
    return volume_fraction(rve, name) * _apply_symmetrize(N, sym)
end

function _stiffness_contribution(
        a::CrackDensity, rve, name, prop, P₀::TensND.AbstractTens{4}, sym; kw...
    )
    geom = rve.phases[name].geometry
    N = MFH_Core.property_contribution(geom, P₀; K_interface = _crack_interface_K4(rve, name), kw...)
    return _apply_symmetrize(MFH_Core.delta_property(geom, N, amount_value(a)), sym)
end

function _stiffness_contribution(
        ::AbstractAmount, rve, name, prop, P₀::TensND.AbstractTens{2}, sym; kw...
    )
    geom = rve.phases[name].geometry
    N = MFH_Core.property_contribution(geom, phase_property(rve, name, prop), P₀; kw...)
    return volume_fraction(rve, name) * _apply_symmetrize(N, sym)
end

function _stiffness_contribution(
        a::CrackDensity, rve, name, prop, P₀::TensND.AbstractTens{2}, sym; kw...
    )
    geom = rve.phases[name].geometry
    N = MFH_Core.property_contribution(geom, P₀; α_interface = _crack_interface_α(rve, name), kw...)
    return _apply_symmetrize(MFH_Core.delta_property(geom, N, amount_value(a)), sym)
end

# ── Helpers : pull optional interface-stiffness properties from the RVE ────
#
# A crack phase can carry an optional spring-like interface stiffness via
# either of two property keys :
#   * `:K_interface`  for elasticity   (a `Tens{2,3}` 3×3 symmetric)
#   * `:α_interface`  for conductivity (a `Real` scalar conductance)
# Returns `nothing` when the property is absent — the existing
# traction-free / free-flux pipeline is then used unchanged.

function _crack_interface_K4(rve::RVE, name::Symbol)
    props = rve.phases[name].properties
    return haskey(props, :K_interface) ? props[:K_interface] : nothing
end

function _crack_interface_α(rve::RVE, name::Symbol)
    props = rve.phases[name].properties
    return haskey(props, :α_interface) ? props[:α_interface] : nothing
end

# ── Compliance / resistivity contribution ────────────────────────────────────
#
#  The generic methods of `inverse_property_contribution` read the
#  compliance contribution from the stiffness one through the exact identity
#
#      ℍ = − 𝕊₀ : 𝐍 : 𝕊₀ ,      (resp.  ℍ_R = − 𝐑₀ ⋅ 𝐍_K ⋅ 𝐑₀)
#
#  which holds for ANY inclusion and never inverts the phase property: a void
#  (`C₁ = 0`) keeps a finite contribution, and a heterogeneous inclusion
#  (`LayeredSphere`, `LayeredSpheroid`), whose `phase_property` is a
#  placeholder, never reads it.  The same identity is used on the ALV side by
#  `property_contribution_alv(crack, …)`.

"""
    _phase_compliance_contribution(rve, name, prop::Symbol, P₀; kw...)

Aggregate contribution of phase `name` to the dilute *compliance*
correction (resistivity for `:K`).
"""
function _phase_compliance_contribution(
        rve::RVE, name::Symbol, prop::Symbol, P₀::TensND.AbstractTens; kw...
    )
    sym = phase_symmetrize(rve, name)
    return _compliance_contribution(
        rve.amounts[name], rve, name, prop, _project_matrix(P₀, sym), sym; kw...
    )
end

# As `_stiffness_contribution`, for the compliance (resistivity for `:K`).
function _compliance_contribution(
        ::AbstractAmount, rve, name, prop, P₀::TensND.AbstractTens{4}, sym; kw...
    )
    geom = rve.phases[name].geometry
    H = inverse_property_contribution(geom, phase_property(rve, name, prop), P₀; kw...)
    return volume_fraction(rve, name) * _apply_symmetrize(H, sym)
end

function _compliance_contribution(
        a::CrackDensity, rve, name, prop, P₀::TensND.AbstractTens{4}, sym; kw...
    )
    geom = rve.phases[name].geometry
    H = inverse_property_contribution(geom, P₀; K_interface = _crack_interface_K4(rve, name), kw...)
    return _apply_symmetrize(delta_inverse_property(geom, H, amount_value(a)), sym)
end

function _compliance_contribution(
        ::AbstractAmount, rve, name, prop, P₀::TensND.AbstractTens{2}, sym; kw...
    )
    geom = rve.phases[name].geometry
    R = MFH_Core.inverse_property_contribution(geom, phase_property(rve, name, prop), P₀; kw...)
    return volume_fraction(rve, name) * _apply_symmetrize(R, sym)
end

function _compliance_contribution(
        a::CrackDensity, rve, name, prop, P₀::TensND.AbstractTens{2}, sym; kw...
    )
    geom = rve.phases[name].geometry
    R = inverse_property_contribution(geom, P₀; α_interface = _crack_interface_α(rve, name), kw...)
    return _apply_symmetrize(delta_inverse_property(geom, R, amount_value(a)), sym)
end

# ── Strain-strain concentration (Mori-Tanaka, SC, …) ──────────────────────────

"""
    _phase_dilute_concentration(rve, name, prop::Symbol, P₀; kw...) -> AbstractTens

Strain-strain (or gradient-gradient) dilute concentration tensor
``\\mathbb{A}_{\\varepsilon\\varepsilon,i}`` for phase `name` in the
reference medium `P₀`. Used by Mori-Tanaka and self-consistent kernels
when a per-phase tensor ``\\mathbb{A}_i`` is required (rather than just
the contribution sum).

For cracks, the strain concentration tensor is singular (the crack is
infinitely compliant in its normal direction); the helper returns the
zero tensor as a placeholder — schemes that need crack handling should
short-circuit on `geom isa AbstractCrack`.
"""
function _phase_dilute_concentration(
        rve::RVE, name::Symbol, prop::Symbol,
        P₀::TensND.AbstractTens{4}; kw...
    )
    geom = rve.phases[name].geometry
    geom isa MFH_Core.AbstractCrack && return zero(P₀)   # caller must handle cracks separately
    P_i = phase_property(rve, name, prop)
    sym = phase_symmetrize(rve, name)
    P₀_proj = _project_matrix(P₀, sym)
    A = MFH_Core.gradient_gradient_concentration(geom, P_i, P₀_proj; kw...)
    return _apply_symmetrize(A, sym)
end

function _phase_dilute_concentration(
        rve::RVE, name::Symbol, prop::Symbol,
        P₀::TensND.AbstractTens{2}; kw...
    )
    geom = rve.phases[name].geometry
    geom isa MFH_Core.AbstractCrack && return zero(P₀)
    P_i = phase_property(rve, name, prop)
    sym = phase_symmetrize(rve, name)
    P₀_proj = _project_matrix(P₀, sym)
    A = MFH_Core.gradient_gradient_concentration(geom, P_i, P₀_proj; kw...)
    return _apply_symmetrize(A, sym)
end

# ── Voigt / Reuss phase averages ────────────────────────────────────────────
#
# The bounds average the phase property directly.  Two corrections are needed
# for the general case:
#   * an internally heterogeneous inclusion has no single property — the Voigt
#     (resp. Reuss) average must run over its layers;
#   * a phase declaring an orientation distribution must have its property
#     averaged over that distribution.

#  Dispatch on the *geometry*, so that a heterogeneous inclusion which exposes
#  no layer-wise average falls through to the informative error below rather
#  than to a `MethodError` from three frames down.  (Keying the specificity on
#  the tensor order instead would make the catch-all unreachable.)
const _Layered = Union{
    LayeredSpheres.LayeredSphere, LayeredSpheroids.LayeredSpheroid, LayeredCylinders.LayeredCylinder,
    LayeredEllipsoids.LayeredEllipsoid,
}

_layer_voigt(sphere::_Layered, ref::TensND.AbstractTens) = layer_property_average(sphere, ref)
_layer_reuss(sphere::_Layered, ref::TensND.AbstractTens) = layer_inverse_property_average(sphere, ref)

_layer_voigt(geom, _ref) = _no_layer_average(geom, "Voigt")
_layer_reuss(geom, _ref) = _no_layer_average(geom, "Reuss")

_no_layer_average(geom, bound) = throw(
    ArgumentError(
        "the $bound bound needs a single phase property, but $(typeof(geom)) " *
            "reports `is_homogeneous_inclusion == false` and exposes no " *
            "layer-wise average. A bound has to average the *constituent* " *
            "properties over the inclusion, which takes the internal volume " *
            "fractions — supply them by implementing `Schemes._layer_voigt` / " *
            "`Schemes._layer_reuss` (and `Schemes.has_layer_average`) for your " *
            "type, or use a scheme that consumes contribution tensors instead."
    )
)

"""
    has_layer_average(geom) -> Bool

Whether the bounds can be evaluated on `geom`: `true` for a homogeneous
inclusion, whose declared phase property *is* the average, and for a
heterogeneous one that implements `_layer_voigt` / `_layer_reuss`.

The point of asking is that a bound needs the internal volume fractions of an
internally heterogeneous pattern, which the RVE does not carry. Schemes that
merely *consult* a bound — `AsymmetricSelfConsistent` picks its iteration form
from one — use this to fall back rather than to fail.
"""
has_layer_average(geom) = MFH_Core.is_homogeneous_inclusion(geom)
has_layer_average(::_Layered) = true

"Whether every inclusion phase of `rve` can enter a Voigt / Reuss bound."
_bounds_available(rve::RVE) =
    all(has_layer_average(rve.phases[n].geometry) for n in rve.phase_names)

"""
    _phase_voigt_property(rve, name, prop, ref) -> AbstractTens

Phase property entering the Voigt bound: `⟨C_r⟩` over the layers when the
inclusion is heterogeneous, then over the orientation distribution.
"""
function _phase_voigt_property(rve::RVE, name::Symbol, prop::Symbol, ref)
    geom = rve.phases[name].geometry
    P = MFH_Core.is_homogeneous_inclusion(geom) ?
        phase_property(rve, name, prop) : _layer_voigt(geom, ref)
    return _apply_symmetrize(P, phase_symmetrize(rve, name))
end

"""
    _phase_reuss_property(rve, name, prop, ref) -> AbstractTens

Phase compliance entering the Reuss bound, layer- then orientation-averaged.
"""
function _phase_reuss_property(rve::RVE, name::Symbol, prop::Symbol, ref)
    geom = rve.phases[name].geometry
    S = MFH_Core.is_homogeneous_inclusion(geom) ?
        inv(phase_property(rve, name, prop)) : _layer_reuss(geom, ref)
    return _apply_symmetrize(S, phase_symmetrize(rve, name))
end

# =============================================================================
#  Bundled phase helpers — one concentration solve instead of two
#
#  Mori-Tanaka and the self-consistent kernels ask, for the same phase and the
#  same reference medium, for BOTH a concentration tensor and a contribution
#  tensor.  Each of the four helpers above independently descends to
#  `hill_tensor` / `cod_tensor` — the dominant cost — so the pair currently
#  costs exactly twice what it needs to.
#
#  The four original helpers are deliberately left untouched: `Dilute`,
#  `DiluteDual`, `Maxwell`, `PonteCastanedaWillis`, `DifferentialScheme` and
#  the ASC compliance form each use only ONE of them, have no duplication to
#  remove, and therefore act as exact controls for this change.
#
#  Two invariants make the bundles bitwise identical rather than merely close:
#
#    1. `_apply_symmetrize` does NOT commute with the tensor product, so the
#       bundles thread the RAW (pre-symmetrization) concentration tensor and
#       reproduce each original expression verbatim.
#
#    2. Every helper now evaluates its phase in the SAME reference medium,
#       `P₀_proj = _project_matrix(P₀, sym)`.  This was not always the case:
#       `_phase_stiffness_contribution` (order 2) and
#       `_phase_compliance_contribution` (both orders) used to pass the RAW
#       `P₀`, so `A_dil` and `N` of one and the same phase could be computed
#       in two different reference media as soon as
#       `symmetrize ≠ NoSymmetrize`.  See the CHANGELOG entry for v0.1.1.
# =============================================================================

# A property of the RVE: a stiffness (order 4) or a conductivity (order 2).
const _PropertyTens = Union{TensND.AbstractTens{4}, TensND.AbstractTens{2}}

# The weighted sums of the schemes, past a function barrier: the phase terms
# come out of the RVE's heterogeneous containers untyped, and one call compiled
# for their concrete types replaces a dynamic dispatch per tensor operation.
_add_weighted(S₁, S₂, f, X₁, X₂) = (S₁ + f * X₁, S₂ + f * X₂)
# The asymmetric self-consistent increment f (⟨P:A⟩ − P_m:⟨A⟩).
_add_weighted_gap(Δ, f, PA, P_m, A) = Δ + f * (PA - _compose(P_m, A))

"""
    _phase_dilute_and_contribution(rve, name, prop, P₀; kw...) -> (A_dil, N)

`(_phase_dilute_concentration, _phase_stiffness_contribution)` for a
`VolumeFraction` phase, sharing one concentration solve.  Bitwise identical to
calling the two helpers separately.  `CrackDensity` phases must go through
[`_phase_compliance_and_contribution`](@ref).
"""
function _phase_dilute_and_contribution(
        rve::RVE, name::Symbol, prop::Symbol, P₀::_PropertyTens; kw...
    )
    return _dilute_and_contribution(
        rve.phases[name].geometry, phase_property(rve, name, prop), P₀,
        phase_symmetrize(rve, name), volume_fraction(rve, name), values(kw)
    )
end

# Function barrier: the geometry, the property and the symmetrization come out
# of the RVE's heterogeneous containers, so everything after the read is
# compiled here for their concrete types instead of dispatched at run time. The
# keywords cross as a positional `NamedTuple`: a dynamic call with keywords
# goes through `Core.kwcall`, whose argument type is rebuilt on every call.
function _dilute_and_contribution(geom, P_i, P₀, sym, φ, kw::NamedTuple)
    A_raw, N_raw = MFH_Core.concentration_and_contribution(
        geom, P_i, _project_matrix(P₀, sym); kw...
    )
    return (_apply_symmetrize(A_raw, sym), φ * _apply_symmetrize(N_raw, sym))
end

"""
    _phase_compliance_and_contribution(rve, name, prop, P₀; kw...) -> (H, N)

`(_phase_compliance_contribution, _phase_stiffness_contribution)` for a
`CrackDensity` phase, sharing one `cod_tensor` solve.
"""
function _phase_compliance_and_contribution(
        rve::RVE, name::Symbol, prop::Symbol,
        P₀::TensND.AbstractTens{4}; kw...
    )
    return _compliance_and_contribution(
        rve.phases[name].geometry, P₀, phase_symmetrize(rve, name),
        amount_value(rve.amounts[name]), (; K_interface = _crack_interface_K4(rve, name), kw...)
    )
end

function _phase_compliance_and_contribution(
        rve::RVE, name::Symbol, prop::Symbol,
        P₀::TensND.AbstractTens{2}; kw...
    )
    return _compliance_and_contribution(
        rve.phases[name].geometry, P₀, phase_symmetrize(rve, name),
        amount_value(rve.amounts[name]), (; α_interface = _crack_interface_α(rve, name), kw...)
    )
end

# Function barrier, as for `_dilute_and_contribution`; `kw` carries the
# interface keyword of the property's order.
function _compliance_and_contribution(geom, P₀, sym, d, kw::NamedTuple)
    H_raw, N_raw = inverse_and_property_contribution(geom, _project_matrix(P₀, sym); kw...)
    return (
        _apply_symmetrize(delta_inverse_property(geom, H_raw, d), sym),
        _apply_symmetrize(MFH_Core.delta_property(geom, N_raw, d), sym),
    )
end

# A family that carries a flux: nothing for the average gradient, its
# conductivity contribution for the sum.
_compliance_and_contribution(geom::Cracks.ConductiveCrack, P₀::TensND.AbstractTens{2}, sym, d, kw::NamedTuple) =
    (zero(P₀), MFH_Core.delta_property(geom, _flux_crack_contribution(geom, P₀, sym), d))

"""
    _phase_dilute_and_stress_average(rve, name, prop, P₀; kw...) -> (A_dil, CA)

`(_phase_dilute_concentration, _phase_stress_strain_average)` sharing one
concentration solve.  Reproduces the three branches of
`_phase_stress_strain_average` verbatim — including the
`_average_commutes(sym, P_i)` shortcut, which returns
`P_i ⊡ A_dil` (the **symmetrized** `A`) where the slow branch returns
`_apply_symmetrize(P_i ⊡ A_raw, sym)` (the **raw** `A`).  Those two forms
agree only to ~1e-16, so collapsing them would break bit-identity on the
existing suite.
"""
function _phase_dilute_and_stress_average(
        rve::RVE, name::Symbol, prop::Symbol, P₀::_PropertyTens; kw...
    )
    return _dilute_and_stress_average(_phase_view(rve, name, prop), P₀, values(kw))
end

"""
    _PhaseView(fraction, geometry, property, symmetrize)

What the dilute-concentration kernels read of one phase: its resolved volume
fraction, its geometry, its property and its orientation average. An iterative
scheme reads them at every step of its fixed point; gathered once per
`homogenize` call by [`_phase_views`](@ref), they cost one dictionary lookup each
instead of one per step, and the step specializes on the types they carry.
"""
struct _PhaseView{F, G, P, S}
    fraction::F
    geometry::G
    property::P
    symmetrize::S
end

_phase_view(rve::RVE, name::Symbol, prop::Symbol) = _PhaseView(
    volume_fraction(rve, name), rve.phases[name].geometry,
    _view_property(rve.phases[name].geometry, rve, name, prop), phase_symmetrize(rve, name),
)

# A crack has no strain concentration, so its property is never read, and a
# crack phase need not carry one.
_view_property(::MFH_Core.AbstractCrack, rve, name, prop) = nothing
_view_property(::AbstractInclusion, rve, name, prop) = phase_property(rve, name, prop)

# Up to this many phases, the views go in a tuple, so that a step over a mix of
# shapes specializes on each of them; a longer list (a discretized orientation
# distribution) stays a vector, so as not to compile one method per length.
const _MAX_TUPLE_VIEWS = 8

"""
    _phase_views(rve, names, prop) -> Tuple or Vector of _PhaseView

The views of the phases `names`, in that order: the order in which the scheme
sums their contributions, kept so that the sums are those of a loop over `names`.
"""
function _phase_views(rve::RVE, names::AbstractVector{Symbol}, prop::Symbol)
    return _as_views([_phase_view(rve, name, prop) for name in names])
end
_as_views(views::AbstractVector) = length(views) ≤ _MAX_TUPLE_VIEWS ? Tuple(views) : views

# ── Crack families that carry a flux ─────────────────────────────────────────
#
# A crack family has no volume. An open crack (in conduction, an insulating one)
# carries a jump of displacement (of potential): it adds its compliance
# contribution to the average strain and nothing to the average stress, which is
# how the schemes read `CrackDensity` phases. A `ConductiveCrack` read in
# conduction is the opposite limit, a flat inclusion whose conductivity diverges
# as it flattens: its gradient stays finite on a vanishing volume and its flux
# does not vanish. It adds nothing to the average gradient and
# κ ε 𝒌(𝑲₀) to the average flux, with 𝒌 its conductivity contribution and
# κ ε its density weight (`delta_property`). That is a phase view of weight κ ε,
# of zero concentration and of flux average 𝒌.

# Whether a geometry, for the property of the reference `P`, is such a family.
_carries_flux(geom, P) = false
_carries_flux(::Cracks.ConductiveCrack, ::TensND.AbstractTens{2}) = true

_flux_crack_view(rve::RVE, name::Symbol) = _flux_crack_view(rve.phases[name].geometry, rve, name)
_flux_crack_view(geom, rve::RVE, name::Symbol) = _PhaseView(
    Cracks.crack_density_factor(geom) * amount_value(rve.amounts[name]), geom, nothing, phase_symmetrize(rve, name),
)

# The conductivity contribution of the family, with its orientation average.
_flux_crack_contribution(geom, P₀, sym) =
    _apply_symmetrize(MFH_Core.property_contribution(geom, _project_matrix(P₀, sym)), sym)

"""
    _views_and_open_cracks(rve, volumes, cracks, prop, P) -> (views, open_cracks)

What an iterative scheme reads of a cell at each step: the views of the phases
`volumes` followed by those of the crack families of `cracks` that carry a flux
for the property of `P` (`_carries_flux`), and the names of the other crack
families, which enter through their compliance contribution.
"""
@inline _views_and_open_cracks(
    rve::RVE, volumes::AbstractVector{Symbol}, cracks::AbstractVector{Symbol}, prop::Symbol, @nospecialize(P)
) = (_views_with_flux_cracks(rve, volumes, cracks, prop, P), _open_cracks(rve, cracks, P))

# The two members are computed apart, and the pair built in the caller: the
# views have a type known at run time only, and a pair returned around them
# would be allocated a second time. `P` is read for its order alone, by a
# dispatch on the geometry at run time: nothing is compiled for its type, so
# that a caller whose estimate is not inferred still calls these statically.
_flows(rve::RVE, @nospecialize(P)) = name -> _carries_flux(rve.phases[name].geometry, P)

function _views_with_flux_cracks(rve::RVE, volumes, cracks, prop::Symbol, @nospecialize(P))
    # A cell without crack families, the common case, builds nothing more.
    isempty(cracks) && return _phase_views(rve, volumes, prop)
    flows = _flows(rve, P)
    any(flows, cracks) || return _phase_views(rve, volumes, prop)
    return _as_views(
        vcat([_phase_view(rve, name, prop) for name in volumes], [_flux_crack_view(rve, name) for name in cracks if flows(name)])
    )
end

function _open_cracks(rve::RVE, cracks, @nospecialize(P))
    isempty(cracks) && return cracks
    flows = _flows(rve, P)
    return any(flows, cracks) ? filter(!flows, cracks) : cracks
end

# In an isotropic reference the kernel is a closed form, and the call is static:
# the step specializes on the phases and allocates nothing for them.
_dilute_and_stress_average(v::_PhaseView, P₀::TensND.TensISO, kw::NamedTuple) =
    _dilute_and_stress_average(v.geometry, v.property, P₀, v.symmetrize, kw)

# In any other reference, an inference barrier, on purpose. With concrete views
# the whole step is known at compile time, and inferring it reached down through
# the concentration kernel, the anisotropic Hill cubature included: on a generic
# anisotropic reference (a crack family next to an inclusion,
# `test/Constitutive/test_cracked.jl`) that inference took more than 4.8 GB, where
# the kernel compiled on its own takes 1.6. Neither `@noinline` nor
# `@constprop :none` stopped it. The kernel is therefore called dynamically there,
# as it was when the step read the RVE through type-unstable lookups, and compiles
# on its own; its cost (a cubature) dwarfs that of the dispatch.
_dilute_and_stress_average(v::_PhaseView, P₀, kw::NamedTuple) =
    Base.inferencebarrier(_dilute_and_stress_average)(v.geometry, v.property, P₀, v.symmetrize, kw)
_dilute_and_stress_average(::MFH_Core.AbstractCrack, ::Nothing, P₀, sym, kw::NamedTuple) =
    (zero(P₀), zero(P₀))
_dilute_and_stress_average(geom::Cracks.ConductiveCrack, ::Nothing, P₀::TensND.AbstractTens{2}, sym, kw::NamedTuple) =
    (zero(P₀), _flux_crack_contribution(geom, P₀, sym))

# Function barrier, as for `_dilute_and_contribution`.
function _dilute_and_stress_average(geom, P_i, P₀, sym, kw::NamedTuple)
    P₀_proj = _project_matrix(P₀, sym)
    if MFH_Core.is_homogeneous_inclusion(geom)
        A_raw = MFH_Core.gradient_gradient_concentration(geom, P_i, P₀_proj; kw...)
        A_dil = _apply_symmetrize(A_raw, sym)
        _average_commutes(sym, P_i) && return (A_dil, _compose(P_i, A_dil))
        return (A_dil, _apply_symmetrize(_compose(P_i, A_raw), sym))
    end
    A_raw, B_raw = MFH_Core.concentration_and_flux_average(geom, P_i, P₀_proj; kw...)
    return (_apply_symmetrize(A_raw, sym), _apply_symmetrize(B_raw, sym))
end

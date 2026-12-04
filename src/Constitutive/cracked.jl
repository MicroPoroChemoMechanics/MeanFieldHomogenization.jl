# =============================================================================
#  cracked.jl — a microcracked material whose fractures open and close.
#
#  This is the mechanical half of the fractured-reservoir model of
#  Barthelemy & Daniel (ARMA 2011): a solid matrix holding `n` families of flat
#  cracks, each with its own normal, radius, density and aperture. The
#  nonlinearity is entirely geometric — a family is either open (it softens the
#  medium) or closed (it does not, being able to transmit normal and tangential
#  tractions across its faces).
#
#  WHY THE TANGENT IS EXACT.  Between two closure or reopening events, the set of
#  open families does not change, so `C_hom` is constant and the law is strictly
#  linear. The consistent tangent is therefore `C_hom` itself, not an
#  approximation of it, and nothing has to be differentiated. A step that does
#  cross an event is split at the event, which is what `_substep` below does.
#
#  THE APERTURE UPDATE.  Writing `S_hom = S_solid + Σ_i (4π/3) d_i 𝕊_i` (see
#  `Schemes.crack_family_compliances`), family `i` carries the average strain
#  `f_i ⟨ε⟩_i = (4π/3) d_i 𝕊_i : Σ`. With `f_i = (4π/3) d_i ω_i` at constant
#  radius, `⟨ε⟩_{i,nn} = Δω_i / ω_i`, hence
#
#      Δω_i = n̂_i · (𝕊_i : ΔΣ) · n̂_i .
#
#  That is eq. (10) of the paper in its short form: the same `𝕊_i` assembles
#  `S_hom` and drives the aperture, so one identity validates both.
# =============================================================================

"""
    CrackedState(ω, open, ε, σ)

Internal state of a [`MicrocrackedMaterial`](@ref): the current aspect ratio
`ω[i]` of each crack family, whether it is `open[i]`, and the strain `ε` and
stress `σ` the state was reached at.

The law is **incremental**, so both `ε` and `σ` are carried: `ε` to form the
strain increment that drives the apertures, and `σ` because the stress must be
integrated along the path rather than recomputed as
``\\mathbb{C}^{\\mathrm{hom}} : \\boldsymbol{\\varepsilon}``. Those two differ as soon
as a family closes — the medium stiffens from that point on, and only from that
point on, so a total-strain formula would make the stress jump discontinuously
at closure.
"""
struct CrackedState{N, T, E, S} <: AbstractMaterialState
    ω::NTuple{N, T}
    open::NTuple{N, Bool}
    ε::E
    σ::S
    CrackedState{N, T, E, S}(ω, open, ε, σ) where {N, T, E, S} = new{N, T, E, S}(ω, open, ε, σ)
end

# One family at least, as `MicrocrackedMaterial` requires: `T` is then bound by
# the first aspect ratio, which `NTuple{N, T}` leaves free for the empty tuple.
CrackedState(
    ω::Tuple{T, Vararg{T, M}}, open::Tuple{Bool, Vararg{Bool, M}}, ε::E, σ::S
) where {T, M, E, S} = CrackedState{M + 1, T, E, S}(ω, open, ε, σ)

"""
    open_set(st::CrackedState) -> NTuple{N,Bool}

Which crack families are currently open. This tuple — and nothing else about the
state — is what the homogenized stiffness depends on, which is what makes
[`MaterialCache`](@ref) effective: at most ``2^N`` distinct stiffnesses exist,
however many quadrature points there are.
"""
open_set(st::CrackedState) = st.open

"""
    apertures(st::CrackedState) -> NTuple{N,T}

Current aspect ratios ``\\omega_i = c_i / a_i`` of the crack families.
"""
apertures(st::CrackedState) = st.ω

"""
    MicrocrackedMaterial(rve, scheme; families, ω₀, kw...)

Gauss-point material for a solid holding crack families that **open and close**
with the loading.

- `rve` — the microstructure, whose crack phases are the families. Their
  densities, normals and radii are fixed data; only the apertures evolve.
- `scheme` — any scheme supporting the per-family decomposition
  ([`SelfConsistent`](@ref MeanFieldHomogenization.Schemes.SelfConsistent),
  [`MoriTanaka`](@ref MeanFieldHomogenization.Schemes.MoriTanaka)).
- `families` — the crack phase names, in order. Defaults to every
  [`CrackDensity`](@ref MeanFieldHomogenization.Schemes.CrackDensity) phase of
  `rve`.
- `ω₀` — initial aspect ratio of each family. A family closes when its aspect
  ratio reaches zero, so `ω₀` sets how much compression it tolerates.

The law is piecewise linear: within a branch the tangent is exactly
``\\mathbb{C}^{\\mathrm{hom}}`` of the current open set, and a step crossing a closure
is split at the crossing.

```julia
rve = RVE()
add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C₀); fraction = :rest)
add_phase!(rve, :F1, PennyCrack(1.0), Dict(:C => C₀); density = 0.1)

mat = MicrocrackedMaterial(rve, MoriTanaka(); ω₀ = (1.0e-3,))
r   = material_response(mat, ε, initial_state(mat), 0.0; cache = MaterialCache())
```

!!! note "Closed means invisible, not welded"
    A closed family is dropped from the homogenization, i.e. it transmits both
    normal and tangential tractions. Frictional sliding on closed faces is a
    different model and is not what this material does.

See also [`HomogenizedElastic`](@ref) for the linear control case, and
[`crack_family_compliances`](@ref MeanFieldHomogenization.Schemes.crack_family_compliances)
for the decomposition the aperture update rests on.
"""
struct MicrocrackedMaterial{N, S, R, T, K} <: AbstractMFHMaterial
    rve::R
    scheme::S
    families::NTuple{N, Symbol}
    ω₀::NTuple{N, T}
    property::Symbol
    kw::K
    MicrocrackedMaterial{N, S, R, T, K}(rve, scheme, families, ω₀, property, kw) where {N, S, R, T, K} =
        new{N, S, R, T, K}(rve, scheme, families, ω₀, property, kw)
end

MicrocrackedMaterial(
    rve::R, scheme::S, families::Tuple{Symbol, Vararg{Symbol, M}},
    ω₀::Tuple{T, Vararg{T, M}}, property::Symbol, kw::K
) where {R, S, T, M, K} =
    MicrocrackedMaterial{M + 1, S, R, T, K}(rve, scheme, families, ω₀, property, kw)

function MicrocrackedMaterial(
        rve, scheme;
        families = nothing, ω₀ = nothing, property::Symbol = :C, kw...
    )
    fams = families === nothing ? _crack_phase_names(rve) : Tuple(families)
    isempty(fams) && throw(
        ArgumentError(
            "MicrocrackedMaterial needs at least one crack family; the RVE has " *
                "no phase carrying a CrackDensity."
        )
    )
    N = length(fams)
    w = ω₀ === nothing ? ntuple(_ -> 1.0e-3, N) : Tuple(ω₀)
    length(w) == N || throw(
        ArgumentError("ω₀ has $(length(w)) entries but there are $N crack families")
    )
    all(>(0), w) || throw(ArgumentError("every initial aspect ratio ω₀ must be > 0"))
    return MicrocrackedMaterial{N, typeof(scheme), typeof(rve), eltype(w), typeof(kw)}(
        rve, scheme, fams, w, property, kw
    )
end

_crack_phase_names(rve) = Tuple(
    n for n in Schemes.phase_names(rve)
        if rve.amounts[n] isa Schemes.CrackDensity
)

function initial_state(m::MicrocrackedMaterial{N}) where {N}
    # A genuine zero `Tens{2,3}`: `zero(::TensISO)` narrows the class.
    z = TensND.Tens(Tensors.SymmetricTensor{2, 3}((i, j) -> zero(eltype(m.ω₀))))
    return CrackedState(m.ω₀, ntuple(_ -> true, N), z, z)
end

function material_response(
        m::MicrocrackedMaterial{N}, gradients::NamedTuple,
        st::CrackedState{N}, ::Real; cache = nothing
    ) where {N}
    ε = gradients.ε
    new_st = _advance_cracks(m, ε, nothing, st, cache)
    C_hom, _ = _cracked_state_tensors(m, new_st.open, cache)
    return MaterialResponse((σ = new_st.σ,), (σε = C_hom,), new_st)
end

"""
    _advance_cracks(m, ε, Δσ_extra, st, cache) -> CrackedState

Advance the crack families from `st` to the strain `ε`, splitting the step at
every closure and reopening and **integrating** the stress branch by branch.

`Δσ_extra` is an additional stress increment that drives the apertures without
coming from the strain — `nothing` for a purely mechanical law, and the pressure
part of the Terzaghi increment for
[`FracturedPoroelasticRock`](@ref). Factoring it out here is what lets the
poroelastic material reuse the event logic instead of restating it, so the two
can never disagree about when a fracture closes.
"""
function _advance_cracks(
        m::MicrocrackedMaterial{N}, ε, Δσ_extra, st::CrackedState{N}, cache
    ) where {N}
    Δε_total = ε - st.ε
    ω, open, σ = st.ω, st.open, st.σ
    remaining = one(eltype(m.ω₀))
    local C_hom

    # Closure and reopening are searched together: detecting reopening only at
    # the end of the step would make the answer depend on how the loading was
    # subdivided, which is exactly what sub-stepping exists to avoid.
    settled = false
    for _ in 0:(2N)                   # each family is expected to close and reopen once at most
        C_hom, 𝕊 = _cracked_state_tensors(m, open, cache)
        Δε_left = remaining * Δε_total
        Δσ_mech = C_hom ⊡ Δε_left
        # The apertures follow the FULL driving increment; the integrated stress
        # follows only its mechanical part.
        Δσ_drive = Δσ_extra === nothing ? Δσ_mech : Δσ_mech + remaining * Δσ_extra
        dω = _aperture_increments(m, 𝕊, Δσ_drive, open)
        α, event = _next_event(m, ω, dω, σ, Δσ_drive, open)

        σ = σ + C_hom ⊡ (α * Δε_left)
        ω = _advance_apertures(ω, open, α, dω)
        remaining -= α * remaining
        event === nothing && (settled = true; break)

        i, closing = event
        open = _toggle_family(open, i, closing)
        ω = _reset_aperture(ω, i, closing)
        remaining <= 0 && (settled = true; break)
    end
    settled || _unsettled_crack_events(m, remaining)
    return CrackedState(ω, open, ε, σ)
end

# A closed family transmits every traction and an open one none: a family may
# open under the normal traction of the configuration in which it is closed and
# close under the aperture rate of the one in which it is open. The increment
# then has no configuration to continue on, the events follow one another at
# vanishing fractions, and the stress integrated so far is not the one of the
# strain asked for: the step is refused instead of returning it.
@noinline _unsettled_crack_events(m::MicrocrackedMaterial{N}, remaining) where {N} = error(
    "MicrocrackedMaterial: the open or closed state of the $N crack families does not settle " *
        "on this strain increment ($(2N + 1) events, a fraction $remaining of the increment left). " *
        "A family opens under the traction it carries closed and closes under the aperture rate " *
        "it has open: this increment has no consistent configuration from the current state."
)

# The three updates of the loop above, as functions of their arguments: written
# as closures over `ω` and `open`, which the loop reassigns, they boxed both.
_advance_apertures(ω::NTuple{N}, open::NTuple{N}, α, dω) where {N} =
    ntuple(i -> open[i] ? ω[i] + α * dω[i] : ω[i], N)
_toggle_family(open::NTuple{N}, i, closing) where {N} = ntuple(k -> k == i ? !closing : open[k], N)
_reset_aperture(ω::NTuple{N}, i, closing) where {N} =
    ntuple(k -> k == i ? (closing ? zero(eltype(ω)) : eps(eltype(ω))) : ω[k], N)

# ── Internals ────────────────────────────────────────────────────────────────

# `C_hom` and the per-family compliance contributions for one open/closed
# configuration, memoized on that configuration alone — the reason a scheme
# solve per Gauss point is affordable (see `MaterialCache`).
function _cracked_state_tensors(m::MicrocrackedMaterial, open, cache)
    return cached!(cache, (objectid(m), open)) do
        rve = _rve_with_open(m, open)
        C = Schemes.homogenize(rve, m.scheme, m.property; m.kw...)
        C_can = TensND.canonical(C)   # a structured tensor is returned as it is
        𝕊 = if any(open)
            dec = Schemes.crack_family_compliances(rve, m.scheme, C; property = m.property, m.kw...)
            Dict(k => v for (k, v) in dec.families)
        else
            Dict{Symbol, Any}()
        end
        (C_can, 𝕊)
    end
end

# A copy of the RVE holding only the still-open families. Closed cracks are
# invisible to the homogenization, which is exactly the paper's statement that
# they are reincorporated into the matrix.
function _rve_with_open(m::MicrocrackedMaterial, open)
    rve = m.rve
    kept = Schemes.RVE(
        ; T = eltype(m.ω₀),
        distribution_shape = rve.distribution_shape,
        closure = rve.closure
    )
    # One uniform pass: every phase is rebuilt with the amount it carried, the
    # complement included. Nothing here needs to know which phase a scheme will
    # later call its matrix.
    for name in Schemes.phase_names(rve)
        idx = findfirst(==(name), m.families)
        idx !== nothing && !open[idx] && continue
        p = rve.phases[name]
        Schemes.add_phase!(
            kept, name, p.geometry, p.properties;
            Schemes._amount_keyword(rve.amounts[name])...,
            symmetrize = Schemes.phase_symmetrize(rve, name)
        )
    end
    return kept
end

# Δω_i = n̂_i · (𝕊_i : ΔΣ) · n̂_i, with n̂_i the crack normal in GLOBAL components
# (`_frame_columns`, not `crack_normal`, whose components are local).
function _aperture_increments(m::MicrocrackedMaterial{N}, 𝕊, Δσ, open) where {N}
    return ntuple(N) do i
        open[i] || return zero(eltype(m.ω₀))
        S_i = get(𝕊, m.families[i], nothing)
        S_i === nothing && return zero(eltype(m.ω₀))
        n̂ = eachcol(TensND.basis_vectors(Cracks.crack_basis(m.rve.phases[m.families[i]].geometry), :cov))[3]
        return transpose(n̂) * TensND.canonical_components(S_i ⊡ Δσ) * n̂
    end
end

"""
    _next_event(m, ω, dω, σ, Δσ, open) -> (α, event)

Largest fraction ``\\alpha \\in [0, 1]`` of the remaining increment that can be applied
before the open/closed configuration changes, and the event itself as
`(family, closing)` — or `nothing` when the whole increment fits on the current
branch.

Two kinds of event are searched together:

- **closure** of an open family, when its aspect ratio reaches zero,
  ``\\omega_i + \\alpha\\,\\Delta\\omega_i = 0``;
- **reopening** of a closed family, when the normal traction on its plane turns
  tensile, ``\\underline{n}_i \\cdot (\\boldsymbol{\\sigma} + \\alpha\\,\\Delta\\boldsymbol{\\sigma}) \\cdot
  \\underline{n}_i = 0`` with a positive rate.

The earliest of the two wins.
"""
function _next_event(m::MicrocrackedMaterial{N}, ω, dω, σ, Δσ, open) where {N}
    T = eltype(ω)
    α = one(T)
    event = nothing
    σn = _normal_tractions(m, σ)
    Δσn = _normal_tractions(m, Δσ)
    for i in 1:N
        αᵢ = if open[i]
            dω[i] < 0 ? -ω[i] / dω[i] : nothing         # only a closing family
        elseif Δσn[i] > 0                                # only an opening one
            σn[i] >= 0 ? zero(T) : -σn[i] / Δσn[i]
        else
            nothing
        end
        if αᵢ !== nothing && αᵢ < α
            α = αᵢ
            event = (i, open[i])
        end
    end
    return max(α, zero(T)), event
end

# `n̂_i · σ · n̂_i` for every family, with `n̂_i` in GLOBAL components.
function _normal_tractions(m::MicrocrackedMaterial{N}, σ) where {N}
    A = components(TensND.express(σ, TensND.CanonicalBasis{3, eltype(σ)}()))
    return ntuple(N) do i
        n̂ = _family_normal(m, i)
        sum(n̂[a] * A[a, b] * n̂[b] for a in 1:3, b in 1:3)
    end
end

# The crack normal in GLOBAL components. `crack_normal` returns it in the
# crack's own basis, where it is trivially `(0,0,1)` — useless here.
_family_normal(m::MicrocrackedMaterial, i) = eachcol(TensND.basis_vectors(Cracks.crack_basis(m.rve.phases[m.families[i]].geometry), :cov))[3]

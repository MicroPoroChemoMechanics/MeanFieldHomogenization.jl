# =============================================================================
#  interacting_penny.jl — stress intensity factors of interacting circular
#  cracks of an isotropic solid, by the method of average tractions.
#
#  The three-dimensional counterpart of interacting_plane.jl (Kachanov and
#  Laures 1989). By superposition, each crack carries on its faces the traction
#  of the uncracked field and the tractions the other cracks send onto its
#  plane; each crack sends only the field of the mean of its own traction. A
#  circular crack under uniform normal and shear tractions has its field in
#  closed form (Fabrikant's elementary solutions), so that the means solve a
#  linear system of size 3N, and the traction over each crack, mean of the
#  others included, gives its stress intensity factors along its front by the
#  integrals of a circular crack under any traction.
# =============================================================================

# The stress that the faces of a circular crack of radius a, centered at the
# origin of its frame (e₁, e₂, n), create at the point (x, y, z), z ≥ 0, when
# they carry the uniform normal traction p and the uniform shear traction
# τ = τ₁ + i τ₂ (Fabrikant's elementary fields): on the faces, σ_zz = -p and
# σ_xz + i σ_yz = -τ. Written with σ₁ = σ_xx + σ_yy, σ₂ = σ_xx - σ_yy + 2i σ_xy,
# σ_z = σ_zz, τ_z = σ_xz + i σ_yz, and the lengths ℓ₁ ≤ a ≤ ℓ₂ of the oblate
# coordinates of the point; ℓ₁ = ρ g keeps the factors e^{iφ} regular on the
# axis.
function _penny_field_upper(x, y, z, a, ν, p, τ)
    ρ² = x^2 + y^2
    ρ = sqrt(ρ²)
    A, B = sqrt((a + ρ)^2 + z^2), sqrt((a - ρ)^2 + z^2)
    ℓ₁, ℓ₂ = (A - B) / 2, (A + B) / 2
    g = 2a / (A + B)                                     # ℓ₁ = ρ g
    w = complex(x, y)                                    # ρ e^{iφ}
    eiφ = iszero(TensND.primal(ρ)) ? one(w) : w / ρ      # any phase on the axis, where ℓ₁ = 0
    T = typeof(ρ)
    D = ℓ₂^2 - ℓ₁^2
    r₂ = sqrt(max(ℓ₂^2 - a^2, zero(T)))                  # √(ℓ₂² - a²), zero on the crack
    r₁ = sqrt(max(a^2 - ℓ₁^2, zero(T)))                  # √(a² - ℓ₁²), zero on the plane off the crack
    ψ = a * r₂ / D - asin(a / ℓ₂)
    P = ℓ₁^4 + a^2 * (2a^2 + 2z^2 - 3ρ²)
    Q = a^2 * (4ℓ₂^2 - 5ρ²) + ℓ₁^4
    Rq = a^2 * (6ℓ₂^2 - 2ℓ₁^2 + ρ²) - 5ℓ₂^4
    c = 2 / T(π)
    # Uniform normal traction p.
    zr = iszero(TensND.primal(z)) ? zero(T) : z^2 / r₂  # z²/√(ℓ₂² - a²), zero on the plane
    σ₁ = c * p * ((1 + 2ν) * ψ + a * P * zr / D^3)
    σ₂ = c * p * a * (g * w)^2 / (ℓ₂^2 * D) * ((1 - 2ν) * r₂ + Rq * zr / D^2)
    σz = c * p * (ψ - a * P * zr / D^3)
    τz = -c * p * z * g * w * r₂ * Q / (ℓ₂ * D^3)
    # Uniform shear traction τ.
    s = c / (2 - ν)
    τ̄ = conj(τ)
    sym = 2g * real(τ̄ * w)                               # ℓ₁ (τ̄ e^{iφ} + τ e^{-iφ}), real
    σ₁ += s * (-2 * (1 + ν) * a * r₁ / (ℓ₂ * D) * sym + z * r₂ * Q / (ℓ₂ * D^3) * sym)
    σ₂ += -s * (4 * (1 - ν) * a * g * w * r₁ / (ℓ₂ * D) * τ + z * g * w * r₂ / (ℓ₂ * D) * ((4a^2 / ℓ₂^2) * τ̄ * eiφ^2 - Q / D^2 * (τ + τ̄ * eiφ^2)))
    σz += -s * sym * z * r₂ * Q / (ℓ₂ * D^3)
    τz += s * (((2 - ν) * ψ + z * r₁ * P / D^3) * τ + (ν * a * r₂ + z * r₁ * Rq / D^2) * (g * w)^2 / (ℓ₂^2 * D) * τ̄)
    σxx, σyy, σxy = (σ₁ + real(σ₂)) / 2, (σ₁ - real(σ₂)) / 2, imag(σ₂) / 2
    return SMatrix{3, 3}(σxx, σxy, real(τz), σxy, σyy, imag(τz), real(τz), imag(τz), σz)
end

# Below the plane of the crack, z < 0, the field follows by symmetry: the faces
# under a normal traction open symmetrically (σ_xz, σ_yz odd in z, the others
# even), under a shear traction antisymmetrically (the opposite parities).
# M = diag(1, 1, -1).
function _penny_field(x, y, z, a, ν, p, τ)
    TensND.primal(z) ≥ 0 && return _penny_field_upper(x, y, z, a, ν, p, τ)
    M = SDiagonal(1, 1, -1)
    return M * _penny_field_upper(x, y, -z, a, ν, p, zero(τ)) * M - M * _penny_field_upper(x, y, -z, a, ν, zero(p), τ) * M
end

# One circular crack placed in the solid: its center, radius and frame, the
# columns of `R` being e₁, e₂ and the normal n in the canonical basis.
struct _PlacedPenny{T}
    c::SVector{3, T}
    a::T
    R::SMatrix{3, 3, T, 9}
end
function _placed(center, crack::EllipticCrack)
    crack.a == crack.b || throw(ArgumentError("sif of interacting cracks: the crack of semi-axes $(crack.a), $(crack.b) is not circular"))
    R = reduce(hcat, (TensND.canonical_components(TensND.tens_basis(crack_basis(crack), i)) for i in 1:3))
    T = promote_type(eltype(center), typeof(crack.a), eltype(R))
    return _PlacedPenny{T}(SVector{3, T}(center[1], center[2], center[3]), T(crack.a), SMatrix{3, 3, T}(R))
end

# The point of crack k at polar coordinates (r, θ) of its plane.
_point(k::_PlacedPenny, r, θ) = k.c + k.R * SVector(r * cos(θ), r * sin(θ), zero(r))

# The traction (p, τ₁, τ₂), in the frame of crack k, that crack j sends at the
# point x when its faces carry the uniform load (p, τ₁ + i τ₂) of its frame.
function _traction_from(j::_PlacedPenny, k::_PlacedPenny, x, ν, load)
    d = transpose(j.R) * (x - j.c)
    σ = j.R * _penny_field(d[1], d[2], d[3], j.a, ν, load[1], complex(load[2], load[3])) * transpose(j.R)
    return _frame_traction(k, σ)
end

# The traction σ·n of a stress on the plane of crack k, as (p, τ₁, τ₂) of its frame.
function _frame_traction(k::_PlacedPenny, σ)
    t = transpose(k.R) * (σ * k.R[:, 3])
    return SVector(t[3], t[1], t[2])
end

const _UNIT_LOADS = (SVector(1, 0, 0), SVector(0, 1, 0), SVector(0, 0, 1))

# The mean over crack k of the traction crack j sends under unit loads: a 3×3
# block whose columns answer the loads p, τ₁, τ₂. The quadratures run on fixed
# intervals whose bounds have the type of the primal number.
function _transmission(j::_PlacedPenny, k::_PlacedPenny, ν; rtol)
    R = _bounds_type(k.a)
    block(r, θ) = hcat(map(L -> _traction_from(j, k, _point(k, r, θ), ν, L), _UNIT_LOADS)...)
    # r = u a: the mean over the disk is (1/π) ∫₀¹ ∫₀^{2π} f u dθ du.
    ring(u) = first(quadgk(θ -> block(u * k.a, θ), zero(R), 2 * R(π); rtol)) * u
    return first(quadgk(ring, zero(R), one(R); rtol)) / R(π)
end

# The stress intensity factors at the point of angle φ of the front of a
# circular crack of radius a whose faces carry the traction `t(x, y)` = (p, τ₁, τ₂)
# of its frame (x, y in its plane). Mode I and modes II, III:
#   K_I = 1/(π^{3/2} √a) ∫∫ √(a² − ρ₀²) p ρ₀ dρ₀ dφ₀ / λ²,
#   K_II + i K_III = 1/(π^{3/2} √a) ∫∫ √(a² − ρ₀²) [e^{−iφ} τ / λ²
#       + ν/(2 − ν) e^{iφ} (3a − ω) τ̄ / (a (a − ω)²)] ρ₀ dρ₀ dφ₀,
# λ the distance from the front point to the point of the face, ω = ρ₀ e^{i(φ−φ₀)}
# (Kachanov and Laures 1989, eqs. 2.5 and 2.6, after Fabrikant, in the usual
# normalization K = lim √(2π s) σ). In polar coordinates (λ, ξ) about the front
# point, ξ measured from the inward radius, λ = a cos ξ (1 − cos t) maps the
# chord to t ∈ (0, π) and the weight √(a² − ρ₀²) ρ₀ dρ₀ dφ₀ / λ² to
# a cos ξ (1 + cos t) dt dξ, regular; with a − ω = λ e^{−iξ}, the second term of
# the bracket times λ² is ν/(2 − ν) e^{iφ} (2a + λ e^{−iξ}) τ̄ e^{2iξ} / a.
function _penny_front_sifs(t, a, ν, φ; rtol)
    R = _bounds_type(a)
    E = a * cis(φ)
    function integrand(ξ, s)
        λ = 2a * cos(ξ) * sin(s / 2)^2
        Q = E - λ * cis(φ + ξ)
        p, τ₁, τ₂ = t(real(Q), imag(Q))
        τ = complex(τ₁, τ₂)
        shear = cis(-φ) * τ + ν / (2 - ν) * cis(φ) * (2a + λ * cis(-ξ)) * conj(τ) * cis(2ξ) / a
        return a * cos(ξ) * (1 + cos(s)) * SVector(p, real(shear), imag(shear))
    end
    inner(ξ) = first(quadgk(s -> integrand(ξ, s), zero(R), R(π); rtol))
    K = first(quadgk(inner, -R(π) / 2, R(π) / 2; rtol)) / (R(π)^(3 // 2) * sqrt(a))
    return K
end

"""
    sif(cracks, C₀::TensISO{4,3}, Σ; angles = (0:11) .* (π / 6), rtol = 1e-8)

Stress intensity factors of interacting circular cracks of an isotropic solid
of stiffness `C₀` under the remote stress `Σ`, by the method of average
tractions of [kachanovIJF1989](@citet). `cracks` lists `center => crack` pairs,
each crack a circular [`EllipticCrack`](@ref) ([`PennyCrack`](@ref)) placed at
`center`, a point of the solid; its frame ``(\\underline e_1, \\underline e_2,
\\underline n)`` is that of the crack.

Crack ``k`` carries the traction ``\\boldsymbol\\Sigma\\cdot\\underline n_k`` and the
tractions that the faces of the other cracks send onto its plane; each crack
``j`` sending the field of its *mean* traction ``\\langle\\underline t_j\\rangle``,
the means solve

```math
\\langle\\underline t_k\\rangle = \\boldsymbol\\Sigma\\cdot\\underline n_k
  + \\sum_{j \\neq k} \\boldsymbol\\Lambda_{kj}\\cdot\\langle\\underline t_j\\rangle ,
```

``\\boldsymbol\\Lambda_{kj}`` the mean over crack ``k`` of the traction that crack ``j``
creates under a unit uniform load (Fabrikant's fields of a circular crack). The
non-uniform traction over crack ``k`` then gives its factors along the front
by the integrals of a circular crack under any traction
([theory](@ref th-interacting-penny)). Each entry of the result holds
`angles` (``\\varphi``, from ``\\underline e_1`` of the crack), `K_I`, `K_II`,
`K_III` at those angles, read on ``(\\underline n, \\underline\\nu,
\\underline\\tau)``, ``\\underline\\nu`` the outward normal to the front and
``\\underline\\tau = \\underline n\\times\\underline\\nu``, and `traction`, the mean
traction ``(p, \\tau_1, \\tau_2)`` in the frame of the crack. Numbers and dual
numbers; one crack gives the factors of an isolated one.
"""
function sif(cracks::AbstractVector{<:Pair}, C₀::TensND.TensISO{4, 3}, Σ::TensND.AbstractTens{2, 3}; angles = (0:11) .* (π / 6), rtol::Real = 1.0e-8)
    ν = last(TensND.E_nu(C₀))
    pennies = [_placed(first(c), last(c)) for c in cracks]
    S = SMatrix{3, 3}(TensND.canonical_components(Σ))
    N = length(pennies)
    remote = [_frame_traction(k, S) for k in pennies]
    T = mapreduce(k -> eltype(k.c), promote_type, pennies; init = promote_type(eltype(S), typeof(ν)))
    # Λ by 3×3 blocks, Λ_kj sent by crack j onto crack k; none onto itself.
    blocks = [j == k ? zero(SMatrix{3, 3, T}) : _transmission(pennies[j], pennies[k], ν; rtol) for k in 1:N, j in 1:N]
    Λ = reduce(vcat, [reduce(hcat, map(Matrix, blocks[k, :])) for k in 1:N])   # dynamic: N varies
    m = (I - Λ) \ reduce(vcat, remote)
    means = [SVector(m[3k - 2], m[3k - 1], m[3k]) for k in 1:N]
    return map(1:N) do k
        pk = pennies[k]
        t(x, y) = remote[k] + sum((_traction_from(pennies[j], pk, pk.c + pk.R * SVector(x, y, zero(x)), ν, means[j]) for j in 1:N if j != k); init = zero(remote[k]))
        Ks = [_penny_front_sifs(t, pk.a, ν, φ; rtol) for φ in angles]
        (angles = collect(angles), K_I = getindex.(Ks, 1), K_II = getindex.(Ks, 2), K_III = getindex.(Ks, 3), traction = means[k])
    end
end

# =============================================================================
#  interface_transfer.jl — interface transfer matrices for
#  `LayeredSphere`.
#
#  For each interface type, both the bulk (2×2) and shear (4×4) jump
#  matrices are provided.  The perfect-interface limit is the identity;
#  spring and membrane interfaces act in complementary "primal / dual"
#  directions (primal = displacement discontinuous, traction continuous;
#  dual = displacement continuous, traction discontinuous).
# =============================================================================

# ── Bulk (2×2) interface transfer matrices ──────────────────────────────────
#
# State vector: s = (u_r, σ_rr).
#
#   PerfectInterface    : J = I
#   SpringInterface     : J = [1  1/kn ; 0  1]    (bulk uses kn only;
#                                                  kn is a STIFFNESS)
#   MembraneInterface   : J = [1   0 ; 4κs/r²  1] (bulk uses κs only)
#   (Thermal analogs live in `conductivity.jl`.)

"""
    _bulk_interface_T(intf, κ, μ, r) -> Matrix(2×2)

Return the 2×2 jump matrix for the **bulk** (spherical, mode ``Y_0``)
state vector ``(u_r, \\sigma_{rr})`` at the interface of type `intf` located at
radius ``r`` between layers of moduli ``(k, \\mu)`` and ``(k^+, \\mu^+)``.  Only
the interface parameters and the radius enter the bulk jump; the
adjacent layer moduli are provided for type promotion.
"""
function _bulk_interface_T end

# Perfect interface — identity.
function _bulk_interface_T(::PerfectInterface, κ, μ, r)
    T = promote_type(typeof(κ), typeof(μ), typeof(r))
    return T[one(T) zero(T); zero(T) one(T)]
end

# Spring: primal (displacement jump), bulk uses kn only.
function _bulk_interface_T(intf::SpringInterface, κ, μ, r)
    T = promote_type(eltype(intf), typeof(κ), typeof(μ), typeof(r))
    sn, _ = spring_compliances(intf)
    return T[one(T) T(sn); zero(T) one(T)]
end

# Surface-elastic membrane: dual (traction jump), bulk uses κs only.
function _bulk_interface_T(intf::MembraneInterface, κ, μ, r)
    T = promote_type(eltype(intf), typeof(κ), typeof(μ), typeof(r))
    Tr = T(r)
    Tr² = Tr * Tr
    return T[one(T) zero(T); 4 * T(intf.κs) / Tr² one(T)]
end

# ── Shear (4×4) interface transfer matrices ──────────────────────────────────
#
# State vector: S = (U, V, σ_rr, σ_rθ).
# These are imposed at the radius r_k of the interface.  Perfect = I.
#
# For SpringInterface the displacement components jump while tractions are
# continuous.  `kn`, `kt` are STIFFNESSES, so the jump carries their inverse:
#   U⁺ = U⁻ + σ_rr⁻ / kn
#   V⁺ = V⁻ + σ_rθ⁻ / kt
# In matrix form:
#   J = [ 1  0  1/kn  0   ;
#         0  1  0     1/kt;
#         0  0  1     0   ;
#         0  0  0     1   ]
#
# For MembraneInterface the traction components jump:
#   σ_rr⁺ = σ_rr⁻  +  f1(κs, μs, r) · U  +  f2(κs, μs, r) · V
#   σ_rθ⁺ = σ_rθ⁻  +  f3(κs, μs, r) · U  +  f4(κs, μs, r) · V
# The exact coefficients come from the divergence of the 2D surface
# stress on a sphere for the `Y₂`-mode (surface-elasticity model with
# both dilatation and shear surface stiffness).  In matrix form J is a
# 4×4 block-triangular with the linear combination in the lower-left
# 2×2 block.

# The identity, built from `one(T)`. `Matrix{T}(I, n, n)` converts the Booleans
# of `I` to `T`, which for SymPy gives the logical atoms `True` and `False`:
# they refuse to multiply, and the deviatoric recurrence of a sphere with an
# imperfect interface failed on symbolic moduli.
@inline _eye(::Type{T}, n::Int) where {T} = T[i == j ? one(T) : zero(T) for i in 1:n, j in 1:n]

"""
    _shear_interface_T(intf, κ, μ, r) -> Matrix(4×4)

Return the 4×4 jump matrix for the **shear** (deviatoric, mode ``Y_2``)
state vector ``(U, W, \\sigma_{rr}, \\sigma_{r\\theta})`` at the interface at
radius ``r``.
"""
function _shear_interface_T end

function _shear_interface_T(::PerfectInterface, κ, μ, r)
    T = promote_type(typeof(κ), typeof(μ), typeof(r))
    return _eye(T, 4)
end

function _shear_interface_T(intf::SpringInterface, κ, μ, r)
    T = promote_type(eltype(intf), typeof(κ), typeof(μ), typeof(r))
    M = _eye(T, 4)
    # State order: (U, W, σ_rr, σ_rθ).  U jumps by σ_rr/kn, W by σ_rθ/kt.
    sn, st = spring_compliances(intf)
    M[1, 3] = T(sn)
    M[2, 4] = T(st)
    return M
end

function _shear_interface_T(intf::MembraneInterface, κ, μ, r)
    T = promote_type(eltype(intf), typeof(κ), typeof(μ), typeof(r))
    M = _eye(T, 4)
    κs = T(intf.κs); μs = T(intf.μs)
    Tr = T(r)
    inv_r² = one(T) / (Tr * Tr)
    # Gurtin-Murdoch surface elasticity, Y₂-harmonic traction jump on a
    # sphere of radius r.  From the generalized Young-Laplace balance
    # [σ·n] = −divₛ σˢ with σˢ = λₛ(trₛ ε)𝟏 + 2μₛεˢ and the surface strains
    # of u_r = U P₂, u_θ = W dP₂/dθ (derived symbolically, see the theory
    # page).  In MFH's `κs = λₛ + μₛ` convention (matching Echoes' `ks`):
    #   [σ_rr] = ( 4κs U − 12κs W) / r²
    #   [σ_rθ] = (−2κs U + (6κs + 4μs) W) / r²
    M[3, 1] = 4 * κs * inv_r²
    M[3, 2] = -12 * κs * inv_r²
    M[4, 1] = -2 * κs * inv_r²
    M[4, 2] = (6 * κs + 4 * μs) * inv_r²
    return M
end

# ── Public entry ─────────────────────────────────────────────────────────────
#
# One name for the three kernels, the loading mode selecting the state vector
# by dispatch.  The wrappers add nothing to the kernels the solver calls
# directly, so the solver's path and its allocations are unchanged.

"""
    interface_transfer(intf, κ, μ, r, ::Val{:spherical}) -> Matrix(2×2)
    interface_transfer(intf, κ, μ, r, ::Val{:deviatoric}) -> Matrix(4×4)
    interface_transfer(intf, k, r[, n = 1]) -> Matrix(2×2)

Transfer matrix ``\\boldsymbol{J}`` of the interface `intf` of a layered sphere at
the radius `r`: the state just outside the interface is ``\\boldsymbol{J}`` times
the state just inside,

```math
X(r^+) = \\boldsymbol{J}\\,X(r^-).
```

The state ``X`` is the one the solver carries across the layers, without the
factor ``r`` on the tractions:

| Mode | Call | State ``X`` |
|:--|:--|:--|
| spherical (``Y_0``) | `Val(:spherical)` | ``(u_r,\\ \\sigma_{rr})`` |
| deviatoric (``Y_2``) | `Val(:deviatoric)` | ``(U,\\ W,\\ \\sigma_{rr},\\ \\sigma_{r\\theta})`` |
| conduction, degree `n` | no mode | ``(\\hat T,\\ \\hat q_n)`` |

In the deviatoric mode the radial functions are those of
``u_r = U\\,P_2``, ``u_\\theta = W\\,\\mathrm{d}P_2/\\mathrm{d}\\theta`` and of the
tractions ``\\sigma_{rr}``, ``\\sigma_{r\\theta}`` they generate. In conduction,
``\\hat T`` is the radial function of the temperature of the harmonic of degree `n`
(`n = 1` for a uniform gradient) and ``\\hat q_n = -k\\,\\partial_r\\hat T`` that of
the outward normal flux.

`κ`, `μ` (`k` in conduction) are the moduli of the layer on the inner side. No
jump depends on them: they only enter the element type of the result, which is
the promotion of that of `intf`, of `κ`, `μ` and of `r`. The matrix is built
with `one` and `zero` of that type, so that it carries `ForwardDiff.Dual` and
symbolic numbers.

  - [`PerfectInterface`](@ref): the identity.
  - [`SpringInterface`](@ref): the displacements jump by the compliances times the
    tractions, ``[\\![U]\\!] = s_n\\,\\sigma_{rr}``, ``[\\![W]\\!] = s_t\\,\\sigma_{r\\theta}``
    (the spherical mode uses ``s_n`` only).
  - [`MembraneInterface`](@ref): the tractions jump by the surface stress,
    ``4\\kappa^{\\mathrm s}/r^2`` times ``u_r`` in the spherical mode.
  - [`KapitzaInterface`](@ref): ``[\\![\\hat T]\\!] = -\\rho\\,\\hat q_n``.
  - [`SurfaceConductiveInterface`](@ref): ``[\\![\\hat q_n]\\!] = -n(n+1)\\,k^{\\mathrm s}\\,\\hat T/r^2``.

The jumps are derived in
[Layered sphere, section 4](@ref th-layered-sphere-interfaces).

```jldoctest
julia> using MeanFieldHomogenization

julia> interface_transfer(PerfectInterface(), 1.0, 1.0, 0.5, Val(:spherical)) == [1.0 0.0; 0.0 1.0]
true

julia> interface_transfer(PerfectInterface(), 1.0, 1.0, 0.5, Val(:deviatoric)) == [i == j for i in 1:4, j in 1:4]
true
```
"""
function interface_transfer end

interface_transfer(intf::AbstractInterface, κ, μ, r, ::Val{:spherical}) =
    _bulk_interface_T(intf, κ, μ, r)

interface_transfer(intf::AbstractInterface, κ, μ, r, ::Val{:deviatoric}) =
    _shear_interface_T(intf, κ, μ, r)

interface_transfer(intf::AbstractInterface, k, r, n::Integer = 1) =
    _cond_interface_T(n, intf, k, r)

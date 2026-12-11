# =============================================================================
#  hill_alv_ti.jl: the aging Hill kernel of a spheroid, or of a circular
#  cylinder, against a transversely isotropic reference of the same axis n, at
#  order 4 and at order 2. The result is transversely isotropic about n.
#
#  In the frame (e_ρ, e_φ, n) of the direction ξ = sin θ e_ρ + cos θ n, the
#  acoustic operator of the reference splits into the block of (e_ρ, n) and the
#  scalar operator of e_φ, and the Green kernel Γ̃(ξ) = 𝑩 K̃⁻¹ 𝑩ᵀ into
#
#    * the reduced problem of the strains ξ ⊗ˢ (u_ρ e_ρ + u_n n), on the
#      orthonormal tensors b₁ = n ⊗ n, b₂ = (𝟏 − n ⊗ n)/√2,
#      d₁ = (e_ρ ⊗ e_ρ − e_φ ⊗ e_φ)/√2, g_ρ = √2 n ⊗ˢ e_ρ, where the reference
#      reads diag([c₁₁ c₁₂; c₂₁ c₂₂], c₅, c₆): `_TI_PSV`;
#    * the reduced problem of the strains ξ ⊗ˢ u_φ e_φ, on d₂ = √2 e_ρ ⊗ˢ e_φ and
#      g_φ = √2 n ⊗ˢ e_φ, where the reference reads diag(c₅, c₆): `_TI_SH`.
#
#  The weight of the mean depending on θ alone for a shape of axis n, the mean
#  over the azimuth is taken in closed form: (b₁, b₂) are invariant, (d₁, d₂)
#  and (g_ρ, g_φ) turn as vectors of angles 2φ and φ, so that the blocks
#  between them vanish and each pair leaves the half-sum of its two diagonal
#  terms. One quadrature in θ remains, by the kernel of `hill_alv_aniso.jl` on
#  the reduced problems, at the cost of one Volterra inverse of blocks of size 2
#  and one of size 1 per node. The reference may have c₁₂ ≠ c₂₁ (an operator
#  that is not major-symmetric): the result has six blocks.
#
#  Theory: docs/src/theory/viscoelasticity.md, section "Transversely isotropic
#  reference". Rests on `hill_alv_aniso.jl` and `direction_rules.jl`.
# =============================================================================

# The shapes of revolution, whose axis a transversely isotropic reference may share.
const _AxialShape = Union{
    Elasticity.Ellipsoid{3, <:Union{Elasticity.Spherical, Elasticity.Oblate, Elasticity.Prolate}},
    Elasticity.Cylinder{Elasticity.CircularCylindrical},
}

# The transversely isotropic classes an operator is stored in.
const _TI4Class = Union{TensTI{4, <:Any, 5}, TensTI{4, <:Any, 6}}
const _TI2Class = TensTI{2, <:Any, 2}

# 𝑩 = sin θ 𝑩ₛ + cos θ 𝑩_c of the two reduced problems of order 4 (rows b₁, b₂, d₁,
# g_ρ and columns u_ρ, u_n; rows d₂, g_φ and column u_φ), and of order 2 (rows
# e_ρ, n and a scalar column).
const _TI_PSV = (
    SMatrix{4, 2, Float64}(0, sqrt(0.5), sqrt(0.5), 0, 0, 0, 0, sqrt(0.5)),
    SMatrix{4, 2, Float64}(0, 0, 0, sqrt(0.5), 1, 0, 0, 0),
)
const _TI_SH = (SMatrix{2, 1, Float64}(sqrt(0.5), 0), SMatrix{2, 1, Float64}(0, sqrt(0.5)))
const _TI_ORDER2 = (SMatrix{2, 1, Float64}(1, 0), SMatrix{2, 1, Float64}(0, 1))

# Whether the axis of the class `c` is that of the shape.
_shares_axis(c::TensTI{4}, ell::Elasticity.Ellipsoid{3}) = Elasticity._ti_coaxial(c, ell)
_shares_axis(c::TensTI{2}, ell::Elasticity.Ellipsoid{3}) = Elasticity._ti_coaxial(_ti_class(Val(4), TensND.axis(c)), ell)
_shares_axis(c::TensTI, cyl::Elasticity.Cylinder) = TensND.isparallel(TensND.axis(c), TensND.tens_basis(cyl.basis, 1))

# The axis of a shape of revolution other than a sphere, as a vector (the one
# `_shares_axis` reads); none for any other shape.
_shape_axis(ell::Elasticity.Ellipsoid{3, Elasticity.Oblate}) = TensND.tens_basis(ell.basis, 3)
_shape_axis(ell::Elasticity.Ellipsoid{3, Elasticity.Prolate}) = TensND.tens_basis(ell.basis, 1)
_shape_axis(cyl::Elasticity.Cylinder{Elasticity.CircularCylindrical}) = TensND.tens_basis(cyl.basis, 1)
_shape_axis(geom) = nothing

"""
    _polar_directions(ell, n) -> Vector{Tuple{SVector{2, T}, Float64}}

The directions ``(\\sin\\theta, \\cos\\theta)`` (up to a factor) of
``\\boldsymbol{A}^{-1}\\cdot\\underline{\\zeta}`` in the meridian plane of the shape
of revolution `ell`, with the weights of the mean over ``\\zeta_n \\in [0, 1]``:
the `2n` nodes of [`_polar_rule`](@ref) for a spheroid, the single direction
normal to the axis for a circular cylinder.
"""
_polar_directions(ell::Elasticity.Ellipsoid{3, Elasticity.Oblate}, n::Int) = _polar_directions(ell.semi_axes[1], ell.semi_axes[3], n)
_polar_directions(ell::Elasticity.Ellipsoid{3, Elasticity.Prolate}, n::Int) = _polar_directions(ell.semi_axes[2], ell.semi_axes[1], n)
_polar_directions(ell::Elasticity.Ellipsoid{3, Elasticity.Spherical}, n::Int) = _polar_directions(ell.semi_axes[1], ell.semi_axes[1], n)
function _polar_directions(a_eq, a_pol, n::Int)
    z, s, w = _polar_rule(float(MFH_Core.primal(a_pol)) / float(MFH_Core.primal(a_eq)), n)
    return [(SVector(s[i] / a_eq, z[i] / a_pol), w[i]) for i in eachindex(z)]
end
_polar_directions(cyl::Elasticity.Cylinder{Elasticity.CircularCylindrical, T}, n::Int) where {T} = [(SVector(one(T), zero(T)), 1.0)]

# The matrix whose block at the instants (p, q) is diag(blocks[1][p, q], blocks[2][p, q], …),
# the blocks of the operators `blocks` being of sizes `sizes`.
function _stacked_blocks(blocks::Tuple, sizes::Tuple, n::Int)
    d = sum(sizes)
    T = mapreduce(eltype, promote_type, blocks)
    C = zeros(T, d * n, d * n)
    offset = 0
    for (B, m) in zip(blocks, sizes)
        for q in 1:n, p in q:n
            @views C[(d * (p - 1) + offset + 1):(d * (p - 1) + offset + m), (d * (q - 1) + offset + 1):(d * (q - 1) + offset + m)] .=
                B[_instant(m, p), _instant(m, q)]
        end
        offset += m
    end
    return C
end
# The operator of the rows and columns `rows` of each block of size `d` of `P`.
_sub_blocks(P::AbstractMatrix, d::Int, rows, n::Int) = P[[d * (p - 1) + r for p in 1:n for r in rows], [d * (p - 1) + r for p in 1:n for r in rows]]

"""
    _hill_kernel_ti(ell, R::VolterraOperator{<:_TI4Class}; rtol, nodes) -> VolterraOperator

The aging Hill kernel of the shape of revolution `ell` against the transversely
isotropic reference `R` of the same axis, in the transversely isotropic class
of six blocks.
"""
function _hill_kernel_ti(ell, R::VolterraOperator{<:_TI4Class}; rtol::Real = _ALV_HILL_RTOL, nodes = nothing)
    n = length(R.grid)
    C₁₂, C₅, C₆ = R.blocks
    C_psv = _stacked_blocks((C₁₂, C₅, C₆), (2, 1, 1), n)
    directions = k -> _polar_directions(ell, k)
    dirs = directions(_node_count(nodes, C_psv, _TI_PSV, directions, rtol))
    P = _hill_kernel_general(C_psv, _TI_PSV, dirs)
    S = _hill_kernel_general(_stacked_blocks((C₅, C₆), (1, 1), n), _TI_SH, dirs)
    P₅ = (_sub_blocks(P, 4, 3, n) + _sub_blocks(S, 2, 1, n)) / 2
    P₆ = (_sub_blocks(P, 4, 4, n) + _sub_blocks(S, 2, 2, n)) / 2
    return VolterraOperator(_ti_class(Val(4), TensND.axis(R.class)), (_sub_blocks(P, 4, 1:2, n), P₅, P₆), R.grid)
end

"""
    _hill_kernel_order2_ti(ell, K::VolterraOperator{<:_TI2Class}; rtol, nodes) -> VolterraOperator

The order-2 counterpart of [`_hill_kernel_ti`](@ref): the acoustic operator is
the scalar ``\\sin^2\\theta\\,k_t + \\cos^2\\theta\\,k_n``, and the mean over the
azimuth of ``\\underline{\\xi}\\otimes\\underline{\\xi}`` leaves
``\\tfrac12\\sin^2\\theta`` on the transverse block and ``\\cos^2\\theta`` on the
axial one.
"""
function _hill_kernel_order2_ti(ell, K::VolterraOperator{<:_TI2Class}; rtol::Real = _ALV_HILL_RTOL, nodes = nothing)
    n = length(K.grid)
    C = _stacked_blocks(K.blocks, (1, 1), n)
    directions = k -> _polar_directions(ell, k)
    P = _hill_kernel_general(C, _TI_ORDER2, directions(_node_count(nodes, C, _TI_ORDER2, directions, rtol)))
    return VolterraOperator(K.class, (_sub_blocks(P, 2, 1, n) / 2, _sub_blocks(P, 2, 2, n)), K.grid)
end

# The entry of `hill_alv.jl` off the isotropic class, for a shape of revolution.
_hill_operator_off_iso(ell::_AxialShape, R::VolterraOperator{<:_TI4Class}, M::AbstractMatrix; kw...) =
    _shares_axis(R.class, ell) ? _hill_kernel_ti(ell, R; kw...) : _hill_operator_aniso(ell, R, M, Val(4); kw...)

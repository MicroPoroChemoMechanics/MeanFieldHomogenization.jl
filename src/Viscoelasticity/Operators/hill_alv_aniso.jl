# =============================================================================
#  hill_alv_aniso.jl: the aging Hill kernel against a reference of any
#  anisotropy, at order 4 (elasticity) and at order 2 (conduction), in space,
#  in the plane and for an infinite cylinder.
#
#  With 𝑩(ξ) the matrix of u ↦ ξ ⊗ˢ u (Kelvin-Mandel rows) at order 4 and the
#  column ξ at order 2, the acoustic operator of the reference ℂ̃⁰ and the
#  Green kernel in the direction ξ are
#
#      K̃(ξ) = 𝑩(ξ)ᵀ ℂ̃⁰ 𝑩(ξ),        Γ̃(ξ) = 𝑩(ξ) K̃(ξ)⁻¹ 𝑩(ξ)ᵀ,
#
#  the products acting instant by instant and the inverse being that of
#  Volterra, and the Hill kernel is the mean of Γ̃ over the directions
#  ξ = 𝑨⁻¹·ζ of `direction_rules.jl`. 𝑩 is linear in ξ, 𝑩(ξ) = Σᵢ ξᵢ 𝑩ᵢ, so that
#
#      K̃(ξ) = Σ_{i≤l} ξᵢ ξₗ M̃ᵢₗ,       ℙ̃ = Σ_{i,l} 𝑩ᵢ Z̃ᵢₗ 𝑩ₗᵀ,   Z̃ᵢₗ = ⟨ξᵢ ξₗ K̃(ξ)⁻¹⟩:
#
#  the matrices M̃ᵢₗ are assembled once, and each direction costs one Volterra
#  inverse (blocks of size 3 in space, 2 in the plane, 1 at order 2) and a few
#  sums of matrices. The number of directions is chosen on the instantaneous
#  blocks, whose Hill tensors are elastic and cost a 3×3 inverse each.
#
#  The quadrature compares numbers: the reference and the shape are numeric,
#  dual numbers included.
#  Theory: docs/src/theory/viscoelasticity.md, section "Anisotropic reference".
#  Rests on `volterra_inverse!` and `direction_rules.jl`.
# =============================================================================

# The dimension of the space of an inclusion.
_inclusion_dim(::MFH_Core.AbstractEllipsoidalInclusion{D}) where {D} = D

"""
    _strain_matrix(Val(order), ξ) -> SMatrix

At order 4, the matrix of ``\\underline{u} \\mapsto \\underline{\\xi}
\\stackrel{s}{\\otimes} \\underline{u}``, from the components of
``\\underline{u}`` to the Kelvin-Mandel components of the strain; at order 2,
the column of ``\\underline{\\xi}`` (``u \\mapsto u\\,\\underline{\\xi}``, the
gradient of a scalar).
"""
function _strain_matrix(::Val{4}, ξ::SVector{3, T}) where {T}
    x, y, z = ξ / sqrt(T(2))
    o = zero(T)
    return SMatrix{6, 3, T}(ξ[1], o, o, o, z, y, o, ξ[2], o, z, o, x, o, o, ξ[3], y, x, o)
end
function _strain_matrix(::Val{4}, ξ::SVector{2, T}) where {T}
    x, y = ξ / sqrt(T(2))
    o = zero(T)
    return SMatrix{3, 2, T}(ξ[1], o, y, o, ξ[2], x)
end
_strain_matrix(::Val{2}, ξ::SVector{D, T}) where {D, T} = SMatrix{D, 1, T}(ξ)

# The strain matrices 𝑩ᵢ of the vectors of the canonical basis.
_strain_matrices(order::Val, ::Val{D}) where {D} =
    ntuple(i -> _strain_matrix(order, SVector{D, Float64}(ntuple(==(i), Val(D)))), Val(D))

# The pairs (i, l), i ≤ l, of the products ξᵢ ξₗ.
_direction_pairs(::Val{D}) where {D} = [(i, l) for l in 1:D for i in 1:l]

# The rows (or columns) of the block of size m at instant p.
@inline _instant(m::Int, p::Int) = (m * (p - 1) + 1):(m * p)

"""
    _hill_kernel_aniso(ell, C, Val(order); rtol, nodes) -> Matrix

The aging Hill kernel of the inclusion `ell` against the reference of
relaxation matrix `C` (lower block triangular, blocks of Kelvin-Mandel
matrices at order 4, of components at order 2), of any anisotropy. `nodes` is
the number of nodes of the rule over the directions; left to `nothing`, it is
chosen for the relative accuracy `rtol` ([`_node_count`](@ref)).
"""
function _hill_kernel_aniso(ell, C::AbstractMatrix, order::Val; rtol::Real = _ALV_HILL_RTOL, nodes = nothing)
    Bs = _strain_matrices(order, Val(_inclusion_dim(ell)))
    d = size(first(Bs), 1)
    size(C, 1) == size(C, 2) && size(C, 1) % d == 0 || throw(
        DimensionMismatch(
            "the relaxation matrix of the reference of a $(nameof(typeof(ell))) has blocks of size $d; " *
                "its size is $(size(C))"
        )
    )
    return _directional_mean(C, Bs, n -> _alv_directions(ell, n), rtol, nodes)
end

# The mean of Γ̃ over the directions `directions(n)`, n given or chosen.
_directional_mean(C, Bs, directions::F, rtol, nodes) where {F} =
    _hill_kernel_general(C, Bs, directions(_node_count(nodes, C, Bs, directions, rtol)))

"""
    _node_count(nodes, C, Bs, directions, rtol) -> Int

The number of nodes of the rule: `nodes` when it is given; otherwise the one
for which the elastic Hill tensors of the instantaneous moduli (the diagonal
blocks of `C`) have converged to `rtol`. They cost a small inverse per
direction where the kernel costs a Volterra inverse, and the error of the
kernel follows theirs: its ratio to theirs stays below 3 on the aging laws and
the shapes of `test_hill_alv_aniso.jl`, which `_select_nodes` covers.
"""
_node_count(n::Integer, C, Bs, directions, rtol) = Int(n)
function _node_count(::Nothing, C, Bs, directions::F, rtol) where {F}
    Cs = _instantaneous_blocks(C, Val(size(first(Bs), 1)))
    return _select_nodes(n -> _hill_instantaneous(Cs, Bs, _primal_directions(directions(n))), rtol)
end

# The directions of a rule as numbers, whatever the shape carries.
_primal_directions(dirs) = map(((ξ, w),) -> (map(x -> float(MFH_Core.primal(x)), ξ), w), dirs)

# The values of the diagonal blocks of `C`: the instantaneous moduli.
_instantaneous_blocks(C::AbstractMatrix, ::Val{d}) where {d} =
    [SMatrix{d, d, Float64}(map(MFH_Core.primal, view(C, _instant(d, p), _instant(d, p)))) for p in 1:(size(C, 1) ÷ d)]

# 𝑩(ξ) = Σᵢ ξᵢ 𝑩ᵢ.
@inline _strain(Bs::NTuple{D, SMatrix}, ξ::SVector{D}) where {D} = mapreduce(*, +, ξ, Bs)

# The elastic Hill tensors of the moduli `Cs`, by the rule `dirs`.
function _hill_instantaneous(Cs::Vector{<:SMatrix}, Bs::NTuple{D, SMatrix}, dirs::Vector{Tuple{SVector{D, Float64}, Float64}}) where {D}
    P = zero.(Cs)
    for (ξ, w) in dirs
        B = _strain(Bs, ξ)
        Bᵀ = transpose(B)
        for p in eachindex(Cs)
            P[p] += w * (B * inv(Bᵀ * Cs[p] * B) * Bᵀ)
        end
    end
    return P
end

"""
    _hill_kernel_general(C, Bs, dirs) -> Matrix

The mean over the directions `dirs` (components and weights) of
``\\widetilde{\\boldsymbol{\\Gamma}}(\\underline{\\xi}) = \\boldsymbol{B}\\,
(\\boldsymbol{B}^{T}\\,\\widetilde{\\mathbb{C}}\\,\\boldsymbol{B})^{-1}\\,\\boldsymbol{B}^{T}``,
``\\boldsymbol{B} = \\sum_i \\xi_i\\,\\boldsymbol{B}_i`` built on the matrices `Bs` and
the inverse being that of Volterra.
"""
function _hill_kernel_general(
        C::AbstractMatrix, Bs::NTuple{D, SMatrix}, dirs::Vector{Tuple{SVector{D, Tξ}, Float64}}
    ) where {D, Tξ}
    d, m = size(first(Bs))
    n = size(C, 1) ÷ d
    T = promote_type(eltype(C), Tξ)
    pairs = _direction_pairs(Val(D))
    Ms = [_acoustic_part(C, Bs[i], Bs[l], n) for (i, l) in pairs]
    Zs = [zeros(T, m * n, m * n) for _ in pairs]
    K = zeros(T, m * n, m * n)
    X, W = similar(K), similar(K)
    for (ξ, w) in dirs
        fill!(K, zero(T))
        for (M, (i, l)) in zip(Ms, pairs)
            axpy!(ξ[i] * ξ[l], M, K)
        end
        _acoustic_inverse!(X, K, W, Val(m))
        for (Z, (i, l)) in zip(Zs, pairs)
            axpy!(w * ξ[i] * ξ[l], X, Z)
        end
    end
    P = zeros(T, d * n, d * n)
    for (Z, (i, l)) in zip(Zs, pairs)
        _add_sandwich!(P, Bs[i], Z, Bs[l], n)
        i == l || _add_sandwich!(P, Bs[l], Z, Bs[i], n)
    end
    return P
end

# X̃ = K̃⁻¹ in the sense of Volterra, the blocks of K̃ being of size m: the acoustic
# tensors on the diagonal are inverted as static matrices, as `_hill_instantaneous`
# inverts them.
_acoustic_inverse!(X, K, W, ::Val{1}) = volterra_inverse!(X, K; block_size = 1)
_acoustic_inverse!(X, K, W, ::Val{m}) where {m} =
    _volterra_inverse_halving!(fill!(X, zero(eltype(X))), K, m, W, A -> inv(SMatrix{m, m}(A)))

# M̃ᵢₗ: the block (p, q) is 𝑩ᵢᵀ C̃ₚ_q 𝑩ₗ, plus 𝑩ₗᵀ C̃ₚ_q 𝑩ᵢ when i ≠ l, so that
# K̃(ξ) = Σ_{i≤l} ξᵢ ξₗ M̃ᵢₗ.
function _acoustic_part(C::AbstractMatrix{T}, Bᵢ::SMatrix{d, m}, Bₗ::SMatrix{d, m}, n::Int) where {T, d, m}
    M = zeros(T, m * n, m * n)
    Bᵢᵀ, Bₗᵀ = transpose(Bᵢ), transpose(Bₗ)
    for q in 1:n, p in q:n
        Cₚ = _block_entry(C, Val(d), p, q)
        M[_instant(m, p), _instant(m, q)] .= Bᵢ === Bₗ ? Bᵢᵀ * Cₚ * Bᵢ : Bᵢᵀ * Cₚ * Bₗ + Bₗᵀ * Cₚ * Bᵢ
    end
    return M
end

# P̃ += 𝑩ᵢ Z̃ 𝑩ₗᵀ, block by block.
function _add_sandwich!(P::AbstractMatrix, Bᵢ::SMatrix{d, m}, Z::AbstractMatrix, Bₗ::SMatrix{d, m}, n::Int) where {d, m}
    Bₗᵀ = transpose(Bₗ)
    for q in 1:n, p in q:n
        @views P[_instant(d, p), _instant(d, q)] .+= Bᵢ * _block_entry(Z, Val(m), p, q) * Bₗᵀ
    end
    return P
end

# The Hill kernel against a reference off the isotropic class, of full matrix `M`,
# as a dense operator of the order and of the space of the reference.
_hill_operator_aniso(ell, R::VolterraOperator, M::AbstractMatrix, order::Val{O}; kw...) where {O} =
    VolterraOperator(DenseClass{O, _space_dim(R.class)}(), (_hill_kernel_aniso(ell, M, order; kw...),), R.grid)

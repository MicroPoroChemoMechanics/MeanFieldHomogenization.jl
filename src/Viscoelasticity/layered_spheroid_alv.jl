# =============================================================================
#  layered_spheroid_alv.jl — the confocal layered spheroid in aging linear
#  viscoelasticity (order 4), its layers isotropic and its interfaces perfect.
#
#  It rests on two results, both on the theory pages:
#
#  * Papkovich–Neuber holds for an aging isotropic solid with the Poisson
#    kernel ν^R of each layer in place of ν (theory/papkovich_neuber_alv.md):
#    the displacement of a mode is u = U(ν^R)∘a, U affine in ν, and its
#    traction σ·e_q = 2μ∘(H − 2ν^R)^{-1}∘Q(ν^R)∘a, Q quadratic in ν, `a` the
#    history of the amplitude. Functions of the single kernel ν^R of a layer
#    commute, so no ordering is left to choose inside a layer.
#
#  * The elastic matching blocks of `LayeredSpheroids._elastic_block`, taken
#    with 2μ = 1, are exactly U(ν) and Q(ν)/(1 − 2ν) (checked in the tests):
#    sampling them at three values of ν gives the coefficients of the two
#    polynomials, and no field formula is restated here.
#
#  Each coefficient matrix then multiplies an n × n Volterra matrix (the
#  powers of ν^R, premultiplied by 2μ∘(H − 2ν^R)^{-1} on the traction rows).
#  The matching system is lower triangular in time; it is solved by forward
#  substitution, one least-squares solve of the size of the elastic system per
#  instant, with the elastic column scaling and the same dropped columns.
#  The average strain of a layer is the elastic surface moment, affine in ν
#  as the displacement is, applied the same way.
# =============================================================================

const _LSph = LayeredSpheroids

# The values of Poisson's ratio at which the elastic blocks are sampled: any
# three distinct values away from 1/2 identify a quadratic exactly.
_ν_samples(::Type{T}) where {T} = (zero(T), one(T) / 4, -one(T) / 2)

# The coefficients (c₀, c₁, c₂) of c₀ + c₁ν + c₂ν², from its values at `νs`.
function _quadratic_coefficients(vals, νs)
    V = [one(ν) * ν^k for ν in νs, k in 0:2]
    W = inv(V)
    return ntuple(k -> sum(W[k, i] .* vals[i] for i in 1:3), 3)
end

# ν^R and the traction factor 2μ∘(H − 2ν^R)^{-1} of a layer of Volterra
# matrices (M_κ, M_μ), with the powers of ν^R that the polynomials need:
# (H + ν^R)∘J_E = (2μ)^{-1} with J_E = [(3k)^{-1} + 2(2μ)^{-1}]/3.
function _poisson_kernels_alv(Mκ::AbstractMatrix, Mμ::AbstractMatrix)
    inv1(M) = volterra_inverse(M; block_size = 1)
    Id = Matrix{eltype(Mμ)}(I, size(Mμ)...)
    S_μ = inv1(2 .* Mμ)
    J_E = (inv1(3 .* Mκ) .+ 2 .* S_μ) ./ 3
    Nu = S_μ * inv1(J_E) - Id
    Nu2 = Nu * Nu
    L = 2 .* Mμ * inv1(Id - 2 .* Nu)
    return (; disp = (Id, Nu, Nu2), trac = (L, L * Nu, L * Nu2), Nu)
end

# The ν-coefficients of the matching block of one region at the interface q:
# displacement rows U(ν) and traction rows (1 − 2ν)·t(ν), 2μ = 1.
function _region_coefficients(groups, regs, q, c, ϕ₀, xg, wg, tdegs, ::Type{T}) where {T}
    νs = _ν_samples(real(T))
    nt = length(tdegs)
    Ms = map(ν -> first(_LSph._elastic_block(groups, regs, q, c, one(real(T)) / 2, ν, ϕ₀, xg, wg, tdegs, T)), νs)
    du, tr = 1:(3nt), (3nt + 1):(6nt)
    return (;
        disp = _quadratic_coefficients([M[du, :] for M in Ms], νs),
        trac = _quadratic_coefficients([(1 - 2ν) .* M[tr, :] for (M, ν) in zip(Ms, νs)], νs),
        du, tr,
    )
end

# The remote amplitudes as Volterra operators of the matrix: the elastic ones
# with 2μ₀ = 1 are R(ν₀)/(1 − 2ν₀), R quadratic, k₀ = (1 + ν₀)/(3(1 − 2ν₀)).
function _remote_operators_alv(case, c, args, ops₀, ::Type{T}) where {T}
    νs = _ν_samples(real(T))
    half = one(real(T)) / 2
    samples = map(νs) do ν
        _LSph._case_remote(case, c, (1 + ν) / (3 * (1 - 2ν)), half, args...)
    end
    keys_ = first.(first(samples))
    Id, Nu, Nu2 = ops₀.disp
    D = volterra_inverse(Id - 2 .* Nu; block_size = 1)
    return map(eachindex(keys_)) do e
        r = _quadratic_coefficients([(1 - 2ν) * last(s[e]) for (s, ν) in zip(samples, νs)], νs)
        keys_[e] => D * (r[1] .* Id .+ r[2] .* Nu .+ r[3] .* Nu2)
    end
end

# The terms of the time-discrete matching system that one region brings at one
# interface: the rows and columns each fills, its coefficient matrix and the
# Volterra matrix it multiplies.
function _region_terms(coef, rows, cols, ops, sgn)
    return vcat(
        [(rows = rows[coef.du], cols = cols, P = sgn .* coef.disp[k], V = ops.disp[k]) for k in 1:3],
        [(rows = rows[coef.tr], cols = cols, P = sgn .* coef.trac[k], V = ops.trac[k]) for k in 1:3],
    )
end

"""
    _spheroid_unit_solution_alv(s, C0_law, times; D, ngauss, ϕ₀) -> NamedTuple

Amplitude histories of the six elementary problems of an aging layered
spheroid under unit Volterra remote strains, with what the averages need.
"""
function _spheroid_unit_solution_alv(
        s::LayeredSpheroid{T, N, Q}, C0_law::_ALVReference, times::AbstractVector{<:Real};
        D::Int = _LSph._default_degrees(s), ngauss::Int = 0, ϕ₀ = 0.37,
    ) where {T, N, Q}
    for ℓ in 1:N
        layer_interface(s, ℓ) isa PerfectInterface || throw(
            ArgumentError(
                "aging layered spheroid: the interfaces must be perfect; got " *
                    "$(nameof(typeof(layer_interface(s, ℓ)))) at the interface $ℓ"
            )
        )
    end
    isapprox(s.axis[3], one(T); atol = sqrt(eps(float(real(T))))) || throw(
        ArgumentError(
            "aging layered spheroid: the elementary problems are written about ê₃; " *
                "got axis = $(s.axis). Build with the default axis and rotate the result."
        )
    )
    n = length(times)
    layers, Mκ₀, Mμ₀ = _bulk_layer_moduli_alv(s, C0_law, times)
    Tp = promote_type(
        T, Q, eltype(Mκ₀), eltype(Mμ₀), typeof(ϕ₀),
        ntuple(k -> eltype(layers[k][1]), N)..., ntuple(k -> eltype(layers[k][2]), N)...
    )
    ops = ntuple(k -> _poisson_kernels_alv(layers[k]...), N)
    ops₀ = _poisson_kernels_alv(Mκ₀, Mμ₀)
    xg, wg = _LSph.QuadGK.gauss(_LSph._quad_eltype(Tp), ngauss > 0 ? ngauss : 6D + 12)
    tdegs = collect(0:(2D + 1))
    nrow_i = 6 * length(tdegs)
    regs = _LSph._regions(N)

    loads = _LSph._basis_loadings(real(Tp))
    sols = map(loads) do (case, args, E)
        groups = _LSph._case_groups(case, D)
        cols, offs = _LSph._region_columns(groups, regs)
        # Interface ℓ: the region inside with the kernels of layer ℓ, minus the
        # region outside with those of layer ℓ + 1, or of the matrix.
        terms = reduce(
            vcat, (
                vcat(
                    _region_terms(
                        _region_coefficients(groups, regs[ℓ], s.q[ℓ], s.c, ϕ₀, xg, wg, tdegs, Tp),
                        (nrow_i * (ℓ - 1) + 1):(nrow_i * ℓ), (offs[ℓ] + 1):offs[ℓ + 1], ops[ℓ], 1
                    ),
                    _region_terms(
                        _region_coefficients(groups, regs[ℓ + 1], s.q[ℓ], s.c, ϕ₀, xg, wg, tdegs, Tp),
                        (nrow_i * (ℓ - 1) + 1):(nrow_i * ℓ), (offs[ℓ + 1] + 1):offs[ℓ + 2],
                        ℓ < N ? ops[ℓ + 1] : ops₀, -1
                    ),
                ) for ℓ in 1:N
            )
        )
        # The remote field, a regular field of the matrix, on the outer interface.
        rows_N = (nrow_i * (N - 1) + 1):(nrow_i * N)
        rhs = zeros(Tp, nrow_i * N, n, n)
        for ((gi, deg), Aop) in _remote_operators_alv(case, s.c, args, ops₀, Tp)
            cr = _region_coefficients([groups[gi]], (:regular,), s.q[N], s.c, ϕ₀, xg, wg, tdegs, Tp)
            j = findfirst(==(deg), groups[gi].degrees)
            for (part, Vs) in ((cr.du, ops₀.disp), (cr.tr, ops₀.trac)), k in 1:3
                P = (part === cr.du ? cr.disp : cr.trac)[k][:, j]
                W = Vs[k] * Aop
                for t in 1:n, u in 1:t
                    @views rhs[rows_N[part], t, u] .+= P .* W[t, u]
                end
            end
        end
        # The columns dropped are those of the elastic solve at the first instant.
        A₁ = zeros(Tp, nrow_i * N, offs[end])
        foreach(term -> A₁[term.rows, term.cols] .+= term.V[1, 1] .* term.P, terms)
        keep = _LSph._kept_columns(case, groups, regs, offs, N, A₁)
        X = _forward_substitution_alv(terms, rhs, offs[end], keep, Tp)
        (; groups, cols, offs, X, E)
    end
    return (; sols, ops, Tp, n)
end

# Forward substitution in time of Σ_terms (P ⊗ V) X = rhs, X[:, t, s] the
# amplitudes at time t of the problem loaded at time s: one least-squares
# solve per instant, with the columns scaled as in elasticity.
function _forward_substitution_alv(terms, rhs, ncol, keep, ::Type{T}) where {T}
    nrow, n = size(rhs, 1), size(rhs, 2)
    X = zeros(T, ncol, n, n)
    for t in 1:n
        B = rhs[:, t, :]
        A = zeros(T, nrow, ncol)
        for term in terms
            @views A[term.rows, term.cols] .+= term.V[t, t] .* term.P
            t > 1 || continue
            H = sum(term.V[t, u] .* X[term.cols, u, :] for u in 1:(t - 1))
            @views B[term.rows, :] .-= term.P * H
        end
        X[keep, t, :] .= _LSph._equilibrated_solve(A[:, keep], B)
    end
    return X
end

# The average strain over the shell of layer ℓ (q_in < q ≤ q_out) of one
# problem, as six n × n Mandel components: Σ_j E_j(ν^R)∘X_j.
function _layer_strain_alv(sol, ℓ, q_out, q_in, c, ops, ::Type{T}) where {T}
    νs = _ν_samples(real(T))
    half = one(real(T)) / 2
    n = size(sol.X, 2)
    Y = [zeros(T, n, n) for _ in 1:6]
    for (i, col) in enumerate(sol.cols[ℓ])
        j = sol.offs[ℓ] + i
        Es = map(ν -> _LSph._avg_strain(sol.groups, [(col, one(T))], q_out, q_in, c, half, ν, T), νs)
        coef = _quadratic_coefficients([_mandel_vector(E) for E in Es], νs)
        Xj = sol.X[j, :, :]
        for (ck, Vk) in zip(coef, ops.disp)
            Y .+= ck .* Ref(Vk * Xj)
        end
    end
    return Y
end

# The Mandel components of a symmetric 3 × 3 matrix, in the order of TensND.
_mandel_vector(E) = mandel(TensND.Tens(TensND.SymmetricTensor{2, 3}((i, j) -> E[i, j])))

# The 6n × 6n time-major Volterra matrix of a concentration from its six
# responses Y[k][m] (load k, Mandel component m) to the six unit loads.
function _concentration_blocks_alv(Ys, loads, n, ::Type{T}) where {T}
    # The loads are canonical tensors (`_basis_loadings`), as the responses are.
    iX = inv(reduce(hcat, [collect(mandel(E)) for (_, _, E) in loads]))
    A = zeros(T, 6n, 6n)
    for t in 1:n, u in 1:n
        A[(6t - 5):(6t), (6u - 5):(6u)] .= [Ys[k][m][t, u] for m in 1:6, k in 1:6] * iX
    end
    return A
end

function _gradient_gradient_concentration_alv(
        ::Val{4}, s::LayeredSpheroid{T, N}, C0_law::_ALVReference, times::AbstractVector{<:Real};
        layer::Union{Nothing, Int} = nothing, external::Bool = layer === nothing,
        internal::Bool = false, kw...
    ) where {T, N}
    sol = _spheroid_unit_solution_alv(s, C0_law, times; kw...)
    return _spheroid_concentration_alv(s, sol, layer)
end

# The whole spheroid (layer = nothing) or one layer.
function _spheroid_concentration_alv(s::LayeredSpheroid{T, N}, sol, layer) where {T, N}
    layer === nothing || 1 ≤ layer ≤ N || throw(ArgumentError("layer $layer of a LayeredSpheroid of $N layers"))
    loads = _LSph._basis_loadings(real(sol.Tp))
    # The whole inclusion is the outer layer's surface moment from q = 1 (its
    # inner boundaries cancel through perfect interfaces).
    ℓ, q_in = _averaged_shell(s, layer)
    Ys = [_layer_strain_alv(p, ℓ, s.q[ℓ], q_in, s.c, sol.ops[ℓ], sol.Tp) for p in sol.sols]
    return _LSph._realify(_concentration_blocks_alv(Ys, loads, sol.n, sol.Tp), sol.Tp)
end

function _property_contribution_alv(
        ::Val{4}, s::LayeredSpheroid{T, N}, C0_law::_ALVReference, times::AbstractVector{<:Real};
        external::Bool = true, kw...
    ) where {T, N}
    sol = _spheroid_unit_solution_alv(s, C0_law, times; kw...)
    C₀ = _reference_relaxation_alv(C0_law, times)
    return sum(
        layer_volume_fraction(s, k) .*
            (
            (_trapezoidal_relaxation(_as_visco_law(layer_modulus(s, k)), times, 6) .- C₀) *
                _spheroid_concentration_alv(s, sol, k)
        ) for k in 1:N
    )
end

# The shell an average is taken over: the whole spheroid or one layer.
_averaged_shell(s::LayeredSpheroid{T, N}, ::Nothing) where {T, N} = (N, one(s.q[1]))
_averaged_shell(s::LayeredSpheroid, ℓ::Int) = (ℓ, ℓ == 1 ? one(s.q[1]) : s.q[ℓ - 1])

_gradient_gradient_concentration_alv(::Val{2}, s::LayeredSpheroid, args...; kw...) = _no_spheroid_conduction_alv()
_property_contribution_alv(::Val{2}, s::LayeredSpheroid, args...; kw...) = _no_spheroid_conduction_alv()
_no_spheroid_conduction_alv() = throw(
    ArgumentError(
        "aging conduction is not available for a LayeredSpheroid; its aging elasticity is " *
            "(a reference of order 4)"
    )
)

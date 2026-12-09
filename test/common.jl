# =============================================================================
#  common.jl: helpers shared by several test files.
#
#  A file that uses one of them starts with
#
#      isdefined(@__MODULE__, :rotate4) || include(joinpath(@__DIR__, "..", "common.jl"))
#
#  so that it runs alone as well as in the suite.
# =============================================================================

# Rotation of a fourth-order array written index by index: the reference the
# tensor operations of the package are compared with.
function rotate4(A, R)
    B = zeros(eltype(A), 3, 3, 3, 3)
    for a in 1:3, b in 1:3, c in 1:3, d in 1:3
        B[a, b, c, d] = sum(R[a, i] * R[b, j] * R[c, k] * R[d, l] * A[i, j, k, l] for i in 1:3, j in 1:3, k in 1:3, l in 1:3)
    end
    return B
end

# Equality of two parsed JSON values as Python compares dictionaries: whatever
# the order of the keys, an integer apart from a float.
samejson(a::AbstractDict, b::AbstractDict) = Set(keys(a)) == Set(keys(b)) && all(k -> samejson(a[k], b[k]), keys(a))
samejson(a::AbstractVector, b::AbstractVector) = length(a) == length(b) && all(samejson(x, y) for (x, y) in zip(a, b))
samejson(a, b) = typeof(a) == typeof(b) && isequal(a, b)

# The two phases of the assemblies of particles: a matrix (k = 1, μ = 0.4) and
# stiffer particles (k = 10, μ = 6).
_Cm() = TensISO{3}(3 * 1.0, 2 * 0.4)
_Ci() = TensISO{3}(3 * 10.0, 2 * 6.0)

# ─── Exact identities for the derivatives of an assembly ─────────────────────
#
# A derivative that no closed form gives is checked against identities that
# hold exactly: a property is unchanged when every length is multiplied by λ
# (Euler's identity of degree 0), proportional to λ when every modulus is
# (degree 1), unchanged by a common translation. Split into one quantity and
# the others, Euler's identity checks the derivative along that quantity
# against the derivative along all the others, taken by another seed.

# Stretch factors carrying one derivative of tag `T`: `s(q)` is 1 + δ for the
# quantities named in `s`, 1 + 0δ for the others. An assembly whose every
# number is multiplied by such a factor has one element type whatever is
# seeded, so that one compilation of a scheme serves all its derivatives.
struct DualSeeds{T}
    names::Vector{Symbol}
end
DualSeeds{T}(names::Symbol...) where {T} = DualSeeds{T}(collect(Symbol, names))
(s::DualSeeds{T})(q::Symbol) where {T} = ForwardDiff.Dual{T}(1.0, q in s.names ? 1.0 : 0.0)

# Residual of Euler's identity Σ_q q ∂K/∂q = p K, relative to the term of the
# quantities `target`, the sum over the group split into `target` and `others`;
# `f(s)` builds K from the stretch factors `s`. A vanishing target term gives
# NaN or Inf, so that the test cannot pass on nothing.
function euler_residual(f, ::Type{T}, target, others; degree::Int = 0) where {T}
    t = ForwardDiff.partials.(f(DualSeeds{T}(target...)), 1)
    r = ForwardDiff.partials.(f(DualSeeds{T}(others...)), 1)
    p = iszero(degree) ? zero(t) : degree .* ForwardDiff.value.(f(DualSeeds{T}()))
    return norm(t + r - p) / norm(t)
end

# Residual of the invariance under a common translation, Σ_i ∂K/∂x_i = 0,
# relative to the derivative along the shift `b`; `f(s)` adds `s(a) - 1` to a
# coordinate of one particle and `s(b) - 1` to the same coordinate of the
# other, the assembly holding these two.
function translation_residual(f, ::Type{T}, a::Symbol, b::Symbol) where {T}
    da = ForwardDiff.partials.(f(DualSeeds{T}(a)), 1)
    db = ForwardDiff.partials.(f(DualSeeds{T}(b)), 1)
    return norm(da + db) / norm(db)
end

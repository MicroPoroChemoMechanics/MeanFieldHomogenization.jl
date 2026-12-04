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

# =============================================================================
#  geometry.jl — nested spheres that do not share a center.
#
#  `ExcenteredSphere` is the layered sphere whose interfaces are spheres of
#  centers O₁, …, O_N, each inside the next: layer 1 is the ball of radius r₁
#  about O₁, layer k the region between the spheres k − 1 and k. With equal
#  centers it is `LayeredSphere`, which stays the type to use then: its solution
#  is closed, this one is a series.
# =============================================================================

"""
    ExcenteredSphere(radii, centers, moduli; interfaces)

Layered sphere whose `N` spherical interfaces have the radii `radii` and the
centers `centers` (points of the canonical frame), the sphere `k` strictly
inside the sphere `k + 1`:
``\\|\\underline{O}_{k+1} - \\underline{O}_k\\| + r_k < r_{k+1}``. `moduli[k]` is the property
of layer `k`, from the core outward, and `interfaces[k]` the law of the
interface `k`, as for [`LayeredSphere`](@ref MeanFieldHomogenization.LayeredSpheres.LayeredSphere).

The fields are series of solid harmonics about the centers, carried from one
center to the next by their addition theorems
([Excentered sphere](@ref th-excentered-sphere)); the number of degrees kept is
the keyword `nmax` of the functions that solve it.

# Examples
```jldoctest
julia> using MeanFieldHomogenization, TensND

julia> s = ExcenteredSphere((0.5, 1.0), ((0.0, 0.0, 0.3), (0.0, 0.0, 0.0)), (TensISO{3}(10.0), TensISO{3}(2.0)));

julia> layer_count(s)
2
```
"""
struct ExcenteredSphere{T <: Number, N, Cs <: Tuple, Is <: Tuple} <: Core.AbstractLayeredInclusion{3, T}
    radii::NTuple{N, T}
    centers::NTuple{N, SVector{3, T}}
    moduli::Cs
    interfaces::Is

    function ExcenteredSphere{T, N, Cs, Is}(radii, centers, moduli, interfaces) where {T, N, Cs, Is}
        _check_nesting(radii, centers)
        return new{T, N, Cs, Is}(radii, centers, moduli, interfaces)
    end
end

function ExcenteredSphere(
        radii::NTuple{N, Number}, centers::NTuple{N, Any}, moduli::NTuple{N, Any};
        interfaces::NTuple{N, AbstractInterface} = ntuple(_ -> PerfectInterface{Float64}(), Val(N))
    ) where {N}
    # over the coordinates one by one: a center such as `(0.1, 0.0, z)` with `z` a
    # dual has the element type `Real`
    T = promote_type(typeof.(radii)..., (typeof(x) for c in centers for x in c)...)
    all(c -> length(c) == 3, centers) ||
        throw(ArgumentError("ExcenteredSphere: each center has three coordinates, got $(centers)"))
    r = ntuple(k -> T(radii[k]), Val(N))
    O = ntuple(k -> SVector{3, T}(centers[k]...), Val(N))
    return ExcenteredSphere{T, N, typeof(moduli), typeof(interfaces)}(r, O, moduli, interfaces)
end

# Each sphere strictly inside the next; the test is on the values, a geometry
# that carries derivatives being nested or not as its values are.
function _check_nesting(radii::NTuple{N}, centers::NTuple{N}) where {N}
    primal(radii[1]) > 0 || throw(ArgumentError("ExcenteredSphere: the radii are positive, got $(radii)"))
    for k in 1:(N - 1)
        d = norm(primal.(centers[k + 1] - centers[k]))
        d + primal(radii[k]) < primal(radii[k + 1]) || throw(
            ArgumentError(
                "ExcenteredSphere: the sphere $(k) (radius $(radii[k]), center $(centers[k])) is not " *
                    "strictly inside the sphere $(k + 1) (radius $(radii[k + 1]), center $(centers[k + 1]))"
            )
        )
    end
    return nothing
end

layer_count(::ExcenteredSphere{T, N}) where {T, N} = N
layer_modulus(s::ExcenteredSphere, k::Int) = s.moduli[k]
layer_interface(s::ExcenteredSphere, k::Int) = s.interfaces[k]
outer_radius(s::ExcenteredSphere) = last(s.radii)

"""
    layer_volume_fraction(s::ExcenteredSphere, k) -> Real

Volume of layer `k` over that of the whole particle: the centers do not enter,
each sphere being inside the next.
"""
layer_volume_fraction(s::ExcenteredSphere, k::Int) =
    (s.radii[k]^3 - (k == 1 ? zero(s.radii[1]) : s.radii[k - 1]^3)) / last(s.radii)^3

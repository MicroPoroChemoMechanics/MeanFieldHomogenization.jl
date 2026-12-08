# =============================================================================
#  mem_ellipsoids.jl — the multipole expansion method for ellipsoids in
#  conduction (kushch2017, kushch2020).
#
#  Every particle is an ellipsoid of semi-axes a₁ > a₂ > a₃, all oriented
#  alike, with a perfect interface. About it the temperature in the matrix is
#
#       T = Σ a_n^m 𝔼_n^m + Σ b_n^m 𝔽_n^m ,
#
#  with 𝔼, 𝔽 the interior and exterior ellipsoidal harmonics of
#  the Lamé functions of TensND in the coordinates of the particle. On its surface
#  ρ = a₁ they are E_n^m(a₁) S_n^m and F_n^m(a₁) S_n^m, and the continuity of the
#  temperature and of the normal flux, harmonic by harmonic, gives the response
#
#       b_n^m = (k̃ − 1) / [F′/E′ − k̃ F/E] a_n^m ,   k̃ = k₁/k₀ ,
#
#  the functions being taken at a₁ (the same form as for spheroids).
#
#  Between two particles the near translation of `mem_spheroids.jl` holds as
#  it is: the received field is projected on the surface of the receiver,
#  where the S_n^m are orthogonal for the weight dΩ of `ellipsoidal.jl`. On a
#  periodic cell, the images beyond the threshold go through the spherical
#  harmonics: 𝔽 = Σ μ Y on a sphere of radius 2a₁, which holds the focal ellipse
#  (kushch2020, Eq. (38)), the spherical translation with the lattice sums, and
#  y = Σ ν 𝔼 by projection on the surface of the receiver (Eq. (41)).
#
#  The ellipsoids of an assembly share their orientation; the problem is
#  solved in the frame of their axes, ordered by decreasing semi-axis, and the
#  effective conductivity is turned back to the frame of the assembly.
#
#  NUMBER TYPES. The semi-axes may be `ForwardDiff.Dual` numbers, as the
#  conductivities, the interface and the centers: the Lamé functions of
#  TensND follow the type of the chart, the quadratures take their points in
#  the floating-point type under the data and every decision (ordering of the
#  semi-axes, near or far form) reads the values. In extended precision one
#  perfectly bonded ellipsoid of isotropic conductivity in a finite domain is
#  solved to the rounding of its type: its response holds the Lamé functions
#  alone, whose quadrature grows with the precision (`_mem_lame_nodes`). What
#  reads the surface rule (a Kapitza interface, an anisotropic conductivity)
#  or a translation (several ellipsoids, a periodic cell) stays at the
#  rounding of `Float64` and is refused there (`_mem_surface_precision`,
#  `_mem_check_precision`).
# =============================================================================

# Degrees of the spherical harmonics beyond `nmax` in the far translation of
# ellipsoids: the series behaves as ((h₂ + h₂′)/|R|)^{2r} (kushch2020, § 4.2),
# below the rounding at the threshold `_MEM_NEAR` for this many degrees.
const _MEM_ELLIPSOID_EXTRA = 30

# The Gauss–Legendre rule on [0, 1] of the Lamé functions of the second kind
# up to the degree nmax, in the floating-point type P under the geometry type
# T: nmax + 24 points reach the rounding of `Float64`, and the 24 grow in
# proportion of the precision beyond, as the digits gained on an analytic
# integrand do (the default rule of `lame_second_kind`).
function _mem_lame_nodes(::Type{T}, nmax::Int) where {T}
    P = LayeredSpheroids._quad_eltype(T)
    return LayeredSpheroids.QuadGK.gauss(P, nmax + cld(24 * precision(P), precision(Float64)), zero(P), one(P))
end

# The surface rule of an ellipsoid (`_mem_ellipsoid_projection`) integrates
# functions that are not polynomials with a number of points that reaches the
# rounding of `Float64`: what reads it is refused in extended precision.
_mem_surface_precision(::Type{T}, what::String) where {T} = LayeredSpheroids._quad_eltype(T) === Float64 || throw(
    ArgumentError(
        "MultipoleExpansion: $(what) is integrated on the surface of the ellipsoid at the " *
            "precision of Float64; got numbers of type $(real(T)) (a perfectly bonded ellipsoid " *
            "of isotropic conductivity is solved at their precision)"
    )
)

# The geometry of an ellipsoid of semi-axes a₁ > a₂ > a₃ in their number type
# T: its semi-axes, its ellipsoidal chart (h₂² = a₁² − a₃², h₃² = a₁² − a₂²)
# and h₁² = h₂² − h₃².
struct _MemEllipsoidGeometry{T}
    a::NTuple{3, T}
    chart::TensND.EllipsoidalChart{T}
    h1::T
    h2::T
    h3::T
end
function _mem_ellipsoid_geometry(a₁::Real, a₂::Real, a₃::Real)
    # an order between values: dual numbers of equal values would be ordered by
    # their derivatives, and two semi-axes equal in value make a spheroid,
    # whose harmonics are not those of this file
    TensND.primal(a₁) > TensND.primal(a₂) > TensND.primal(a₃) > 0 || throw(
        ArgumentError("MultipoleExpansion: the semi-axes of an ellipsoid satisfy a₁ > a₂ > a₃ > 0, got ($a₁, $a₂, $a₃)")
    )
    # the precision of `Float64` at the least: an integer or a `Float32` is taken there
    T = promote_type(Float64, typeof(a₁), typeof(a₂), typeof(a₃))
    a = (T(a₁), T(a₂), T(a₃))
    h₂, h₃ = sqrt(a[1]^2 - a[3]^2), sqrt(a[1]^2 - a[2]^2)
    return _MemEllipsoidGeometry{T}(a, TensND.EllipsoidalChart(h₂, h₃), sqrt(h₂^2 - h₃^2), h₂, h₃)
end

# Everything the expansion needs of one ellipsoid: C the element type of its
# response, R its real type, T the number type of its geometry and P the
# floating-point type under it.
struct _MemEllipsoid{C, R, T, P}
    g::_MemEllipsoidGeometry{T}
    lame::Vector{TensND.LameFunction{T}}   # by unknown index
    scales::Vector{R}
    Z::Matrix{C}
    Π::Matrix{C}
    surface::Matrix{R}
    dipole::Matrix{C}
    gradient::Matrix{C}
    nodes::Tuple{Vector{P}, Vector{P}}   # quadrature of the Lamé functions of the second kind
    μ::Matrix{C}        # 𝔽 → spherical Y, rows by spherical index (empty without far pairs)
    ν::Matrix{C}        # spherical y → 𝔼 (empty without far pairs)
end

# a threshold on distances, compared: a value
_mem_focal(d::_MemEllipsoid) = TensND.primal(d.g.h2)
_mem_convert(d::_MemEllipsoid{<:Any, <:Any, T, P}, ::Type{C}) where {C, T, P} = _MemEllipsoid{C, real(C), T, P}(
    d.g, d.lame, d.scales, d.Z, d.Π, d.surface, d.dipole, d.gradient, d.nodes, d.μ, d.ν
)

# The semi-axes of an aligned ellipsoid and the permutation of the canonical
# axes that orders them, a₁ along the first axis of the frame.
function _mem_ellipsoid_axes(geom::Elasticity.Ellipsoid{3}, name::Symbol)
    # the semi-axes are ordered and the Lamé functions built on eigenvalues
    # sorted by value: numbers, with or without derivatives, not symbols
    TensND.is_hard_numeric(eltype(geom.semi_axes)) || throw(
        ArgumentError(
            "MultipoleExpansion: the semi-axes of the ellipsoid :$(name) are " *
                "$(eltype(geom.semi_axes)); an ellipsoid of three different semi-axes takes numbers " *
                "(floating-point ones of any precision, or ForwardDiff duals), which are compared"
        )
    )
    A = Array(TensND.canonical_components(MFH_Core.shape_tensor(geom)))
    all(iszero ∘ TensND.primal, (A[1, 2], A[1, 3], A[2, 3])) || throw(
        ArgumentError(
            "MultipoleExpansion: the ellipsoid :$(name) is not aligned with the axes of the " *
                "assembly; the ellipsoids of an assembly are aligned with e₁, e₂, e₃"
        )
    )
    d = (A[1, 1], A[2, 2], A[3, 3])
    # ordered by value, the semi-axes keeping their derivatives
    order = sortperm(collect(TensND.primal.(d)); rev = true)
    return d[order], Tuple(order)
end

# The interface of a particle: perfect for a plain ellipsoid.
_mem_interface(::Elasticity.Ellipsoid) = LayeredSpheres.PerfectInterface{Float64}()
_mem_interface(ie::InterfacedEllipsoid) = ie.interface
_mem_ellipsoid_axes(ie::InterfacedEllipsoid, name::Symbol) = _mem_ellipsoid_axes(ie.ellipsoid, name)

function _mem_ellipsoid_data(semi, k̃, nmax::Int, far::Bool, interface = LayeredSpheres.PerfectInterface{Float64}(), k₁ = k̃)
    g = _mem_ellipsoid_geometry(semi...)
    Tg = eltype(g.a)
    nb = _mem_block(nmax)
    a₁ = g.a[1]
    # the semi-axes, the conductivities and the interface parameter may each
    # carry a derivative of their own
    T = promote_type(Tg, typeof(k̃), typeof(k₁), eltype(interface))
    C = Complex{T}
    lame = Vector{TensND.LameFunction{Tg}}(undef, nb)
    E₀, dE, F₀, dF = zeros(Tg, nb), zeros(Tg, nb), zeros(Tg, nb), zeros(Tg, nb)
    Z = zeros(C, nb, nb)
    nodes = _mem_lame_nodes(Tg, nmax)
    for n in 1:nmax, (j, E) in enumerate(lame_functions(g.chart, n))
        i = _mem_index(n, j - n - 1)
        lame[i] = E
        E₀[i], dE[i] = lame_value(E, a₁, sqrt(a₁^2 - g.h3^2), sqrt(a₁^2 - g.h2^2), 1, 1)
        F₀[i], dF[i] = lame_second_kind(g.chart, E, a₁, nodes)
    end
    scales = abs.(E₀)
    Π, surface, S, w, hρ = _mem_ellipsoid_projection(g, lame, E₀, nmax)
    _mem_ellipsoid_response!(Z, interface, k̃, k₁, E₀, dE, F₀, dF, S, w, hρ)
    D = zeros(C, 3, nb)
    G = zeros(C, nb, 3)
    for (j, factor) in enumerate((g.h2 * g.h3, g.h1 * g.h3, g.h1 * g.h2))
        # 𝔼₁ = factor · x_j and 𝔽₁ ≈ factor · x_j/r³ far away, by class K, L, M
        i = _mem_index(1, j - 2)
        D[j, i] = factor
        G[i, j] = 1 / factor
    end
    μ, ν = far ? _mem_ellipsoid_far_maps(g, lame, nodes, Π, surface, nmax) : (zeros(Complex{Tg}, 0, 0), zeros(Complex{Tg}, 0, 0))
    return _MemEllipsoid{C, T, Tg, eltype(nodes[1])}(g, lame, scales, Z, C.(Π), surface, D, G, nodes, μ, ν)
end

# Quadrature of the surface ρ = a₁, μ² = h₃² + (h₂² − h₃²) sin²α (α ∈ [0, π],
# Gauss–Legendre on an even number of points, none at α = π/2), ν = h₃ sin β
# (β ∈ [0, 2π), trapezoidal), weight (μ² − ν²)/(μ √(h₂² − ν²)) dα dβ, and the
# projection a_n^m = Σ w u S_n^m / (E_n^m(a₁) γ_n^m), γ = Σ w S².
function _mem_ellipsoid_projection(g::_MemEllipsoidGeometry{T}, lame, E₀, nmax::Int) where {T}
    P = LayeredSpheroids._quad_eltype(T)
    nα = 2 * nmax + 24
    nβ = 2 * nα
    xα, wα = LayeredSpheroids.QuadGK.gauss(P, nα, zero(P), P(π))
    twoπ = 2 * P(π)
    h₁, h₂, h₃ = g.h1, g.h2, g.h3
    ρ = g.a[1]
    nb = length(lame)
    S = zeros(T, nb, nα * nβ)
    w = zeros(T, nα * nβ)
    surface = zeros(T, 3, nα * nβ)
    for (i, (α, wa)) in enumerate(zip(xα, wα)), j in 1:nβ
        # half a step off the planes ν = 0 and ν = ±h₃, where the coordinates,
        # smooth in the harmonics, have square roots without derivative
        β = twoπ * (j - 0.5) / nβ
        μ = sqrt(h₃^2 + (h₂^2 - h₃^2) * sin(α)^2)
        ν = h₃ * sin(β)
        c = (;
            ρ, μ, ν, ρ3 = sqrt(ρ^2 - h₃^2), ρ2 = sqrt(ρ^2 - h₂^2),
            μ3 = sqrt(h₂^2 - h₃^2) * sin(α), μ2 = sqrt(h₂^2 - h₃^2) * cos(α),
            ν3 = h₃ * cos(β), ν2 = sqrt(h₂^2 - ν^2),
        )
        col = (i - 1) * nβ + j
        w[col] = wa * (twoπ / nβ) * (μ^2 - ν^2) / (μ * c.ν2)
        surface[:, col] .= (ρ * μ * ν / (h₂ * h₃), c.ρ3 * c.μ3 * c.ν3 / (h₁ * h₃), c.ρ2 * c.μ2 * c.ν2 / (h₁ * h₂))
        for (k, E) in enumerate(lame)
            S[k, col] = lame_value(E, c, 2)[1] * lame_value(E, c, 3)[1]
        end
    end
    γ = S .^ 2 * w
    Π = (S .* transpose(w)) ./ (E₀ .* γ)
    # metric coefficient of ρ on the surface, ∂/∂n = (1/h_ρ) ∂/∂ρ
    hρ = [
        begin
            c = ellipsoidal_signed_coordinates(g.chart, surface[:, col])
            sqrt(ρ^2 - c.μ^2) * sqrt(ρ^2 - c.ν^2) / (sqrt(ρ^2 - h₃^2) * sqrt(ρ^2 - h₂^2))
        end for col in axes(surface, 2)
    ]
    return Π, surface, S, w, hρ
end

# The response b = Z a. Through a perfect interface each harmonic answers
# alone: continuity of T and of the normal flux give
#     b = (k̃ − 1) / (F′/E′ − k̃ F/E) a .
# Through a Kapitza interface [T] = −ρ q_n the flux is still continuous mode by
# mode, d = (b F′ + a E′)/(k̃ E′) inside, while the jump, projected on S_j with
# the weight dΩ, couples the harmonics through ∫ S_j S_k / h_ρ dΩ:
#     γ_j (b_j F_j + a_j E_j − d_j E_j) = ρ k₁ Σ_k (∫ S_j S_k / h_ρ dΩ) E′_k d_k .
function _mem_ellipsoid_response!(Z, ::LayeredSpheres.PerfectInterface, k̃, k₁, E, dE, F, dF, S, w, hρ)
    for i in eachindex(E)
        Z[i, i] = (k̃ - 1) / (dF[i] / dE[i] - k̃ * F[i] / E[i])
    end
    return Z
end
function _mem_ellipsoid_response!(Z, intf::LayeredSpheres.KapitzaInterface, k̃, k₁, E, dE, F, dF, S, w, hρ)
    _mem_surface_precision(eltype(Z), "a Kapitza interface")
    γ = S .^ 2 * w
    Mρ = (S .* transpose(w ./ hρ)) * transpose(S)
    J = Diagonal(γ .* E) + intf.resistance * k₁ .* Mρ .* transpose(dE)   # acting on d
    P, Q = dF ./ (k̃ .* dE), fill(1 / k̃, length(E))                        # d = P b + Q a
    L = Diagonal(γ .* F) - J * Diagonal(P)
    R = Diagonal(γ .* E) - J * Diagonal(Q)
    Z .= -(L \ R)
    return Z
end
_mem_ellipsoid_response!(Z, intf, args...) = throw(
    ArgumentError(
        "MultipoleExpansion: an ellipsoid takes a perfect or a Kapitza interface in conduction, " *
            "not a $(nameof(typeof(intf)))"
    )
)

# The decaying ellipsoidal harmonics 𝔽 (1 ≤ n ≤ nmax) of the ellipsoid at x.
_mem_irregular!(F::AbstractVector, x, e::_MemEllipsoid, nmax::Int) = _mem_ellipsoidal_irregular!(F, x, e.g, e.lame, e.nodes)
function _mem_ellipsoidal_irregular!(F::AbstractVector, x, g, lame, nodes)
    c = ellipsoidal_signed_coordinates(g.chart, x)
    for (k, E) in enumerate(lame)
        f, _ = lame_second_kind(g.chart, E, c.ρ, nodes)
        F[k] = f * lame_value(E, c, 2)[1] * lame_value(E, c, 3)[1]
    end
    return F
end

# The coefficients of nf functions f (decaying outside the sphere of radius r₀,
# evaluated in place by f!(values, x)) on the decaying spherical harmonics
# Y_k^l, 0 ≤ k ≤ K, rows k² + k + l + 1, read on that sphere where the χ_k^l are
# orthogonal: f = Σ μ_kl Y_k^l, μ_kl = r₀^{k+1} (2k+1)/(4π (k+|l|)!) ∫ f conj(χ_k^l) dΩ.
# The values of the f are in the number type T of r₀, that of the geometry
# they are built on.
function _mem_sphere_coefficients(f!::F, nf::Int, r₀::T, K::Int) where {F, T}
    P = LayeredSpheroids._quad_eltype(T)
    # an even number of points in θ and half a step in φ keep them off the
    # planes x₃ = 0 and x₂ = 0, where the ellipsoidal coordinates have square
    # roots without derivative with respect to the semi-axes
    nθ = K + 4 + isodd(K)
    nφ = 2K + 4
    xs, ws = LayeredSpheroids.QuadGK.gauss(P, nθ)
    twoπ = 2 * P(π)
    Y = zeros(Complex{T}, nθ * nφ, (K + 1)^2)
    values = zeros(T, nθ * nφ, nf)
    f = zeros(T, nf)
    for (i, (t, wt)) in enumerate(zip(xs, ws)), j in 1:nφ
        φ = twoπ * (j - 0.5) / nφ
        x̂ = SVector(sqrt(1 - t^2) * cos(φ), sqrt(1 - t^2) * sin(φ), t)
        row = (i - 1) * nφ + j
        values[row, :] .= f!(f, r₀ .* x̂)
        # χ_k^l = (k + |l|)! y_k^l on the unit sphere, the factorial canceling
        y = regular_solid_harmonics(x̂, K)
        for k in 0:K, l in (-k):k
            Y[row, k^2 + k + l + 1] = wt * twoπ / nφ * r₀^(k + 1) * (2k + 1) / (2 * twoπ) * conj(y[k, l])
        end
    end
    return transpose(Y) * values
end

# μ: the coefficients of 𝔽 on the decaying spherical harmonics about the
# center, read on a sphere of radius r₀ > h₂, where χ_k^l are orthogonal (2a₁:
# on the sphere of radius a₁, close to the focal ellipse, the quadrature loses
# five digits; from 1.3 a₁ on, the far and near forms agree to 1e-9):
#     𝔽 = Σ μ_kl Y_k^l ,  μ_kl = a₁^{k+1} (2k+1)/(4π (k+|l|)!) ∫ 𝔽 conj(χ_k^l) dΩ .
# ν: the coefficients of the regular spherical harmonics on the 𝔼, by the
# projection on the surface of the ellipsoid (exact, y being polynomials).
function _mem_ellipsoid_far_maps(g, lame, nodes, Π, surface, nmax::Int; r₀ = 2 * g.a[1])
    K = nmax + _MEM_ELLIPSOID_EXTRA
    ns = _mem_block(K)
    # the degree 0, which no 𝔽 of degree 1 or more carries, left out
    μ = _mem_sphere_coefficients((f, x) -> _mem_ellipsoidal_irregular!(f, x, g, lame, nodes), length(lame), r₀, K)[2:end, :]
    # ν = Π y, the regular harmonics on the points of the surface
    Ys = zeros(Complex{eltype(surface)}, size(surface, 2), ns)
    for col in axes(surface, 2)
        y = regular_solid_harmonics(surface[:, col], K)
        for k in 1:K, l in (-k):k
            Ys[col, _mem_index(k, l)] = y[k, l]
        end
    end
    return μ, Π * Ys
end

# The far translation: η = ν_q · T(R) · μ_p, T[(n, l), (k, s)] = (−1)^{n+l} Y_{k+n}^{s−l}(R).
function _mem_eta_far(q::_MemEllipsoid, p::_MemEllipsoid, Y, nmax::Int)
    K = nmax + _MEM_ELLIPSOID_EXTRA
    ns = _mem_block(K)
    T = zeros(eltype(q.Z), ns, ns)
    for n in 1:K, l in (-n):n, k in 1:K, s in (-k):k
        T[_mem_index(n, l), _mem_index(k, s)] = (isodd(n + l) ? -1 : 1) * Y[k + n, s - l]
    end
    return q.ν * T * p.μ
end

_mem_far_degree(::_MemEllipsoid, nmax::Int) = 2 * (nmax + _MEM_ELLIPSOID_EXTRA)

# Ellipsoids aligned alike, solved in the frame of their axes by decreasing
# semi-axis: the centers and the periods are permuted to it.
function _mem_ellipsoid_solve(asm::ParticleAssembly, K₀, names, geometries, prop::Symbol, nmax::Int)
    k₀ = LayeredSpheres._iso_scalar(K₀)
    axes = [_mem_ellipsoid_axes(g, nm) for (g, nm) in zip(geometries, names)]
    order = last(first(axes))
    all(a -> last(a) == order, axes) || throw(
        ArgumentError(
            "MultipoleExpansion: the ellipsoids of an assembly share their orientation, the " *
                "largest semi-axis along the same axis for all"
        )
    )
    # refused on the semi-axes already, before the far maps are built on them
    _mem_check_precision(asm.boundary, length(names), mapreduce(a -> promote_type(map(typeof, first(a))...), promote_type, axes))
    # the spherical maps serve the far pairs alone: those of a periodic cell, or
    # of a finite assembly whose particles are far enough apart
    centers = [collect(particle_center(asm, nm))[collect(order)] for nm in names]
    far = _mem_needs_far(asm.boundary, centers, [maximum(first(a)) for a in axes])
    raw = map(zip(names, axes)) do (nm, (semi, _))
        _mem_ellipsoid_carrying(particle_property(asm, nm, prop), semi, k₀, nmax, far, _mem_interface(particle_geometry(asm, nm)), order)
    end
    return _mem_shaped_solve(asm, names, raw, nmax; centers, boundary = _mem_permuted(asm.boundary, order), axes = order)
end

# The data of an ellipsoid of isotropic conductivity, or of a perfectly bonded
# one of anisotropic conductivity (`mem_anisotropic.jl`), turned to the frame
# of its axes.
function _mem_ellipsoid_carrying(P::TensND.TensISO, semi, k₀, nmax::Int, far::Bool, interface, order)
    k₁ = LayeredSpheres._iso_scalar(P)
    return _mem_ellipsoid_data(semi, k₁ / k₀, nmax, far, interface, k₁)
end
function _mem_ellipsoid_carrying(P::TensND.AbstractTens{2, 3}, semi, k₀, nmax::Int, far::Bool, interface, order)
    interface isa LayeredSpheres.PerfectInterface || throw(
        ArgumentError(
            "MultipoleExpansion: an ellipsoid of anisotropic conductivity is perfectly bonded; " *
                "got a $(nameof(typeof(interface)))"
        )
    )
    K = Array(TensND.canonical_components(P))[collect(order), collect(order)]
    _mem_surface_precision(promote_type(eltype(K), typeof(k₀), map(typeof, semi)...), "an anisotropic conductivity")
    return _mem_anisotropic(_mem_ellipsoid_data(semi, one(k₀), nmax, far), K, k₀, nmax)
end

_mem_permuted(b::MixedBC, order) = b
_mem_permuted(b::PeriodicBox, order) = PeriodicBox(Tuple(box_periods(b)[collect(order)]))

# Whether a pair goes through the far form: always on a periodic cell; in a
# finite assembly, when two centers are farther apart than the threshold for
# the largest focal distances (bounded by the semi-axes).
_mem_needs_far(::PeriodicBox, centers, radii) = true
function _mem_needs_far(::MixedBC, centers, radii)
    r = 2 * _MEM_NEAR * maximum(TensND.primal, radii)
    return any(norm(TensND.primal.(centers[i] - centers[j])) ≥ r for i in eachindex(centers), j in eachindex(centers) if i < j)
end

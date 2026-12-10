using Test
using LinearAlgebra
using MeanFieldHomogenization
using MeanFieldHomogenization.LayeredSpheroids: _base_fond
using TensND
using ForwardDiff
using Random

# =============================================================================
#  test_local_fields.jl — pointwise temperature/gradient/flux
#  reconstruction (`localfields.jl`), checked against the two physical
#  continuity conditions at a perfect interface (normal flux and
#  tangential gradient continuous, NOT the full field vector) and the
#  far-field limit (recovers the imposed remote uniform gradient).
# =============================================================================

const K1 = TensISO{3}(5.0)
const K2 = TensISO{3}(20.0)
const K0 = TensISO{3}(2.0)

function _two_layer_spheroid(; Nseries = 8)
    focal2 = 8.0
    a_in = 2.9
    b_in = sqrt(a_in^2 - focal2)
    return LayeredSpheroid((a_in, 3.0), (b_in, 1.0), (K1, K2); Nseries)
end

@testset "local fields — continuity across a perfect interface" begin
    s = _two_layer_spheroid()
    q1 = real(s.q[1])
    p, φ = 0.4, 0.7
    ε = 1.0e-7

    e_q, e_p, e_φ = _base_fond(q1, p, φ)
    e_q, e_p, e_φ = real.(e_q), real.(e_p), real.(e_φ)

    u_below = local_flux(s, K0, q1 - ε, p, φ; H_axial = 1.0, H_trans = 0.3)
    u_above = local_flux(s, K0, q1 + ε, p, φ; H_axial = 1.0, H_trans = 0.3)
    un_below = sum(u_below .* e_q)
    un_above = sum(u_above .* e_q)
    @test un_below ≈ un_above rtol = 1.0e-4

    g_below = local_gradient(s, K0, q1 - ε, p, φ; H_axial = 1.0, H_trans = 0.3)
    g_above = local_gradient(s, K0, q1 + ε, p, φ; H_axial = 1.0, H_trans = 0.3)
    @test sum(g_below .* e_p) ≈ sum(g_above .* e_p) rtol = 1.0e-4
    @test sum(g_below .* e_φ) ≈ sum(g_above .* e_φ) rtol = 1.0e-4

    T_below = local_temperature(s, K0, q1 - ε, p, φ; H_axial = 1.0, H_trans = 0.3)
    T_above = local_temperature(s, K0, q1 + ε, p, φ; H_axial = 1.0, H_trans = 0.3)
    @test T_below ≈ T_above rtol = 1.0e-4
end

@testset "local fields — far field recovers the remote uniform gradient" begin
    s = _two_layer_spheroid()
    qbig = 1.0e3
    p, φ = 0.4, 0.7

    T = local_temperature(s, K0, qbig, p, φ; H_axial = 1.0, H_trans = 0.0)
    z = real(s.c * qbig * p)   # remote T ~ H₃·z, z = c·q·p (eq:xLeg, P₁(q)=q, P₁(p)=p)
    @test T ≈ z rtol = 1.0e-8

    g_axial = local_gradient(s, K0, qbig, p, φ; H_axial = 1.0, H_trans = 0.0)
    @test collect(g_axial) ≈ [0.0, 0.0, 1.0] atol = 1.0e-8

    g_trans = local_gradient(s, K0, qbig, 0.0, 0.0; H_axial = 0.0, H_trans = 1.0)
    @test collect(g_trans) ≈ [1.0, 0.0, 0.0] atol = 1.0e-8
end

@testset "local fields — accept both scalar and TensISO matrix conductivity" begin
    s = _two_layer_spheroid()
    T_tens = local_temperature(s, K0, 5.0, 0.2, 0.1)
    T_scalar = local_temperature(s, 2.0, 5.0, 0.2, 0.1)
    @test T_tens ≈ T_scalar
end

# =============================================================================
#  Harmonization with `LayeredSphere`: the cached solution object, the remote
#  gradient given as a vector, the `side` keyword, and the four `local_*_*_concentration`
#  couplings.  Same names and same conventions as the sphere, on a problem
#  whose solution is structurally different.
# =============================================================================

@testset "local fields — cached solution object matches the direct form" begin
    s = _two_layer_spheroid()
    f = LayeredSpheroidTransportFields(s, K0)
    for (q, p, φ) in ((1.5, 0.4, 0.7), (3.0, -0.2, 2.0), (1.0e3, 0.6, 0.1))
        @test local_temperature(f, q, p, φ; H_axial = 1.0, H_trans = 0.3) ≈
            local_temperature(s, K0, q, p, φ; H_axial = 1.0, H_trans = 0.3)
        @test collect(local_gradient(f, q, p, φ; H_axial = 1.0, H_trans = 0.3)) ≈
            collect(local_gradient(s, K0, q, p, φ; H_axial = 1.0, H_trans = 0.3))
        @test collect(local_flux(f, q, p, φ; H_axial = 0.5, H_trans = 1.0)) ≈
            collect(local_flux(s, K0, q, p, φ; H_axial = 0.5, H_trans = 1.0))
    end
    @test layer_index(f, 1.5) == layer_index(s, 1.5)
end

@testset "local fields — remote gradient as a vector" begin
    s = _two_layer_spheroid()
    f = LayeredSpheroidTransportFields(s, K0)

    # A purely axial / purely ê₁-transverse loading must reproduce the
    # canonical entry points exactly.
    @test local_temperature(f, 1.5, 0.4, 0.7, [0.0, 0.0, 1.0]) ≈
        local_temperature(f, 1.5, 0.4, 0.7; H_axial = 1.0, H_trans = 0.0)
    @test local_temperature(f, 1.5, 0.4, 0.0, [0.3, 0.0, 1.0]) ≈
        local_temperature(f, 1.5, 0.4, 0.0; H_axial = 1.0, H_trans = 0.3)

    # A transverse loading along ê₂ is the ê₁ one seen from a shifted azimuth.
    @test local_temperature(f, 1.5, 0.4, π / 2, [0.0, 1.0, 0.0]) ≈
        local_temperature(f, 1.5, 0.4, 0.0; H_axial = 0.0, H_trans = 1.0)

    # Linearity in the loading, which is the whole content of a concentration
    # tensor and is NOT automatic given the azimuth-shift construction.
    G₁ = [0.3, -0.7, 1.0]
    G₂ = [1.1, 0.2, -0.4]
    for (q, p, φ) in ((1.5, 0.4, 0.7), (3.0, -0.2, 2.0))
        g₁ = collect(local_gradient(f, q, p, φ, G₁))
        g₂ = collect(local_gradient(f, q, p, φ, G₂))
        g₁₂ = collect(local_gradient(f, q, p, φ, G₁ + 2 * G₂))
        @test g₁₂ ≈ g₁ + 2 * g₂ rtol = 1.0e-12
    end
end

@testset "local fields — the concentration tensors" begin
    s = _two_layer_spheroid()
    f = LayeredSpheroidTransportFields(s, K0)
    G = [0.3, -0.7, 1.0]
    k₀ = 2.0

    # One point per region: inside the core (1 < q < q₁ — prolate coordinates
    # require |q| ≥ 1), inside the shell, and out in the matrix.
    q_core = (1 + real(s.q[1])) / 2
    for (q, p, φ) in ((q_core, -0.2, 2.0), (1.5, 0.4, 0.7), (3.0, 0.6, 0.1))
        A = local_gradient_gradient_concentration(f, q, p, φ)
        g = collect(local_gradient(f, q, p, φ, G))
        @test [sum(A[i, j] * G[j] for j in 1:3) for i in 1:3] ≈ g rtol = 1.0e-12

        # `−k(x)` relates the flux and gradient concentrations, `k(x)` being the
        # conductivity of the region containing the point.
        lay = layer_index(s, q)
        k_here = lay ≤ layer_count(s) ?
            MeanFieldHomogenization.LayeredSpheroids._spheroid_layer_moduli(s)[lay] : k₀
        @test components(local_flux_gradient_concentration(f, q, p, φ)) ≈
            -k_here .* components(A) rtol = 1.0e-12
        @test components(local_gradient_flux_concentration(f, q, p, φ)) ≈
            -components(A) ./ k₀ rtol = 1.0e-12
        @test components(local_flux_flux_concentration(f, q, p, φ)) ≈
            k_here .* components(A) ./ k₀ rtol = 1.0e-12
    end

    # Far away the concentration returns to the identity.
    @test components(local_gradient_gradient_concentration(f, 1.0e5, 0.4, 0.7)) ≈
        Matrix(1.0I, 3, 3) atol = 1.0e-6

    # Unlike the sphere's, this tensor is genuinely non-symmetric: a confocal
    # spheroid is not rotation-invariant about the field point, so it cannot be
    # carried by a `TensTI` and a general `Tens` is required.
    A = components(local_gradient_gradient_concentration(f, 1.5, 0.4, 0.7))
    @test maximum(abs, A - A') > 1.0e-3
end

@testset "local fields — the `side` keyword on an interface" begin
    s = _two_layer_spheroid()
    q₁ = real(s.q[1])
    @test layer_index(s, q₁; side = :inner) == 1
    @test layer_index(s, q₁; side = :outer) == 2
    @test layer_index(s, q₁) == 2                       # `:outer` is the default
    @test layer_index(s, 0.5 * q₁; side = :inner) == 1
    # Off the interfaces the side does not matter: the layer beyond the first,
    # and the surrounding matrix.
    q₂ = real(s.q[2])
    for side in (:inner, :outer)
        @test layer_index(s, (q₁ + q₂) / 2; side) == 2
        @test layer_index(s, 2q₂; side) == 3
    end
    @test_throws ArgumentError layer_index(s, q₁; side = :both)
end

@testset "local fields — the (spheroid, k₀) entry points" begin
    # Every cached-object method has an `(s, k₀, …)` twin that rebuilds the
    # recurrence; they must agree, and both are part of the public surface.
    s = _two_layer_spheroid()
    f = LayeredSpheroidTransportFields(s, K0)
    q, p, φ = 1.5, 0.4, 0.7
    G = [0.3, -0.7, 1.0]

    @test local_temperature(s, K0, q, p, φ, G) ≈ local_temperature(f, q, p, φ, G)
    @test collect(local_gradient(s, K0, q, p, φ, G)) ≈
        collect(local_gradient(f, q, p, φ, G))
    @test collect(local_flux(s, K0, q, p, φ, G)) ≈ collect(local_flux(f, q, p, φ, G))

    for g in (
            local_gradient_gradient_concentration, local_flux_gradient_concentration,
            local_gradient_flux_concentration, local_flux_flux_concentration,
        )
        @test g(s, K0, q, p, φ) ≈ g(f, q, p, φ)
    end
end

@testset "local fields — an OBLATE particle, whose coordinate is complex" begin
    # An oblate spheroid carries a genuinely COMPLEX confocal coordinate
    # `q = i τ`.  `layer_index` compares `abs(q)`, an ordinary real, so it must
    # work — a symbolic guard placed on `typeof(q)` instead of `typeof(abs(q))`
    # would refuse every oblate particle, and no prolate test would notice.
    a, t = 1.0, 2.0                      # revolution semi-axis short ⇒ oblate
    cbar = sqrt(t^2 - a^2)
    s = LayeredSpheroid(
        (a,), (t,), (TensISO{3}(1.0e-6),);         # near-insulating core
        interfaces = (SurfaceConductiveInterface(3.0),), Nseries = 5,
    )
    k₀ = TensISO{3}(1.0)
    @test eltype(s.q) <: Complex

    # (x, z) → (q, p) for oblate coordinates, as the tutorial does it.
    function coord_oblate(x, z)
        d = x^2 + z^2 - cbar^2
        u = (d + sqrt(d^2 + 4 * cbar^2 * z^2)) / (2 * cbar^2)
        τ = sqrt(max(u, 0.0))
        p = τ > 1.0e-12 ? clamp(z / (cbar * τ), -1.0, 1.0) : 0.0
        return im * τ, p
    end

    q_in, p_in = coord_oblate(0.3, 0.2)           # inside the particle
    q_out, p_out = coord_oblate(3.0, 2.5)         # out in the matrix
    @test layer_index(s, q_in) == 1
    @test layer_index(s, q_out) == 2

    for (q, p) in ((q_in, p_in), (q_out, p_out))
        u = local_flux(s, k₀, q, p, 0.0; H_axial = 1.0, H_trans = 0.0)
        @test all(isfinite, real.(collect(u)))
        T = local_temperature(s, k₀, q, p, 0.0; H_axial = 1.0, H_trans = 0.0)
        @test isfinite(real(T))
    end

    # ON the revolution axis (p = ±1) the chart is singular: `h_p` is infinite
    # and `h_φ` vanishes.  The AXIAL field is regular there and must come out
    # finite — it used to be `NaN`, because `h_p = Inf` and the oblate `q` is
    # COMPLEX, and `z / (Inf + 0im)` is `NaN + NaN im` where the real division
    # would have given `0`.  The value must also match the `p → 1` limit.
    τ30 = 30.0 / cbar
    g_axis = collect(local_gradient(s, k₀, im * τ30, 1.0, 0.0; H_axial = 1.0, H_trans = 0.0))
    @test all(isfinite, real.(g_axis))
    g_near = collect(
        local_gradient(s, k₀, im * τ30, 0.999999, 0.0; H_axial = 1.0, H_trans = 0.0)
    )
    @test real.(g_axis) ≈ real.(g_near) atol = 1.0e-6
    # At that distance the remote gradient is essentially recovered.
    @test real.(g_axis) ≈ [0.0, 0.0, 1.0] atol = 1.0e-3

    # A TRANSVERSE loading on the axis is a removable `0/0`, and the value is
    # now returned rather than refused.  Three independent checks, because a
    # wrong removal would still look plausible:
    for (lab, sph, qv) in (("oblate", s, im * τ30),)
        g_ax = collect(
            local_gradient(sph, k₀, qv, 1.0, 0.4; H_axial = 0.0, H_trans = 1.0)
        )
        @test all(isfinite, real.(g_ax))
        # (i) it is the limit of the off-axis values;
        g_near = collect(
            local_gradient(sph, k₀, qv, 0.999999, 0.4; H_axial = 0.0, H_trans = 1.0)
        )
        @test real.(g_ax) ≈ real.(g_near) atol = 1.0e-4
        # (ii) it does not depend on the azimuth, which is undefined on the
        #      axis — the check that a wrong removal fails;
        for φ in (0.0, 0.7, 1.9, 3.5)
            g_φ = collect(
                local_gradient(sph, k₀, qv, 1.0, φ; H_axial = 0.0, H_trans = 1.0)
            )
            @test real.(g_φ) ≈ real.(g_ax) rtol = 1.0e-12
        end
        # (iii) under a remote gradient along ê₁, a point on the axis is fixed
        #       by the reflection y → -y, so the field there is along ê₁ only.
        @test abs(real(g_ax[2])) < 1.0e-12
        @test abs(real(g_ax[3])) < 1.0e-12
    end
end

# =============================================================================
#  The gradient and the flux are Cartesian components in the spheroid's own
#  frame (revolution axis ≡ ê₃), so they come back as order-1 TensND tensors of
#  the canonical basis of that frame. Only a rotation about the axis leaves the
#  configuration unchanged: the azimuth shifts by its angle.
# =============================================================================

@testset "local fields — vector results are order-1 tensors" begin
    s = _two_layer_spheroid()
    f = LayeredSpheroidTransportFields(s, K0)
    G = [0.3, -0.7, 1.0]
    q₁, q₂ = real(s.q[1]), real(s.q[2])
    pts = (((1 + q₁) / 2, -0.2, 2.0), ((q₁ + q₂) / 2, 0.4, 0.7), (3.0, 0.6, 0.1))      # core, shell, matrix

    @testset "type and components" begin
        for (q, p, φ) in pts
            for v in (
                    local_gradient(s, K0, q, p, φ; H_axial = 1.0, H_trans = 0.3),
                    local_flux(f, q, p, φ; H_axial = 0.5, H_trans = 1.0),
                    local_gradient(f, q, p, φ, G), local_flux(s, K0, q, p, φ, G),
                )
                @test v isa TensND.AbstractTens{1, 3, Float64}
            end
            # Type-only change: the components are the former triple, against the
            # concentration tensors.
            A = Matrix(canonical_components(local_gradient_gradient_concentration(f, q, p, φ)))
            Φ = Matrix(canonical_components(local_flux_gradient_concentration(f, q, p, φ)))
            @test components(local_gradient(f, q, p, φ, G)) isa TensND.Vec{3, Float64}
            @test collect(components(local_gradient(f, q, p, φ, G))) ≈ A * G rtol = 1.0e-12
            @test collect(components(local_flux(f, q, p, φ, G))) ≈ Φ * G rtol = 1.0e-12
        end
    end

    @testset "derivatives through the tensor" begin
        dualvec(v) = v isa TensND.AbstractTens{1, 3} && eltype(v) <: ForwardDiff.Dual ?
            collect(v) : error("not an order-1 tensor of duals: $(typeof(v))")
        q, p, φ = pts[2]
        # linear in each canonical loading: the derivative is the unit-loading field
        da = ForwardDiff.derivative(h -> dualvec(local_gradient(f, q, p, φ; H_axial = h, H_trans = 0.0)), 0.7)
        @test da ≈ collect(local_gradient(f, q, p, φ; H_axial = 1.0, H_trans = 0.0)) rtol = 1.0e-12
        dg = ForwardDiff.derivative(t -> dualvec(local_flux(f, q, p, φ, t * G)), 0.7)
        @test dg ≈ collect(local_flux(f, q, p, φ, G)) rtol = 1.0e-12
        # along the conductivity of the core, against the concentration tensors
        sp(k) = LayeredSpheroidTransportFields(
            LayeredSpheroid((2.9, 3.0), (sqrt(2.9^2 - 8.0), 1.0), (TensISO{3}(k), K2); Nseries = 8), K0
        )
        for (fld, conc) in (
                (local_gradient, local_gradient_gradient_concentration),
                (local_flux, local_flux_gradient_concentration),
            )
            ref = ForwardDiff.derivative(k -> Matrix(canonical_components(conc(sp(k), q, p, φ))) * G, 5.0)
            @test ForwardDiff.derivative(k -> dualvec(fld(sp(k), q, p, φ, G)), 5.0) ≈ ref rtol = 1.0e-9
        end
    end

    # The fields are written in the own frame of the spheroid, whose only
    # rotations are those about its axis: random angles.
    @testset "objectivity under random rotations about the axis" begin
        rng = Random.Xoshiro(31)
        for α in 2π .* rand(rng, 3)
            R = [cos(α) -sin(α) 0.0; sin(α) cos(α) 0.0; 0.0 0.0 1.0]
            Q = TensND.Tens(R)
            for (q, p, φ) in pts
                for fld in (local_gradient, local_flux)
                    @test collect(fld(f, q, p, φ + α, R * G)) ≈ collect(Q ⋅ fld(f, q, p, φ, G)) rtol = 1.0e-11
                end
            end
        end
    end
end

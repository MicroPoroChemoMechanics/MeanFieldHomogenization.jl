# =============================================================================
#  test_local_fields.jl — pointwise fields of the layered cylinder, on a
#  cylinder of arbitrary axis with a spring and a membrane. References, none of
#  which uses the recurrences: the strain is the symmetric gradient of the
#  displacement and the stress is divergence-free (automatic differentiation of
#  the fields), the remote fields are the imposed ones, the interface laws hold
#  between the two sides of each interface (the traction jump of the membrane
#  against the surface divergence of its Gurtin-Murdoch stress, itself
#  differentiated), and the quadrature of the strain over a layer is its
#  average.
# =============================================================================
isdefined(@__MODULE__, :lc_ti) || include(joinpath(@__DIR__, "helpers.jl"))

@testset "LayeredCylinder — pointwise fields" begin
    rng = Xoshiro(7)
    # random unit axis
    ax = let v = randn(rng, 3)
        Tuple(v ./ norm(v))
    end
    Cf = lc_ti(30.0, 12.0, 9.0, 150.0, 14.0; axis = ax); Cm = lc_ti(4.0, 2.0, 1.5, 7.0, 1.5; axis = ax); C0 = lc_ti(5.0, 1.0, 2.0, 9.0, 3.0; axis = ax)
    itfs = (SpringInterface(; sn = 0.05, st = 0.08), MembraneInterface(3.0, 1.2))
    cyl = LayeredCylinder((0.6, 1.0), (Cf, Cm); interfaces = itfs, axis = ax)
    f = LayeredCylinderFields(cyl, C0)
    E0 = let M = randn(rng, 3, 3)
        (M + M') / 2
    end
    E = TensND.static_tens(E0, TensND.CanonicalBasis{3, Float64}())
    n = collect(ax); t1 = collect(LCyl._transverse_direction(ax)); t2 = cross(n, t1)
    pt(r, θ, z) = r * (cos(θ) * t1 + sin(θ) * t2) + z * n
    @testset "compatibility, equilibrium, far field" begin
        for (r, lay) in ((0.3, 1), (0.8, 2), (1.7, 3))
            x = pt(r, 0.7, 0.4)
            u(y) = collect(local_displacement(f, y, E; layer = lay))
            G = ForwardDiff.jacobian(u, x)
            ε = lc_cc(local_gradient(f, x, E))
            @test (G + G') / 2 ≈ ε atol = 1.0e-10
            σ(y) = vec(lc_cc(local_flux(f, y, E; layer = lay)))
            Jσ = reshape(ForwardDiff.jacobian(σ, x), 3, 3, 3)
            div = [sum(Jσ[i, j, j] for j in 1:3) for i in 1:3]
            @test norm(div) < 1.0e-9 * norm(lc_cc(local_flux(f, x, E)))
            @test lc_cc(local_flux(f, x, E)) ≈ lc_cc(region_stiffness(f, lay) ⊡ local_gradient(f, x, E))
        end
        x = pt(1.0e4, 1.1, 0.0)
        @test lc_cc(local_gradient(f, x, E)) ≈ E0 rtol = 1.0e-6
        @test collect(local_displacement(f, x, E)) ≈ E0 * x rtol = 1.0e-6
        # a point, and a gradient, given as first-order tensors stored in a rotated basis
        ℬ = TensND.RotatedBasis(0.3, 1.1, -0.4)
        xr = TensND.express(TensND.Tens(collect(pt(0.8, 0.7, 0.4))), ℬ)
        @test !(TensND.components(xr) ≈ pt(0.8, 0.7, 0.4))
        @test lc_cc(local_gradient(f, xr, E)) ≈ lc_cc(local_gradient(f, pt(0.8, 0.7, 0.4), E))
        # on the axis
        @test all(isfinite, lc_cc(local_gradient(f, 0.2 .* n, E)))
        @test lc_cc(local_gradient(f, 0.2 .* n, E)) ≈ lc_cc(local_gradient(f, pt(1.0e-9, 0.3, 0.2), E)) rtol = 1.0e-6
    end
    @testset "interface laws" begin
        θ = 0.9; z = 0.3
        er = cos(θ) * t1 + sin(θ) * t2; eθ = cross(n, er)
        # spring at r = 0.6
        ui = collect(local_displacement(f, 0.6, θ, z, E; side = :inner)); uo = collect(local_displacement(f, 0.6, θ, z, E; side = :outer))
        σi = lc_cc(local_flux(f, 0.6, θ, z, E; side = :inner)); σo = lc_cc(local_flux(f, 0.6, θ, z, E; side = :outer))
        t = σi * er
        @test σo * er ≈ t
        @test dot(uo - ui, er) ≈ 0.05 * dot(t, er)
        @test dot(uo - ui, eθ) ≈ 0.08 * dot(t, eθ)
        @test dot(uo - ui, n) ≈ 0.08 * dot(t, n)
        # membrane at r = 1: displacement continuous, traction jump = -div_s σ_s
        ui = collect(local_displacement(f, 1.0, θ, z, E; side = :inner)); uo = collect(local_displacement(f, 1.0, θ, z, E; side = :outer))
        @test ui ≈ uo
        @test collect(local_displacement(f, pt(0.8, θ, z), E)) ≈ collect(local_displacement(f, 0.8, θ, z, E))
        κs, μs = 3.0, 1.2; λs = κs - μs
        # surface strain from the displacement on the cylinder r = 1, by AD in (θ, z)
        us(q) = collect(local_displacement(f, pt(1.0, q[1], q[2]), E; layer = 2))
        function σs(q)
            J = ForwardDiff.jacobian(us, q)       # ∂u/∂θ, ∂u/∂z
            erq = cos(q[1]) * t1 + sin(q[1]) * t2; eθq = cross(n, erq)
            εθθ = dot(J[:, 1], eθq) / 1.0; εzz = dot(J[:, 2], n); εθz = (dot(J[:, 1], n) / 1.0 + dot(J[:, 2], eθq)) / 2
            trs = εθθ + εzz
            return [λs * trs + 2μs * εθθ, λs * trs + 2μs * εzz, 2μs * εθz]   # σθθ, σzz, σθz
        end
        q = [θ, z]; s = σs(q); Js = ForwardDiff.jacobian(σs, q)
        # div_s σ_s on a cylinder of radius R = 1: radial −σθθ/R ; θ: ∂θσθθ/R + ∂zσθz ; z: ∂θσθz/R + ∂zσzz
        divs = (-s[1]) * er + (Js[1, 1] + Js[3, 2]) * eθ + (Js[3, 1] + Js[2, 2]) * n
        σi = lc_cc(local_flux(f, 1.0, θ, z, E; side = :inner)); σo = lc_cc(local_flux(f, 1.0, θ, z, E; side = :outer))
        @test (σo - σi) * er ≈ -divs atol = 1.0e-8
    end
    @testset "layer averages by quadrature" begin
        for lay in 1:2
            ra = lay == 1 ? 0.0 : 0.6; rb = lay == 1 ? 0.6 : 1.0
            nr, nθ = 400, 64
            acc = zeros(3, 3); area = 0.0
            for i in 1:nr, j in 1:nθ
                r = ra + (i - 0.5) * (rb - ra) / nr; θ = 2π * (j - 0.5) / nθ
                w = r
                acc .+= w .* lc_cc(local_gradient(f, pt(r, θ, 0.0), E; layer = lay)); area += w
            end
            Ak = gradient_gradient_concentration(cyl, C0; layer = lay)
            @test acc ./ area ≈ lc_cc(Ak ⊡ E) rtol = 1.0e-5
        end
    end
    @testset "conduction" begin
        K(t, a) = TensND.TensTI{2}(t, a, ax)
        c = LayeredCylinder((0.6, 1.0), (K(5.0, 7.0), K(1.0, 2.0)); interfaces = (KapitzaInterface(0.2), SurfaceConductiveInterface(0.3)), axis = ax)
        K0 = K(2.0, 3.0); g = LayeredCylinderTransportFields(c, K0)
        Gv = randn(rng, 3); G = TensND.Vec{3}(Tuple(Gv))
        for (r, lay) in ((0.3, 1), (0.8, 2), (1.7, 3))
            x = pt(r, 0.7, 0.4)
            gT = ForwardDiff.gradient(y -> local_temperature(g, y, G; layer = lay), x)
            @test collect(local_gradient(g, x, G)) ≈ gT atol = 1.0e-10
            q(y) = collect(local_flux(g, y, G; layer = lay))
            @test abs(tr(ForwardDiff.jacobian(q, x))) < 1.0e-9
        end
        θ = 0.9; er = cos(θ) * t1 + sin(θ) * t2
        qi = collect(local_flux(g, 0.6, θ, 0.1, G; side = :inner)); qo = collect(local_flux(g, 0.6, θ, 0.1, G; side = :outer))
        @test dot(qi, er) ≈ dot(qo, er)
        @test local_temperature(g, 0.6, θ, 0.1, G; side = :outer) - local_temperature(g, 0.6, θ, 0.1, G; side = :inner) ≈ -0.2 * dot(qi, er)
        @test collect(local_gradient(g, pt(1.0e4, 0.2, 0.0), G)) ≈ Gv rtol = 1.0e-6
        Gr = TensND.express(TensND.Tens(Gv), TensND.RotatedBasis(0.3, 1.1, -0.4))
        @test collect(local_gradient(g, pt(0.8, 0.7, 0.4), Gr)) ≈ collect(local_gradient(g, pt(0.8, 0.7, 0.4), G))
        @test local_temperature(g, pt(0.8, 0.7, 0.4), Gr) ≈ local_temperature(g, pt(0.8, 0.7, 0.4), G)
        @test local_temperature(g, 1.0, θ, 0.1, G; side = :outer) ≈ local_temperature(g, 1.0, θ, 0.1, G; side = :inner)
    end
end

@testset "LayeredCylinder — averages under a remote loading, regions" begin
    Cf = lc_ti(30.0, 12.0, 9.0, 150.0, 14.0); Cm = lc_ti(4.0, 2.0, 1.5, 7.0, 1.5); C0 = lc_ti(5.0, 1.0, 2.0, 9.0, 3.0)
    cyl = LayeredCylinder((0.6, 1.0), (Cf, Cm))
    E = TensND.static_tens([0.3 0.1 -0.2; 0.1 -0.4 0.25; -0.2 0.25 0.7], TensND.CanonicalBasis{3, Float64}())
    @test lc_cc(cylinder_strain_average(cyl, C0, E)) ≈ lc_cc(gradient_gradient_concentration(cyl, Cm, C0) ⊡ E)
    @test lc_cc(cylinder_stress_average(cyl, C0, E)) ≈ lc_cc(flux_gradient_concentration(cyl, Cm, C0) ⊡ E)
    @test lc_cc(layer_stress_average(cyl, C0, E, 1)) ≈ lc_cc(Cf ⊡ layer_strain_average(cyl, C0, E, 1))
    K(t, a) = TensND.TensTI{2}(t, a, (0.0, 0.0, 1.0))
    c2 = LayeredCylinder((0.6, 1.0), (K(5.0, 7.0), K(1.0, 2.0))); K0 = K(2.0, 3.0)
    G = TensND.Vec{3}((0.3, -0.2, 0.9))
    @test collect(cylinder_gradient_average(c2, K0, G)) ≈ lc_cc(gradient_gradient_concentration(c2, K0, K0)) * collect(G)
    @test collect(cylinder_flux_average(c2, K0, G)) ≈ lc_cc(flux_gradient_concentration(c2, K0, K0)) * collect(G)
    @test_throws ArgumentError cylinder_strain_average(c2, K0, G)
    @test_throws BoundsError layer_gradient_average(cyl, C0, E, 3)
    @test layer_index(cyl, 0.6) == 2 && layer_index(cyl, 0.6; side = :inner) == 1 && layer_index(cyl, 2.0) == 3
    # a point within rounding of the axis, a symbolic radius, a wrong side or region
    f = LayeredCylinderFields(cyl, C0)
    @test lc_cc(local_gradient(f, (1.0e-18, 0.0, 0.3), E)) ≈ lc_cc(local_gradient(f, (0.0, 0.0, 0.3), E))
    @test_throws ArgumentError layer_index(cyl, 0.5; side = :middle)
    @test_throws ArgumentError local_gradient(f, (0.1, 0.0, 0.0), E; layer = 4)
    @test lc_cc(local_strain(cyl, C0, (0.2, 0.1, 0.0), E)) ≈ lc_cc(local_gradient(f, (0.2, 0.1, 0.0), E))
    @test lc_cc(local_stress(cyl, C0, (0.2, 0.1, 0.0), E)) ≈ lc_cc(local_flux(f, (0.2, 0.1, 0.0), E))
    @test collect(local_displacement(cyl, C0, (0.2, 0.1, 0.0), E)) ≈ collect(local_displacement(f, (0.2, 0.1, 0.0), E))
    S0 = inv(C0)
    x = (0.7, 0.2, 0.0)
    @test local_gradient_flux_concentration(f, x) ≈ local_gradient_gradient_concentration(f, x) ⊡ S0
    @test local_flux_flux_concentration(cyl, C0, x) ≈ region_stiffness(f, 2) ⊡ local_gradient_gradient_concentration(f, x) ⊡ S0
    @test local_stress_strain_concentration(f, x) ≈ region_stiffness(f, 2) ⊡ local_strain_strain_concentration(f, x)
    @test region_stiffness(f, 3) ≈ C0
    g = LayeredCylinderTransportFields(c2, K0)
    @test local_temperature(c2, K0, x, G) ≈ local_temperature(g, x, G)
    m(t) = collect(lc_cc(t))
    # under a remote flux q∞ the remote gradient is −K₀⁻¹·q∞: the flux concentrations
    # are those of that gradient, and the identity in a homogeneous medium
    q∞ = [0.4, -0.3, 0.8]
    ∇T∞ = TensND.Vec{3}(Tuple(-(m(K0) \ q∞)))
    @test m(local_gradient_flux_concentration(g, x)) * q∞ ≈ collect(local_gradient(g, x, ∇T∞))
    @test m(local_flux_flux_concentration(c2, K0, x)) * q∞ ≈ collect(local_flux(g, x, ∇T∞))
    neutral = LayeredCylinderTransportFields(LayeredCylinder((0.6, 1.0), (K0, K0)), K0)
    @test m(local_flux_flux_concentration(neutral, x)) ≈ I(3)
    @test m(local_gradient_flux_concentration(neutral, x)) ≈ -inv(m(K0))
    @test collect(local_flux(c2, K0, x, G)) ≈ -m(lc_K(1.0, 2.0)) * collect(local_gradient(g, x, G))
end

@testset "LayeredCylinder — jumps of the flux and remote loadings in other bases" begin
    ez = (0.0, 0.0, 1.0)
    kˢ = 0.3
    c = LayeredCylinder((0.6, 1.0), (lc_K(5.0, 7.0), lc_K(1.0, 2.0)); interfaces = (SurfaceConductiveInterface(kˢ), PerfectInterface()))
    g = LayeredCylinderTransportFields(c, lc_K(2.0, 3.0))
    G = TensND.Vec{3}((0.3, -0.2, 0.9))
    θ = 0.7
    er = [cos(θ), sin(θ), 0.0]
    T = local_temperature(g, 0.6, θ, 0.4, G)
    qi = collect(local_flux(g, 0.6, θ, 0.4, G; side = :inner))
    qo = collect(local_flux(g, 0.6, θ, 0.4, G; side = :outer))
    # the surface current kˢ∇ₛT, of divergence −kˢ T/R² on the cos θ mode, takes
    # what the normal flux loses: [q_r] = −kˢ T/R²
    @test dot(qo - qi, er) ≈ -kˢ * (T - 0.4 * 0.9) / 0.6^2
    @test local_temperature(g, 0.6, θ, 0.4, G; side = :inner) ≈ T
    # a remote strain given in a rotated basis
    Cf, Cm, C0 = lc_tensor(LC_F), lc_tensor(LC_M), lc_tensor(LC_0)
    f = LayeredCylinderFields(LayeredCylinder((0.6, 1.0), (Cf, Cm)), C0)
    E = TensND.static_tens([0.3 0.1 -0.2; 0.1 -0.4 0.25; -0.2 0.25 0.7], TensND.CanonicalBasis{3, Float64}())
    Er = TensND.express(E, TensND.RotatedBasis(0.3, 1.1, -0.4))
    @test !(TensND.components(Er) ≈ TensND.components(E))
    for x in ((0.3, 0.1, 0.2), (0.8, -0.3, 0.0), (1.5, 0.2, 0.1))
        @test lc_cc(local_flux(f, x, Er)) ≈ lc_cc(local_flux(f, x, E))
        @test collect(local_displacement(f, x, Er)) ≈ collect(local_displacement(f, x, E))
    end
end

# The vector fields and averages are order-1 TensND tensors; their components
# are the former `Vec`, checked against the concentration tensors, and they
# follow a rotation of the whole configuration (loading, point and axis).
@testset "LayeredCylinder — vector results are order-1 tensors" begin
    rng = Xoshiro(5)
    # `local`: the testset binds `cyl` and `cylK` too, and a nested function that
    # assigns an enclosing local rebinds it, so `build(axr)` would replace them.
    function build(ax)
        local cyl, cylK
        cyl = LayeredCylinder((0.6, 1.0), (lc_ti(30.0, 12.0, 9.0, 150.0, 14.0; axis = ax), lc_ti(4.0, 2.0, 1.5, 7.0, 1.5; axis = ax)); axis = ax)
        cylK = LayeredCylinder((0.6, 1.0), (lc_K(5.0, 7.0; axis = ax), lc_K(1.0, 2.0; axis = ax)); axis = ax)
        return (
            cyl, LayeredCylinderFields(cyl, lc_ti(5.0, 1.0, 2.0, 9.0, 3.0; axis = ax)),
            cylK, LayeredCylinderTransportFields(cylK, lc_K(2.0, 3.0; axis = ax)), lc_K(2.0, 3.0; axis = ax),
        )
    end
    ax = (0.0, 0.0, 1.0)
    cyl, f, cylK, g, K0 = build(ax)
    E = TensND.static_tens([0.3 0.1 -0.2; 0.1 -0.4 0.25; -0.2 0.25 0.7], TensND.CanonicalBasis{3, Float64}())
    G = [0.3, -0.2, 0.9]
    pts = ((0.3, 0.2, 0.1), (0.7, 0.2, 0.4), (1.5, -0.4, 0.2))      # fiber, coating, matrix

    @testset "type and components" begin
        for x in pts
            for v in (local_displacement(f, x, E), local_gradient(g, x, G), local_flux(g, x, G))
                @test v isa TensND.AbstractTens{1, 3, Float64}
            end
            A = lc_cc(local_gradient_gradient_concentration(g, x))
            Φ = lc_cc(local_flux_gradient_concentration(g, x))
            @test collect(components(local_gradient(g, x, G))) ≈ Matrix(A) * G rtol = 1.0e-13
            @test collect(components(local_flux(g, x, G))) ≈ Matrix(Φ) * G rtol = 1.0e-13
        end
        @test components(local_displacement(f, pts[1], E)) isa TensND.Vec{3, Float64}
        for v in (
                layer_gradient_average(cylK, K0, G, 1), layer_flux_average(cylK, K0, G, 2),
                cylinder_gradient_average(cylK, K0, G), cylinder_flux_average(cylK, K0, G),
            )
            @test v isa TensND.AbstractTens{1, 3, Float64}
        end
    end

    @testset "derivatives through the tensor" begin
        dualvec(v) = v isa TensND.AbstractTens{1, 3} && eltype(v) <: ForwardDiff.Dual ?
            collect(v) : error("not an order-1 tensor of duals: $(typeof(v))")
        x = pts[2]
        d = ForwardDiff.derivative(t -> dualvec(local_displacement(f, x, t * E)), 0.8)
        @test d ≈ collect(local_displacement(f, x, E)) rtol = 1.0e-12
        gK(p) = LayeredCylinderTransportFields(
            LayeredCylinder((0.6, 1.0), (lc_K(5.0 * p, 7.0), lc_K(1.0, 2.0))), lc_K(2.0, 3.0)
        )
        for (fld, conc) in (
                (local_gradient, local_gradient_gradient_concentration),
                (local_flux, local_flux_gradient_concentration),
            )
            for x in pts[1:2]
                ref = ForwardDiff.derivative(p -> Matrix(lc_cc(conc(gK(p), x))) * G, 1.0)
                @test ForwardDiff.derivative(p -> dualvec(fld(gK(p), x, G)), 1.0) ≈ ref rtol = 1.0e-10
            end
        end
    end

    @testset "objectivity under a random rotation" begin
        R = Matrix(TensND.random_rotation(rng))
        Q = TensND.Tens(R)
        Qᵀ = TensND.Tens(Matrix(transpose(R)))
        axr = Tuple(R * collect(ax))
        _, fr, cylKr, gr, K0r = build(axr)
        Er = (Q ⋅ E) ⋅ Qᵀ
        for x in pts
            xr = Tuple(R * collect(x))
            @test collect(local_displacement(fr, xr, Er)) ≈ collect(Q ⋅ local_displacement(f, x, E)) rtol = 1.0e-10
            for fld in (local_gradient, local_flux)
                @test collect(fld(gr, xr, R * G)) ≈ collect(Q ⋅ fld(g, x, G)) rtol = 1.0e-10
            end
        end
        for avg in (
                (c, K, v) -> layer_gradient_average(c, K, v, 1), (c, K, v) -> layer_flux_average(c, K, v, 2),
                cylinder_gradient_average, cylinder_flux_average,
            )
            @test collect(avg(cylKr, K0r, R * G)) ≈ collect(Q ⋅ avg(cylK, K0, G)) rtol = 1.0e-10
        end
    end
end

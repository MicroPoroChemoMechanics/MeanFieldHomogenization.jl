using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff
using StaticArrays
using Random

# =============================================================================
#  Nested spheres of different centers, conduction.
#
#  References: the layered sphere when the centers coincide; the homogeneous
#  sphere, in closed form, when the layers have the same conductivity, wherever
#  the inner spheres sit; the interface conditions checked point by point on the
#  fields evaluated directly from their series, which no addition theorem
#  enters; the behavior of the dipole under a translation and a rotation of the
#  particle.
# =============================================================================

_exc_K(k) = TensISO{3}(k)
_exc_hindex(n, m) = n * (n + 1) + m + 1
_exc_canon(t) = canonical_components(t)

# Three spheres, none sharing a center, an imperfect interface on each.
const _EXC_RADII = (0.3, 0.6, 1.0)
const _EXC_CENTERS = ((0.05, -0.1, 0.15), (0.02, 0.1, -0.05), (0.0, 0.0, 0.0))
const _EXC_KS = (10.0, 2.0, 0.3)
const _EXC_INTERFACES = (KapitzaInterface(0.3), SurfaceConductiveInterface(0.4), KapitzaInterface(0.1))

@testset "excentered sphere, conduction — equal centers: the layered sphere" begin
    K₀ = _exc_K(1.0)
    perfect = PerfectInterface{Float64}()
    for itf in ((perfect, perfect), (KapitzaInterface(0.3), SurfaceConductiveInterface(0.4)), (SurfaceConductiveInterface(0.7), KapitzaInterface(0.2)))
        ball = LayeredSphere((0.5, 1.0), (_exc_K(10.0), _exc_K(2.0)); interfaces = itf)
        s = ExcenteredSphere((0.5, 1.0), ((0.2, 0.1, -0.3), (0.2, 0.1, -0.3)), (_exc_K(10.0), _exc_K(2.0)); interfaces = itf)
        for f in (gradient_gradient_concentration, flux_gradient_concentration, property_contribution)
            @test _exc_canon(f(s, K₀, K₀; nmax = 3)) ≈ _exc_canon(f(ball, K₀, K₀)) rtol = 1.0e-13
        end
    end
end

@testset "excentered sphere, conduction — one conductivity: the homogeneous sphere" begin
    # the inner spheres are then immaterial, wherever they are
    k₀, k = 1.0, 7.0
    s = ExcenteredSphere(_EXC_RADII, _EXC_CENTERS, (_exc_K(k), _exc_K(k), _exc_K(k)))
    @test _exc_canon(gradient_gradient_concentration(s, _exc_K(k), _exc_K(k₀))) ≈ 3k₀ / (k + 2k₀) * I rtol = 1.0e-13
    @test _exc_canon(flux_gradient_concentration(s, _exc_K(k), _exc_K(k₀))) ≈ 3k₀ * k / (k + 2k₀) * I rtol = 1.0e-13
    # and so is the answer of a scheme
    rve(geom) = (
        r = RVE(); add_phase!(r, :m, Sphere(), Dict(:K => _exc_K(k₀)); fraction = :rest);
        add_phase!(r, :p, geom, Dict(:K => _exc_K(k)); fraction = 0.3); r
    )
    @test _exc_canon(homogenize(rve(s), MoriTanaka(), :K)) ≈ _exc_canon(homogenize(rve(Sphere()), MoriTanaka(), :K)) rtol = 1.0e-12
end

@testset "excentered sphere, conduction — the interface conditions, point by point" begin
    nmax = 18
    k₀ = 1.0
    s = ExcenteredSphere(_EXC_RADII, _EXC_CENTERS, _exc_K.(_EXC_KS); interfaces = _EXC_INTERFACES)
    # a remote gradient of generic direction
    g = SVector(0.3, -0.5, 0.8)
    e = (SVector(1.0, 0.0, 0.0), SVector(0.0, 1.0, 0.0), SVector(0.0, 0.0, 1.0))
    remote = zeros(ComplexF64, (nmax + 1)^2)
    remote[_exc_hindex(1, -1):_exc_hindex(1, 1)] .= [regular_solid_harmonics(e[i], 1)[1, m] for i in 1:3, m in -1:1] \ g
    sol = excentered_conduction_solve(s, k₀, remote; nmax)
    series(c, h) = sum(c[_exc_hindex(n, m)] * h[n, m] for n in 0:nmax for m in (-n):n)
    center(k) = SVector(_EXC_CENTERS[k])
    # the temperature of layer k (4: the matrix) from its series
    function temperature(k, x)
        T = series(k ≤ 3 ? sol.regular[k] : remote, regular_solid_harmonics(x - center(min(k, 3)), nmax))
        k > 1 && (T += series(sol.irregular[k - 1], irregular_solid_harmonics(x - center(k - 1), nmax)))
        return real(T)
    end
    conductivity(k) = k ≤ 3 ? _EXC_KS[k] : k₀
    rng = Random.Xoshiro(1)
    for k in 1:3
        itf, r = _EXC_INTERFACES[k], _EXC_RADII[k]
        # the series carried to the center k converges like (d/r)ⁿ on the sphere k
        d = k == 1 ? 0.0 : norm(center(k) - center(k - 1))
        tol = max(1.0e-12, 20 * (d / r)^nmax)
        for _ in 1:10
            ν = normalize(@SVector randn(rng, 3))
            x = center(k) + r * ν
            grad(j) = ForwardDiff.gradient(z -> temperature(j, z), x)
            T⁻, T⁺ = temperature(k, x), temperature(k + 1, x)
            q⁻, q⁺ = -conductivity(k) * (grad(k) ⋅ ν), -conductivity(k + 1) * (grad(k + 1) ⋅ ν)
            if itf isa KapitzaInterface
                @test abs(T⁺ - T⁻ + itf.resistance * q⁻) ≤ tol
                @test abs(q⁺ - q⁻) ≤ nmax * tol
            else
                # Δₛ T = −∂ᵣᵣ T − (2/r) ∂ᵣ T on a sphere, T being harmonic
                H = ForwardDiff.hessian(z -> temperature(k, z), x)
                Δₛ = -(ν ⋅ (H * ν)) - 2 / r * (grad(k) ⋅ ν)
                @test abs(T⁺ - T⁻) ≤ tol
                @test abs(q⁺ - q⁻ - itf.conductance * Δₛ) ≤ nmax^2 * tol
            end
        end
    end
end

@testset "excentered sphere, conduction — convergence, symmetry, change of frame" begin
    k₀ = 1.0
    particle(centers) = ExcenteredSphere(_EXC_RADII, centers, _exc_K.(_EXC_KS); interfaces = _EXC_INTERFACES)
    s = particle(_EXC_CENTERS)
    D = excentered_dipole(s, k₀; nmax = 24)
    @test norm(D - transpose(D)) ≤ 1.0e-13 * norm(D)                  # reciprocity
    @test norm(excentered_dipole(s, k₀; nmax = 12) - D) ≤ 1.0e-9 * norm(D)
    @test norm(excentered_dipole(s, k₀; nmax = 4) - D) > norm(excentered_dipole(s, k₀; nmax = 8) - D)
    # the eccentricity matters: the same radii about one center give another dipole
    concentric = excentered_dipole(particle(((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0))), k₀; nmax = 4)
    @test norm(D - concentric) > 1.0e-4 * norm(D)
    # a translation of the particle changes nothing, a rotation turns the dipole
    shift = SVector(0.7, -1.1, 0.4)
    @test excentered_dipole(particle(map(c -> Tuple(SVector(c) + shift), _EXC_CENTERS)), k₀; nmax = 24) ≈ D rtol = 1.0e-12
    Q = SMatrix{3, 3}(TensND.rotation_matrix(0.4, 1.1, -0.7))
    rotated = excentered_dipole(particle(map(c -> Tuple(Q * SVector(c)), _EXC_CENTERS)), k₀; nmax = 24)
    @test rotated ≈ Q * D * transpose(Q) rtol = 1.0e-12
    # the three tensors a scheme reads
    K₀ = _exc_K(k₀)
    A, B = gradient_gradient_concentration(s, K₀, K₀; nmax = 24), flux_gradient_concentration(s, K₀, K₀; nmax = 24)
    @test _exc_canon(A) ≈ I + (D + transpose(D)) / 2 rtol = 1.0e-13
    @test _exc_canon(property_contribution(s, K₀, K₀; nmax = 24)) ≈ _exc_canon(B - k₀ * A) rtol = 1.0e-12
    @test layer_count(s) == 3
    @test outer_radius(s) == last(_EXC_RADII)
    @test sum(layer_volume_fraction(s, k) for k in 1:3) ≈ 1
end

@testset "excentered sphere, conduction — derivatives and extended precision" begin
    k₀ = 1.0
    # one conductivity: the closed form of the homogeneous sphere, differentiated
    homogeneous(k) = _exc_canon(
        flux_gradient_concentration(ExcenteredSphere(_EXC_RADII, _EXC_CENTERS, (_exc_K(k), _exc_K(k), _exc_K(k))), _exc_K(k), _exc_K(k₀))
    )[1, 1]
    closed(k) = 3k₀ * k / (k + 2k₀)
    @test ForwardDiff.derivative(homogeneous, 7.0) ≈ ForwardDiff.derivative(closed, 7.0) rtol = 1.0e-12
    @test ForwardDiff.derivative(k -> ForwardDiff.derivative(homogeneous, k), 7.0) ≈
        ForwardDiff.derivative(k -> ForwardDiff.derivative(closed, k), 7.0) rtol = 1.0e-11
    # the position of the core and the resistance of its interface, against a centered difference
    function d33(z, ρ)
        s = ExcenteredSphere(
            (0.4, 1.0), ((0.1, 0.0, z), (0.0, 0.0, 0.0)), (_exc_K(10.0), _exc_K(2.0));
            interfaces = (KapitzaInterface(ρ), PerfectInterface{Float64}())
        )
        return excentered_dipole(s, k₀; nmax = 10)[3, 3]
    end
    h = 1.0e-5
    @test ForwardDiff.derivative(z -> d33(z, 0.3), 0.25) ≈ (d33(0.25 + h, 0.3) - d33(0.25 - h, 0.3)) / 2h rtol = 1.0e-6
    @test ForwardDiff.derivative(ρ -> d33(0.25, ρ), 0.3) ≈ (d33(0.25, 0.3 + h) - d33(0.25, 0.3 - h)) / 2h rtol = 1.0e-7
    # by symmetry the dipole is even in the offset of the core
    @test abs(ForwardDiff.derivative(z -> d33(z, 0.3), 0.0)) ≤ 1.0e-12
    # extended precision: the homogeneous sphere to the digits of the data
    setprecision(BigFloat, 256) do
        b = big.(_EXC_RADII)
        c = map(x -> big.(x), _EXC_CENTERS)
        k = big(7.0)
        s = ExcenteredSphere(b, c, (_exc_K(k), _exc_K(k), _exc_K(k)))
        B = _exc_canon(flux_gradient_concentration(s, _exc_K(k), _exc_K(big(1.0)); nmax = 6))
        @test eltype(B) === BigFloat
        @test abs(B[1, 1] / (3k / (k + 2)) - 1) < 1.0e-70
    end
end

@testset "excentered sphere — what is refused" begin
    K = _exc_K(2.0)
    @test_throws ArgumentError ExcenteredSphere((0.5, 1.0), ((0.0, 0.0, 0.6), (0.0, 0.0, 0.0)), (K, K))   # the core crosses the shell
    @test_throws ArgumentError ExcenteredSphere((-0.5, 1.0), ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0)), (K, K))
    @test_throws ArgumentError ExcenteredSphere((0.5, 1.0), ((0.0, 0.0), (0.0, 0.0, 0.0)), (K, K))
    s = ExcenteredSphere((0.5, 1.0), ((0.0, 0.0, 0.1), (0.0, 0.0, 0.0)), (K, K))
    @test_throws DimensionMismatch excentered_conduction_solve(s, 1.0, zeros(ComplexF64, 5); nmax = 3)
end

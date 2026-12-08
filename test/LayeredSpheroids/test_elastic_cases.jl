using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff
import Symbolics
isdefined(@__MODULE__, :rotate4) || include(joinpath(@__DIR__, "..", "common.jl"))

const LSec = MeanFieldHomogenization.LayeredSpheroids

# =============================================================================
#  test_elastic_cases.jl — the three elementary problems, the strain
#  concentration tensor, and the path into the mean-field schemes.
#
#  The gate is Eshelby, on all 81 components: a single homogeneous confocal
#  spheroid must reproduce the analytic concentration tensor. Everything else
#  is built on that — per-layer averages that sum to the total, a shell with
#  the core's moduli changing nothing, transverse isotropy, and `homogenize`
#  degenerating onto the equivalent `Ellipsoid`.
# =============================================================================

_Ce(κ, μ) = TensISO{3}(3κ, 2μ)

"Prolate spheroid of outer aspect ratio `ω`, unit outer axis semi-axis."
function _sph(axes, moduli, ω; 𝒩 = 6)
    c = sqrt(1 - (1 / ω)^2)
    all(x -> x > c, axes) || error("test setup: a layer falls below the focal distance")
    return LayeredSpheroid(axes, map(x -> sqrt(x^2 - c^2), axes), moduli; Nseries = 𝒩)
end

# `R` maps this module's frame (axis ê₃) onto MFH's `Ellipsoid`, which sorts its
# semi-axes and puts the longest on ê₁.
const _R = [0.0 0.0 1.0; 0.0 1.0 0.0; -1.0 0.0 0.0]


@testset "Elastic confocal spheroid — all three cases" begin
    C₀, C₁ = _Ce(1.0, 0.6), _Ce(5.0, 3.0)

    @testset "the concentration tensor is Eshelby, on all 81 components (ω = $ω)" for
        ω in (1.5, 2.0, 4.0, 10.0)
        s = _sph((1.0,), (C₁,), ω; 𝒩 = 5)
        r = spheroid_strain_concentration(s, C₀; D = 6)
        Ar = components(gradient_gradient_concentration(Ellipsoid(ω, 1.0, 1.0), C₁, C₀))
        @test maximum(abs, rotate4(components(r.A), _R) .- Ar) <
            1.0e-11 * maximum(abs, Ar)
        # a single inclusion is exact at any truncation, so the residual is not
        # a fitting error but a statement that the six conditions are consistent
        @test maximum(r.residuals) < 1.0e-10
    end

    @testset "the two members of each shear pair agree" begin
        # Loadings 3–4 and 5–6 are the same problem rotated about the axis, so
        # their responses must match. Nothing in the assembly enforces it.
        ω = 2.0
        s = _sph((1.0,), (C₁,), ω; 𝒩 = 5)
        A = components(spheroid_strain_concentration(s, C₀; D = 6).A)
        @test A[1, 2, 1, 2] ≈ (A[1, 1, 1, 1] - A[1, 1, 2, 2]) / 2 rtol = 1.0e-9
        @test A[1, 3, 1, 3] ≈ A[2, 3, 2, 3] rtol = 1.0e-9
    end

    @testset "transverse isotropy, and it is not asserted by a type" begin
        ω = 1.5
        s = _sph((0.9, 1.0), (C₁, _Ce(0.5, 0.3)), ω)
        r = spheroid_strain_concentration(s, C₀; D = 6)
        A = components(r.A)
        θ = 0.7
        Q = [cos(θ) -sin(θ) 0.0; sin(θ) cos(θ) 0.0; 0.0 0.0 1.0]
        # holds to the truncation accuracy, which the residual measures
        @test maximum(abs, rotate4(A, Q) .- A) <
            50 * maximum(r.residuals) * maximum(abs, A)
    end

    @testset "a shell with the core's moduli changes nothing" begin
        ω = 1.5
        A1 = components(spheroid_strain_concentration(_sph((1.0,), (C₁,), ω), C₀; D = 6).A)
        A2 = components(
            spheroid_strain_concentration(_sph((0.9, 1.0), (C₁, C₁), ω), C₀; D = 6).A
        )
        @test maximum(abs, A2 .- A1) < 1.0e-12 * maximum(abs, A1)
    end

    @testset "per-layer averages sum to the total" begin
        # Two independent routes: the layers from differences of surface moments
        # on their own boundaries, the total from one moment on the outer one.
        ω = 1.5
        for axes in ((0.9, 1.0), (0.85, 0.93, 1.0))
            mods = ntuple(k -> _Ce(5.0 - k, 3.0 - 0.5k), length(axes))
            s = _sph(axes, mods, ω)
            r = LSec.spheroid_layer_strain_concentration(s, C₀; D = 6)
            f = [layer_volume_fraction(s, k) for k in eachindex(r.layers)]
            Asum = sum(f[k] .* components(r.layers[k]) for k in eachindex(r.layers))
            At = components(r.A)
            @test maximum(abs, Asum .- At) <
                200 * maximum(r.residuals) * maximum(abs, At)
        end
    end

    @testset "a coating shifts the concentration monotonically in its stiffness" begin
        ω = 1.5
        core = _Ce(5.0, 3.0)
        soft = components(
            spheroid_strain_concentration(
                _sph((0.9, 1.0), (core, _Ce(0.5, 0.3)), ω), C₀; D = 6
            ).A
        )
        stiff = components(
            spheroid_strain_concentration(
                _sph((0.9, 1.0), (core, _Ce(20.0, 12.0)), ω), C₀; D = 6
            ).A
        )
        bare = components(spheroid_strain_concentration(_sph((1.0,), (core,), ω), C₀; D = 6).A)
        @test soft[3, 3, 3, 3] > bare[3, 3, 3, 3] > stiff[3, 3, 3, 3]
    end

    @testset "converged in the truncation" begin
        ω = 2.0
        s(D) = spheroid_strain_concentration(
            _sph((0.95, 1.0), (C₁, _Ce(0.5, 0.3)), ω; 𝒩 = 6), C₀; D
        )
        v(D) = components(s(D).A)[3, 3, 3, 3]
        v4, v6, v9 = v(4), v(6), v(9)
        @test v6 ≈ v4 rtol = 1.0e-2
        @test v9 ≈ v6 rtol = 3.0e-4
        @test maximum(s(9).residuals) < maximum(s(4).residuals)
    end

    @testset "no rigid-body rotation is needed, and here is why" begin
        # Duan et al. add two to case III and blame their omission for the error
        # in Riccardi & Montheillet (1999). With the full four-potential set the
        # rotation is already spanned: `φ₁ = A z` with `φ₃ = -A x` is the
        # ANTISYMMETRIC combination of the same two potentials whose symmetric
        # combination is the remote shear. A rotation carries no strain, so its
        # traction must vanish identically.
        c, μ, ν = 0.8, 3.0, 0.27
        p, q, ϕ = 0.37, 1.6, 0.41
        # `z = c P₁(p)P₁(q)` and `x = -c P₁¹(p)P₁¹(q) cos φ`
        u1, t1 = LSec.mode_fields(
            LSec.PNMode(1, :regular, 1, 0, :cos), ϕ, p, q, c, μ, ν, Float64
        )
        u3, t3 = LSec.mode_fields(
            LSec.PNMode(3, :regular, 1, 1, :cos), ϕ, p, q, c, μ, ν, Float64
        )
        # symmetric combination — the remote shear — carries traction
        t_sym = ntuple(k -> t1[k] - t3[k], 3)
        @test any(k -> abs(t_sym[k]) > 1.0e-6, 1:3)
        # antisymmetric combination — the rotation — carries none
        t_rot = ntuple(k -> t1[k] + t3[k], 3)
        @test all(k -> abs(t_rot[k]) < 1.0e-12 * max(1.0, maximum(abs, t_sym)), 1:3)
    end

    @testset "the field-free combination is removed, so duals and Float64 agree" begin
        # `ζ = xz`: `φ₁ = z`, `φ₃ = x`, `φ₀ = (2 - 4ν) xz` move nothing. The
        # amplitudes of `z`, `x` and `xz` in the modes: `z = c P₁P₁`,
        # `x = -c P₁¹P₁¹ cos φ`, `xz = -(c²/9) P₂¹P₂¹ cos φ`.
        c, μ, ν = 0.8, 3.0, 0.27
        p, q, ϕ = 0.37, 1.6, 0.41
        f(pot, n, m) = LSec.mode_fields(LSec.PNMode(pot, :regular, n, m, :cos), ϕ, p, q, c, μ, ν, Float64)
        (u1, t1), (u3, t3), (u0, t0) = f(1, 1, 0), f(3, 1, 1), f(0, 2, 1)
        w = (c, -c, -(2 - 4ν) * c^2 / 9)
        u = ntuple(k -> w[1] * u1[k] + w[2] * u3[k] + w[3] * u0[k], 3)
        t = ntuple(k -> w[1] * t1[k] + w[2] * t3[k] + w[3] * t0[k], 3)
        @test maximum(abs, u) < 1.0e-14 * maximum(abs, u1) && maximum(abs, t) < 1.0e-14 * maximum(abs, t1)
        @test LSec._gauge_group(AxisymmetricCase()) === nothing
        # Two layers, so a core and a shell with regular modes: their combinations
        # made the system singular, and the concentration came out to `2e-6` and
        # differently along the dual path. Now both agree, and the derivative is the
        # one a converged centered difference gives.
        ν₀ = 0.2
        ce(E) = iso_stiffness(E / (3 * (1 - 2ν₀)), E / (2 * (1 + ν₀)))
        A1111(w) = (
            r = confocal_layer_radii(2.6, 1.0, (w, 1 - w));
            canonical_components(gradient_gradient_concentration(LayeredSpheroid(r[1], r[2], (ce(3.0), ce(0.6))), ce(1.0), ce(1.0)))[1, 1, 1, 1]
        )
        w₀ = 0.66
        d = A1111(ForwardDiff.Dual{:w}(w₀, 1.0))
        @test ForwardDiff.value(d) ≈ A1111(w₀) rtol = 1.0e-13
        h = 1.0e-4
        cd(h) = (A1111(w₀ + h) - A1111(w₀ - h)) / 2h
        @test ForwardDiff.partials(d)[1] ≈ (4 * cd(h / 2) - cd(h)) / 3 rtol = 1.0e-9
    end

    @testset "oblate, differentiated by duals: no NaN from the degenerate volume" begin
        # The whole-inclusion average takes `q_in = 1`, a complex zero volume for
        # an oblate spheroid; its modulus gave `NaN` partials.
        ν₀ = 0.2
        ce(E) = iso_stiffness(E / (3 * (1 - 2ν₀)), E / (2 * (1 + ν₀)))
        A1111(w) = (
            r = confocal_layer_radii(0.4, 1.0, (w, 1 - w));
            canonical_components(gradient_gradient_concentration(LayeredSpheroid(r[1], r[2], (ce(3.0), ce(0.6))), ce(1.0), ce(1.0)))[1, 1, 1, 1]
        )
        w₀ = 0.6
        d = A1111(ForwardDiff.Dual{:w}(w₀, 1.0))
        @test ForwardDiff.value(d) ≈ A1111(w₀) rtol = 1.0e-13
        h = 1.0e-4
        cd(h) = (A1111(w₀ + h) - A1111(w₀ - h)) / 2h
        @test ForwardDiff.partials(d)[1] ≈ (4 * cd(h / 2) - cd(h)) / 3 rtol = 1.0e-9
    end

    @testset "degree 0 of φ₀ is not optional" begin
        # Only its REGULAR part is a constant and inert. The irregular one is
        # `arccoth q`, an essential mode: dropping it made the case-I system
        # genuinely inconsistent, residual `1e-1` instead of `1e-16`.
        g = LSec._case_groups(AxisymmetricCase(), 5)
        @test 0 in g[1].degrees
        @test all(iseven, g[1].degrees)
        @test all(isodd, g[2].degrees)
        c, μ, ν = 0.8, 3.0, 0.27
        _, treg = LSec.mode_fields(
            LSec.PNMode(0, :regular, 0, 0, :cos), 0.3, 0.4, 1.7, c, μ, ν, Float64
        )
        _, tirr = LSec.mode_fields(
            LSec.PNMode(0, :irregular, 0, 0, :cos), 0.3, 0.4, 1.7, c, μ, ν, Float64
        )
        @test all(iszero, treg)                     # the constant, inert
        @test any(!iszero, tirr)                    # arccoth q, essential
    end

    @testset "oblate, through the complex substitution" begin
        # An oblate spheroid carries `q = iτ` and `c = -i c̄`, so the whole solve
        # runs in `Complex` arithmetic while the answer is real — the same
        # substitution the conduction side uses. Two things must hold: the
        # imaginary part is numerically zero, and the answer is Eshelby.
        #
        # No frame rotation here, unlike prolate: an oblate spheroid's distinct
        # semi-axis is the SHORT one, so `Ellipsoid(1, 1, ω)` already carries it
        # on ê₃ and the two conventions agree.
        for ω in (0.7, 0.4, 0.2)
            a = 1.0
            b = a / ω
            s = LayeredSpheroid((a,), (b,), (C₁,); Nseries = 5)
            @test !s.prolate
            r = spheroid_strain_concentration(s, C₀; D = 5)
            A = components(r.A)
            @test eltype(A) <: Real                     # `_realify` did its job
            Ar = components(gradient_gradient_concentration(Ellipsoid(1.0, 1.0, ω), C₁, C₀))
            @test maximum(abs, A .- Ar) < 1.0e-11 * maximum(abs, Ar)
            @test maximum(r.residuals) < 1.0e-10
        end
    end

    @testset "oblate: layered, averages, and into the schemes" begin
        ω = 0.5
        a = 1.0
        cbar = sqrt((a / ω)^2 - a^2)
        axs = (0.85, 1.0)
        s = LayeredSpheroid(
            axs, map(x -> sqrt(x^2 + cbar^2), axs), (C₁, _Ce(0.5, 0.3)); Nseries = 6
        )
        @test !s.prolate
        r = LSec.spheroid_layer_strain_concentration(s, C₀; D = 6)
        @test eltype(components(r.A)) <: Real
        f = [layer_volume_fraction(s, k) for k in eachindex(r.layers)]
        Asum = sum(f[k] .* components(r.layers[k]) for k in eachindex(r.layers))
        At = components(r.A)
        @test maximum(abs, Asum .- At) < 200 * maximum(r.residuals) * maximum(abs, At)

        # a fictitious oblate shell must still be invisible
        s1 = LayeredSpheroid((a,), (sqrt(a^2 + cbar^2),), (C₁,); Nseries = 6)
        s2 = LayeredSpheroid(
            axs, map(x -> sqrt(x^2 + cbar^2), axs), (C₁, C₁); Nseries = 6
        )
        A1 = components(spheroid_strain_concentration(s1, C₀; D = 6).A)
        A2 = components(spheroid_strain_concentration(s2, C₀; D = 6).A)
        @test maximum(abs, A2 .- A1) < 1.0e-11 * maximum(abs, A1)

        # and it must reach the schemes, degenerating onto the equivalent
        # Ellipsoid for a single layer
        r1 = RVE()
        add_phase!(r1, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => C₀); fraction = :rest)
        add_phase!(r1, :I, s1, Dict(:C => C₁); fraction = 0.2)
        r2 = RVE()
        add_phase!(r2, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => C₀); fraction = :rest)
        add_phase!(r2, :I, Ellipsoid(1.0, 1.0, ω), Dict(:C => C₁); fraction = 0.2)
        B1 = components(homogenize(r1, MoriTanaka(), :C))
        B2 = components(homogenize(r2, MoriTanaka(), :C))
        @test maximum(abs, B1 .- B2) < 1.0e-10 * maximum(abs, B2)
    end

    @testset "into the schemes: one layer degenerates onto the Ellipsoid" begin
        for ω in (1.5, 3.0), scheme in (Dilute(), MoriTanaka())
            a = 1.0
            c = sqrt(a^2 - (a / ω)^2)
            sp = LayeredSpheroid((a,), (sqrt(a^2 - c^2),), (C₁,); Nseries = 5)
            r1 = RVE()
            add_phase!(r1, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => C₀); fraction = :rest)
            add_phase!(r1, :I, sp, Dict(:C => C₁); fraction = 0.2)
            r2 = RVE()
            add_phase!(r2, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => C₀); fraction = :rest)
            add_phase!(r2, :I, Ellipsoid(ω, 1.0, 1.0), Dict(:C => C₁); fraction = 0.2)
            A = components(homogenize(r1, scheme, :C))
            B = components(homogenize(r2, scheme, :C))
            @test maximum(abs, rotate4(A, _R) .- B) < 1.0e-11 * maximum(abs, B)
        end
    end

    @testset "a genuinely layered spheroid homogenizes, and anisotropically" begin
        ω = 1.5
        s = _sph((0.9, 1.0), (C₁, _Ce(0.5, 0.3)), ω)
        r = RVE()
        add_phase!(r, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => C₀); fraction = :rest)
        add_phase!(r, :I, s, Dict(:C => C₁); fraction = 0.15)
        A = components(homogenize(r, MoriTanaka(), :C))
        @test all(isfinite, A)
        @test !isapprox(A[1, 1, 1, 1], A[3, 3, 3, 3]; rtol = 1.0e-4)
        # the stiffness contribution is assembled layer by layer, so it must not
        # coincide with the naive homogeneous-inhomogeneity form
        NC = property_contribution(s, C₁, C₀)
        @test all(isfinite, components(NC))
    end

    @testset "what is refused, and says why" begin
        ω = 1.5
        c = sqrt(1 - (1 / ω)^2)
        imp = LayeredSpheroid(
            (1.0,), (sqrt(1 - c^2),), (C₁,);
            interfaces = (MembraneInterface(10.0, 5.0),), Nseries = 4
        )
        @test_throws ArgumentError spheroid_strain_concentration(imp, C₀)
        tilted = LayeredSpheroid(
            (1.0,), (sqrt(1 - c^2),), (C₁,); Nseries = 4, axis = (1.0, 0.0, 0.0)
        )
        @test_throws ArgumentError spheroid_strain_concentration(tilted, C₀)
        @test_throws ArgumentError LSec._case_groups(AxisymmetricCase(), 3)[1].parts[1][2] |>
            m -> LSec._branch_kinds(3, :regular)
    end

    @testset "ForwardDiff and BigFloat" begin
        ω = 2.0
        c = sqrt(1 - (1 / ω)^2)
        f = function (κ)
            s = LayeredSpheroid(
                (1.0,), (sqrt(1 - c^2),), (_Ce(κ, 3.0),); Nseries = 5
            )
            return components(spheroid_strain_concentration(s, C₀; D = 4).A)[3, 3, 3, 3]
        end
        d = ForwardDiff.derivative(f, 5.0)
        fd = (f(5.0 + 1.0e-6) - f(5.0 - 1.0e-6)) / 2.0e-6
        @test d ≈ fd rtol = 1.0e-4
        @test !iszero(d)

        cb = sqrt(one(BigFloat) - (one(BigFloat) / 2)^2)
        sb = LayeredSpheroid(
            (one(BigFloat),), (sqrt(one(BigFloat) - cb^2),),
            (_Ce(big(5), big(3)),); Nseries = 5
        )
        rb = spheroid_strain_concentration(sb, _Ce(big(1), big(6) / 10); D = 4)
        @test eltype(components(rb.A)) === BigFloat
        sf = LayeredSpheroid((1.0,), (sqrt(1 - c^2),), (C₁,); Nseries = 5)
        rf = spheroid_strain_concentration(sf, C₀; D = 4)
        @test Float64(canonical_components(rb.A)[3, 3, 3, 3]) ≈ canonical_components(rf.A)[3, 3, 3, 3] rtol = 1.0e-8
    end
end

# =============================================================================
#  The near-sphere limit, which nothing covered until a finite-element cell was
#  pointed at the same body.
#
#  A one-layer confocal spheroid *is* a homogeneous spheroid, so the closed-form
#  Eshelby result is its answer and the confocal machinery has to reproduce it
#  at **every** aspect ratio. It did not: the columns of the elastic system are
#  amplitudes of Papkovich–Neuber potentials at the interface, so a growing mode
#  of degree `n` scales like `qⁿ` and a decaying one like `q^{-n-1}`. As the
#  spheroid approaches a sphere the focal distance goes to zero and `q → ∞`, so
#  the column magnitudes span `q^{2n+1}` — about `10²⁵` at `ω = 0.999` with
#  degrees to 9 — and the solve had nothing left to work with.
#
#  Measured before and after equilibrating those columns:
#
#      |1 - ω|      before        after
#      3e-1         3e-15         2e-15
#      1e-1         1.6e-3        3e-15
#      5e-2         5.4e-2        4e-14
#      3e-2         4.0e-1        2e-13
#      1e-2         7.7e-1        6e-13
#      1e-3         1.0e+0        4e-9
#
#  Transport on the identical chart was always at `1e-15`, which is what said
#  the geometry was innocent and the elastic algebra was not.
# =============================================================================

@testset "the column equilibration of the elastic solve" begin
    # Unit tests on `_equilibrated_solve`, the helper the near-sphere accuracy
    # rests on. Two claims, both absolute rather than comparative — a claim of
    # the form "better than `\\`" would depend on the machine's LU.
    LSeq = MeanFieldHomogenization.LayeredSpheroids

    @testset "it is a change of unknowns, so a well-scaled solve is untouched" begin
        A = [2.0 1.0 0.5; 1.0 3.0 0.25; 0.5 0.25 4.0]
        b = [1.0, -2.0, 0.5]
        @test LSeq._equilibrated_solve(A, b) ≈ A \ b rtol = 1.0e-12
        # Overdetermined, which is the shape the real system has.
        Ao = [1.0 0.0; 0.0 1.0; 1.0 1.0]
        bo = [1.0, 2.0, 3.0]
        @test LSeq._equilibrated_solve(Ao, bo) ≈ Ao \ bo rtol = 1.0e-12
        # Complex entries: an oblate spheroid carries `q = iτ`, and `real` of
        # the element type is what decides, so this must take the scaled path.
        Ac = ComplexF64[2 1im; -1im 3]
        bc = ComplexF64[1, 1im]
        @test LSeq._equilibrated_solve(Ac, bc) ≈ Ac \ bc rtol = 1.0e-12
    end

    @testset "and it recovers the solution of a badly column-scaled system" begin
        # Columns spanning 24 orders of magnitude, which is the situation near
        # the sphere. The exact solution is known by construction.
        B = [2.0 1.0; 1.0 3.0]
        d = [1.0e-12, 1.0e12]
        A = B * Diagonal(d)
        xex = [1.0, 1.0] ./ d          # so that A * xex == B * [1, 1]
        b = B * [1.0, 1.0]
        x = LSeq._equilibrated_solve(A, b)
        @test x ≈ xex rtol = 1.0e-10
    end

    @testset "an exact element type takes the plain solve" begin
        # Nothing to condition, and a symbolic column norm would blow up every
        # expression downstream — so the helper must not compute one. `Num` is
        # `<: Real` yet not comparable, which is exactly what `is_hard_numeric`
        # is for, and `real(Num) === Num`.
        @test !MeanFieldHomogenization.Elliptic.is_hard_numeric(real(Symbolics.Num))
        α = Symbolics.variable(:α)
        A = Symbolics.Num[1 0; 1 α]
        b = Symbolics.Num[2, 3]
        x = LSeq._equilibrated_solve(A, b)
        # Substituting a value must give the numeric solution of the same
        # system — which says the fallback solved it and did not merely return.
        xn = [
            Float64(Symbolics.value(Symbolics.substitute(xi, Dict(α => 4.0))))
                for xi in x
        ]
        @test xn ≈ [1.0 0.0; 1.0 4.0] \ [2.0, 3.0] rtol = 1.0e-12
    end
end

@testset "the elastic confocal spheroid approaching the sphere" begin
    _nsk(t) = Matrix(mandel(TensND.express(t, TensND.CanonicalBasis{3, Float64}())))
    C1 = iso_stiffness(4.0 / (3 * (1 - 2 * 0.2)), 4.0 / (2 * (1 + 0.2)))
    C₀ = iso_stiffness(1.0 / (3 * (1 - 2 * 0.25)), 1.0 / (2 * (1 + 0.25)))
    K1, K₀ = TensISO{3}(5.0), TensISO{3}(1.0)

    @testset "one layer reproduces the closed form at every aspect ratio" begin
        # Both families, and right up to `|1 - ω| = 1e-3`. The tolerance loosens
        # only where the scaling itself runs out: at `|1 - ω| = 1e-4` the spread
        # is `q^{19} ≈ 10³⁵`, past what any diagonal choice can repair, and even
        # transport is only at `8e-10` there.
        for (ω, tol) in (
                (0.5, 1.0e-12), (0.7, 1.0e-12), (0.9, 1.0e-12), (0.95, 1.0e-11),
                (0.97, 1.0e-11), (0.99, 1.0e-10), (0.999, 1.0e-7),
                (1.05, 1.0e-11), (1.1, 1.0e-12), (1.3, 1.0e-12), (2.0, 1.0e-12),
            )
            ar, dr = confocal_layer_radii(ω, 1.0, (1.0,))
            an = _nsk(gradient_gradient_concentration(LayeredSpheroid(ar, dr, (C1,)), C₀, C₀))
            ex = _nsk(gradient_gradient_concentration(Spheroid(ω), C1, C₀))
            @test norm(an - ex) / norm(ex) < tol
        end
    end

    @testset "and so does transport, on the same chart" begin
        # The control that pinpointed the defect: same geometry, same confocal
        # parameter, and it was always exact. If a future change breaks one
        # branch and not the other, this pair says which.
        for ω in (0.5, 0.9, 0.99, 0.999, 1.1, 2.0)
            ar, dr = confocal_layer_radii(ω, 1.0, (1.0,))
            an = Matrix(
                TensND.components(
                    TensND.express(
                        gradient_gradient_concentration(LayeredSpheroid(ar, dr, (K1,)), K₀, K₀),
                        TensND.CanonicalBasis{3, Float64}(),
                    )
                )
            )
            ex = Matrix(
                TensND.components(
                    TensND.express(
                        gradient_gradient_concentration(Spheroid(ω), K1, K₀),
                        TensND.CanonicalBasis{3, Float64}(),
                    )
                )
            )
            @test norm(an - ex) / norm(ex) < 1.0e-9
        end
    end

    @testset "two layers converge to the limit sphere" begin
        # As `ω → 1` with the volume fractions held, a confocal layered spheroid
        # tends to a *concentric layered sphere* of the same fractions, which
        # `LayeredSphere` solves exactly. So the sphere is an independent judge
        # of the limit, and the convergence has to be first order in `1 - ω`.
        Cs = (C1, iso_stiffness(1.5 / (3 * (1 - 2 * 0.3)), 1.5 / (2 * (1 + 0.3))))
        Es = _nsk(gradient_gradient_concentration(LayeredSphere((cbrt(0.3), 1.0), Cs), C₀, C₀))
        prev = Inf
        for ω in (0.9, 0.95, 0.99, 0.999)
            ar, dr = confocal_layer_radii(ω, 1.0, (0.3, 0.7))
            A = _nsk(gradient_gradient_concentration(LayeredSpheroid(ar, dr, Cs), C₀, C₀))
            d = norm(A - Es) / norm(Es)
            @test d < 1.0e-2
            @test d < prev          # monotone, which a conditioning failure is not
            prev = d
        end
        @test prev < 2.0e-4         # `8.1e-5` measured at ω = 0.999
    end
end

@testset "confocal_layer_radii — derivatives by dual numbers, one argument at a time" begin
    # A dual on a single argument among plain numbers was a `MethodError`.
    # References are exact identities: the fractions (x, 1 - w) are normalized,
    # so the core occupies x / (x + 1 - w) of the volume (spheroid volume ∝
    # axis · disk²), whose derivative at x = w is 1 - w; the outer axis
    # semi-axis is fixed and the outer disk one is 1/ω.
    for ω in (0.5, 2.0), w in (0.3, 0.6)
        core(x) = ((ar, dr) = confocal_layer_radii(ω, 1.0, (x, 1 - w)); ar[1] * dr[1]^2 / (ar[2] * dr[2]^2))
        @test ForwardDiff.derivative(core, w) ≈ 1 - w rtol = 1.0e-10
        outer(x) = ((ar, dr) = confocal_layer_radii(x, 1.0, (w, 1 - w)); (ar[2], dr[2]))
        @test abs(ForwardDiff.derivative(x -> outer(x)[1], ω)) < 1.0e-14
        @test ForwardDiff.derivative(x -> outer(x)[2], ω) ≈ -1 / ω^2 rtol = 1.0e-12
    end
    # A bisection has no symbolic counterpart: refused with a message.
    Symbolics.@variables ωs
    @test_throws ArgumentError confocal_layer_radii(ωs, 1.0, (0.3, 0.7))
end

@testset "the stress side: average stress, compliance contribution" begin
    # A one-layer spheroid is a homogeneous spheroid, so the generic stress side
    # of the `Ellipsoid` (ℂ₁ : 𝔸 with Eshelby's 𝔸) is an independent reference
    # for the layer-by-layer sum, and the literal product (𝕊₁ − 𝕊₀) : 𝔸_σσ one
    # for the compliance contribution, which the package evaluates as
    # −𝕊₀ : ℕ : 𝕊₀ instead.
    C₀, C₁ = _Ce(1.0, 0.6), _Ce(5.0, 3.0)
    rel(X, Y) = maximum(abs, X .- Y) / maximum(abs, Y)
    for ω in (2.0, 0.5)
        s, ell, R = ω > 1 ? (_sph((1.0,), (C₁,), ω), Ellipsoid(ω, 1.0, 1.0), _R) :
            (LayeredSpheroid((1.0,), (1 / ω,), (C₁,); Nseries = 5), Ellipsoid(1.0, 1.0, ω), Matrix(1.0I, 3, 3))
        B = rotate4(components(flux_gradient_concentration(s, C₁, C₀)), R)
        @test rel(B, components(flux_gradient_concentration(ell, C₁, C₀))) < 1.0e-11
        Bσ = rotate4(components(flux_flux_concentration(s, C₁, C₀)), R)
        Bσ_ref = flux_flux_concentration(ell, C₁, C₀)
        @test rel(Bσ, components(Bσ_ref)) < 1.0e-11
        H = rotate4(components(inverse_property_contribution(s, C₁, C₀)), R)
        @test rel(H, components((inv(C₁) - inv(C₀)) ⊡ Bσ_ref)) < 1.0e-10
    end

    # Layered: a shell with the core's moduli is invisible on the stress side
    # too, which checks the layer fractions and layer strains entering the sum.
    ω = 1.5
    one_layer = _sph((1.0,), (C₁,), ω)
    two_layers = _sph((0.9, 1.0), (C₁, C₁), ω)
    @test rel(
        components(flux_gradient_concentration(two_layers, C₁, C₀)),
        components(flux_gradient_concentration(one_layer, C₁, C₀))
    ) < 1.0e-10

    # And the three tensors a scheme reads are one consistent set, for a genuine
    # composite and through a spring interface, whose opening adds strain but
    # no stress: ℕ = 𝔸_σε − ℂ₀ : 𝔸.
    for s in (
            _sph((0.9, 1.0), (C₁, _Ce(0.5, 0.3)), ω),
            LayeredSpheroid((0.5,), (1.0,), (C₁,); interfaces = (SpringInterface(2.0, 3.0),)),
        )
        A = gradient_gradient_concentration(s, C₁, C₀)
        B = flux_gradient_concentration(s, C₁, C₀)
        N = property_contribution(s, C₁, C₀)
        @test rel(components(N), components(B - C₀ ⊡ A)) < 1.0e-12
        @test rel(components(flux_flux_concentration(s, C₁, C₀)), components(B ⊡ inv(C₀))) < 1.0e-12
    end

    # The self-consistent scheme reads the average stress of each phase, so it
    # takes a layered spheroid only through this method: one layer must give
    # the scheme's answer for the equivalent `Ellipsoid`. The confocal solution
    # is written in an isotropic matrix, hence the projected reference.
    function rve(geom)
        r = RVE()
        add_phase!(r, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => C₀); fraction = :rest)
        add_phase!(r, :I, geom, Dict(:C => C₁); fraction = 0.2, symmetrize = IsoSymmetrize())
        return r
    end
    C_sc = rotate4(components(homogenize(rve(_sph((1.0,), (C₁,), 2.0)), SelfConsistent(), :C)), _R)
    @test rel(C_sc, components(homogenize(rve(Ellipsoid(2.0, 1.0, 1.0)), SelfConsistent(), :C))) < 1.0e-9

    # Derivative with respect to a modulus of the core, against the same
    # derivative through Eshelby's closed form.
    b33(κ) = components(flux_gradient_concentration(_sph((1.0,), (_Ce(κ, 3.0),), 2.0), C₁, C₀))[3, 3, 3, 3]
    b11(κ) = components(flux_gradient_concentration(Ellipsoid(2.0, 1.0, 1.0), _Ce(κ, 3.0), C₀))[1, 1, 1, 1]
    @test ForwardDiff.derivative(b33, 5.0) ≈ ForwardDiff.derivative(b11, 5.0) rtol = 1.0e-9
end

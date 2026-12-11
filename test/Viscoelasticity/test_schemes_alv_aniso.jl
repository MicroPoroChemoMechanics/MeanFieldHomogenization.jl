using Test, MeanFieldHomogenization, TensND, LinearAlgebra, StaticArrays, ForwardDiff, Random

# =============================================================================
#  test_schemes_alv_aniso.jl: the ALV schemes on the running estimate
#  (`SelfConsistent`, `AsymmetricSelfConsistent`, `DifferentialScheme`) when
#  their phases take that estimate out of the isotropic class: transversely
#  isotropic about the common axis of the phases, dense otherwise, at orders 4
#  and 2 (`_estimate_class`, schemes_alv_sc.jl).
#
#  References, independent of the route under test:
#   1. constant kernels: the elastic estimate of `homogenize` on every diagonal
#      block, nothing below it;
#   2. one relaxation function r(t, s) shared by every phase: the estimate is
#      separable, r̃ ⊗ ℂᵉˡ, with r̃ its trapezoidal matrix and ℂᵉˡ the elastic
#      estimate of the moduli (for the asymmetric scheme with phases of different
#      moduli, ℂᵉˡ is its estimate under constant kernels: the elastic one projects
#      its iterate on the major-symmetric tensors, which the aging one does not);
#   3. a spheroid of aspect ratio 1 ± 1e-9 against the sphere of the isotropic
#      route;
#   4. cells averaged with `symmetrize = :iso`: the values of the isotropic route,
#      computed before the anisotropic classes were added;
#   5. ForwardDiff through the scheme against ForwardDiff through reference 2.
# =============================================================================

const _SAA_RNG = Xoshiro(20261210)
const _SAA_E3 = (0.0, 0.0, 1.0)
const _SAA_TIMES = [0.0, 0.5, 2.0]
const _SAA_SEP_TIMES = [0.0, 0.3, 1.0, 2.5]

_saa_r(p) = (t, s) -> exp(-(t - s) / (p + s))
_saa_mandel(t) = TensND.mandel(TensND.canonical_components(t); symmetrize = true)
_saa_block(M, d, p, q) = M[(d * (p - 1) + 1):(d * p), (d * (q - 1) + 1):(d * q)]
_saa_relerr(A, B) = norm(A - B) / norm(B)

# The schemes, the iterations converged far below the tolerances tested.
_saa_schemes() = (
    SelfConsistent(reltol = 1.0e-13),
    AsymmetricSelfConsistent(:M; reltol = 1.0e-13),
    DifferentialScheme(abstol = 1.0e-11, reltol = 1.0e-11),
)

# A cell of a host `M` of shape `host` and inclusion phases (name, shape, modulus,
# fraction), each modulus passed through `w` (identity, `heaviside_law`, a
# separable law).
function _saa_cell(w, C_M, phases; prop = :C, host = Sphere(), sym = :none)
    r = RVE()
    add_phase!(r, :M, host, Dict(prop => w(C_M)); fraction = :rest)
    for (name, shape, C, f) in phases
        add_phase!(r, name, shape, Dict(prop => w(C)); fraction = f, symmetrize = sym)
    end
    return r
end

# The largest relative gap of the diagonal blocks to the elastic estimate `E`, and the
# largest entry below them.
function _saa_elastic_gap(R, E)
    M, d = Matrix(R), size(E, 1)
    n = size(M, 1) ÷ d
    diag = maximum(i -> _saa_relerr(_saa_block(M, d, i, i), E), 1:n)
    below = maximum([maximum(abs, _saa_block(M, d, i, j)) for i in 1:n for j in 1:(i - 1)])
    return diag, below
end

_saa_elastic(cell_of, scheme, prop) = prop === :C ?
    _saa_mandel(homogenize(cell_of(identity), scheme, prop)) :
    Array(TensND.canonical_components(homogenize(cell_of(identity), scheme, prop)))

const _SAA_CM = TensISO{3}(3 * 10.0, 2 * 4.0)
const _SAA_CI = TensISO{3}(3 * 50.0, 2 * 20.0)
const _SAA_TM = TensTI{4}(40.0, 6.0, 3.0, 1.5, 2.0, _SAA_E3)
const _SAA_TI = TensTI{4}(120.0, 30.0, 10.0, 20.0, 25.0, _SAA_E3)

@testset "ALV schemes on an anisotropic running estimate: the elastic limit" begin
    angles = Tuple(2π .* rand(_SAA_RNG, 3))
    tilted = Spheroid(0.3; euler_angles = angles)
    cases = (
        ("aligned oblate spheroids", _SAA_CM, ((:I, Spheroid(0.3), _SAA_CI, 0.3),), TensTI{4}),
        ("spheres in a transversely isotropic matrix", _SAA_TM, ((:I, Sphere(), _SAA_TI, 0.3),), TensTI{4}),
        ("a triaxial ellipsoid", _SAA_CM, ((:I, Ellipsoid(1.0, 0.6, 0.3), _SAA_CI, 0.3),), Any),
        ("spheroids of a random axis", _SAA_CM, ((:I, tilted, _SAA_CI, 0.3),), TensTI{4}),
    )
    for (label, C_M, phases, class) in cases, scheme in _saa_schemes()
        cell_of = w -> _saa_cell(w, C_M, phases)
        R = homogenize_alv(cell_of(heaviside_law), scheme, :C; times = _SAA_TIMES)
        @test R.class isa class
        diag, below = _saa_elastic_gap(R, _saa_elastic(cell_of, scheme, :C))
        @test diag < 1.0e-8
        @test below < 1.0e-10
    end
    # The transversely isotropic estimate of tilted spheroids is about their axis.
    R = homogenize_alv(_saa_cell(heaviside_law, _SAA_CM, ((:I, tilted, _SAA_CI, 0.3),)), SelfConsistent(), :C; times = _SAA_TIMES)
    @test TensND.isparallel(TensND.axis(R.class), TensND.tens_basis(tilted.basis, 3))
    # So is that of the differential scheme, which integrates a full matrix.
    R = homogenize_alv(_saa_cell(heaviside_law, _SAA_CM, ((:I, tilted, _SAA_CI, 0.3),)), DifferentialScheme(), :C; times = _SAA_TIMES)
    @test R.class isa TensTI{4} && TensND.isparallel(TensND.axis(R.class), TensND.tens_basis(tilted.basis, 3))
    # A spheroid of axis e₃ with an orientation average about e₃ keeps the class.
    ti_avg = _saa_cell(heaviside_law, _SAA_CM, ((:I, Spheroid(0.3), _SAA_CI, 0.3),); sym = TISymmetrize(_SAA_E3))
    @test homogenize_alv(ti_avg, SelfConsistent(), :C; times = _SAA_TIMES).class isa TensTI{4}
end

@testset "ALV schemes on an anisotropic running estimate: aligned ellipses of the plane" begin
    C₀ = plane_strain_stiffness(iso_stiffness_young_poisson(70.0, 0.25))
    C₁ = plane_strain_stiffness(iso_stiffness_young_poisson(200.0, 0.3))
    cell_of = w -> begin
        r = RVE(; distribution_shape = Circle())
        add_phase!(r, :M, Circle(), Dict(:C => w(C₀)); fraction = :rest)
        add_phase!(r, :I, Ellipsoid(3.0, 1.0), Dict(:C => w(C₁)); fraction = 0.2)
        r
    end
    scheme = SelfConsistent(reltol = 1.0e-13)
    R = homogenize_alv(cell_of(heaviside_law), scheme, :C; times = _SAA_TIMES)
    diag, below = _saa_elastic_gap(R, _saa_elastic(cell_of, scheme, :C))
    @test diag < 1.0e-10
    @test below < 1.0e-10
end

@testset "ALV schemes on an anisotropic running estimate: one relaxation function" begin
    r = _saa_r(0.5)
    r̃ = trapezoidal_matrix(ViscoLaw(r), _SAA_SEP_TIMES)
    separable(C) = ViscoLaw((t, s) -> r(t, s) * C)
    for (C_M, phases) in (
                (_SAA_CM, ((:I, Spheroid(0.3), _SAA_CI, 0.3),)),
                (_SAA_TM, ((:I, Spheroid(2.5), _SAA_TI, 0.2), (:J, Sphere(), _SAA_CI, 0.1))),
            ), scheme in _saa_schemes()
        cell_of = w -> _saa_cell(w, C_M, phases)
        R = homogenize_alv(cell_of(separable), scheme, :C; times = _SAA_SEP_TIMES)
        @test R.class isa TensTI{4}
        E = scheme isa AsymmetricSelfConsistent && length(phases) > 1 ?
            _saa_block(Matrix(homogenize_alv(cell_of(heaviside_law), scheme, :C; times = _SAA_SEP_TIMES)), 6, 1, 1) :
            _saa_elastic(cell_of, scheme, :C)
        @test _saa_relerr(Matrix(R), kron(r̃, E)) < 1.0e-8
    end
end

@testset "ALV schemes on an anisotropic running estimate: the isotropic limit" begin
    # A spheroid of aspect ratio 1 ± 1e-9 runs on the transversely isotropic class;
    # the sphere, on the isotropic one.
    law = ViscoLaw((t, s) -> (1 - 0.5exp(-s)) * TensISO{3}(3 * (2 + 20exp(-(t - s) / 3)), 2 * (1 + 9exp(-(t - s)))))
    sphere = homogenize_alv(_saa_cell(identity, law, ((:I, Sphere(), heaviside_law(_SAA_CI), 0.3),)), SelfConsistent(reltol = 1.0e-13), :C; times = _SAA_TIMES)
    @test sphere.class isa TensISO{4}
    for ω in (1 - 1.0e-9, 1 + 1.0e-9)
        R = homogenize_alv(_saa_cell(identity, law, ((:I, Spheroid(ω), heaviside_law(_SAA_CI), 0.3),)), SelfConsistent(reltol = 1.0e-13), :C; times = _SAA_TIMES)
        @test R.class isa TensTI{4}
        @test _saa_relerr(Matrix(R), Matrix(sphere)) < 1.0e-8
    end
end

@testset "ALV schemes, isotropic orientation average: the values of the isotropic route" begin
    law = ViscoLaw((t, s) -> (1 - 0.5exp(-s)) * TensISO{3}(3 * (2.0 + 20.0exp(-(t - s) / 3.0)), 2 * (1.0 + 9.0exp(-(t - s)))))
    cell = _saa_cell(identity, law, ((:I, Spheroid(0.3), heaviside_law(TensISO{3}(180.0, 60.0)), 0.2),); sym = :iso)
    expected = (
        (
            SelfConsistent(),
            [43.80428053012288 0.0 0.0; -10.321643191120936 48.33601836065665 0.0; -6.818573371074824 -24.42891425842086 57.3788373163956],
            [14.153355505349076 0.0 0.0; -4.3399348119884165 14.402997994385139 0.0; -1.5049641339194122 -9.396661606647998 15.825881745311875],
        ),
        (
            AsymmetricSelfConsistent(:M),
            [44.01735027599199 0.0 0.0; -10.289882203917452 48.53513780361965 0.0; -6.807493564622158 -24.352764260118832 57.55083413777374],
            [14.232430139377039 0.0 0.0; -4.321660432326527 14.479647343854076 0.0; -1.498689031045527 -9.356674938102985 15.89487592292836],
        ),
        (
            DifferentialScheme(),
            [43.45463002361539 0.0 0.0; -10.401568811997556 48.009594851442216 0.0; -6.858706318911562 -24.60655950164551 57.10332699796951],
            [13.983779874670857 0.0 0.0; -4.388440137456158 14.234307715043805 0.0; -1.524715835136203 -9.502703942158751 15.671024415280405],
        ),
    )
    for (scheme, α, β) in expected
        R = homogenize_alv(cell, scheme, :C; times = _SAA_TIMES)
        @test R.class isa TensISO{4}
        @test R.blocks[1] ≈ α rtol = 1.0e-13
        @test R.blocks[2] ≈ β rtol = 1.0e-13
    end
    K₀ = ViscoLaw((t, s) -> TensISO{3}(2.0 * exp(-(t - s) / 0.9)))
    cell2 = _saa_cell(identity, K₀, ((:I, Spheroid(0.3), heaviside_law(TensISO{3}(10.0)), 0.3),); prop = :K, sym = :iso)
    expected2 = (
        (SelfConsistent(), [3.5604389753246117 0.0 0.0; -0.4568261293188417 3.103612846005771 0.0; -0.13058210390781136 -1.0335425077260498 2.657478571506374]),
        (AsymmetricSelfConsistent(:M), [3.5968292183160093 0.0 0.0; -0.44541371957684606 3.151415498739164 0.0; -0.12333397520864069 -1.0007093627255783 2.719453830799072]),
        (DifferentialScheme(), [3.4892058247668687 0.0 0.0; -0.48603235259564376 3.0031734721712255 0.0; -0.15380911072858566 -1.1257985726871205 2.5172163628083344]),
    )
    for (scheme, λ) in expected2
        R = homogenize_alv(cell2, scheme, :K; times = _SAA_TIMES)
        @test R.class isa TensISO{2}
        @test R.blocks[1] ≈ λ rtol = 1.0e-13
    end
end

@testset "ALV schemes on an anisotropic running estimate: what stays isotropic" begin
    aligned = (:I, Spheroid(0.3), _SAA_CI, 0.3)
    # A crack family, computed against an isotropic estimate only.
    cracked = _saa_cell(heaviside_law, _SAA_CM, (aligned,))
    add_phase!(cracked, :F, PennyCrack(1.0), Dict(:C => heaviside_law(_SAA_CM)); density = 0.05, symmetrize = :iso)
    for (scheme, who) in (
            (SelfConsistent(), "self_consistent_alv"),
            (AsymmetricSelfConsistent(:M), "asymmetric_self_consistent_alv"),
            (DifferentialScheme(), "differential_alv"),
        )
        @test_throws "$who: the crack family of phase :F is computed against an isotropic running effective medium only" homogenize_alv(cracked, scheme, :C; times = _SAA_TIMES)
    end
    # A layered sphere, likewise.
    layered = _saa_cell(heaviside_law, _SAA_CM, (aligned,))
    add_phase!(layered, :L, LayeredSphere((0.5, 1.0), (heaviside_law(_SAA_CI), heaviside_law(_SAA_CM))), Dict(:C => heaviside_law(_SAA_CI)); fraction = 0.1)
    @test_throws "the layered inclusion of phase :L" homogenize_alv(layered, SelfConsistent(), :C; times = _SAA_TIMES)
    @test_throws "the layered inclusion of phase :L" homogenize_alv(layered, DifferentialScheme(), :C; times = _SAA_TIMES)
    # The Newton solver, whose unknowns are the blocks of an isotropic estimate.
    for (scheme, prop, C_M, C_I) in (
            (SelfConsistent(algorithm = NewtonDefault()), :C, _SAA_CM, _SAA_CI),
            (AsymmetricSelfConsistent(:M; algorithm = NewtonDefault()), :C, _SAA_CM, _SAA_CI),
            (SelfConsistent(algorithm = NewtonDefault()), :K, TensISO{3}(1.0), TensISO{3}(10.0)),
        )
        cell = _saa_cell(heaviside_law, C_M, ((:I, Spheroid(0.3), C_I, 0.3),); prop)
        @test_throws "the phases of this cell make it transversely isotropic; use the Picard iteration" homogenize_alv(cell, scheme, prop; times = _SAA_TIMES)
    end
    triaxial = _saa_cell(heaviside_law, _SAA_CM, ((:I, Ellipsoid(1.0, 0.6, 0.3), _SAA_CI, 0.3),))
    @test_throws "make it anisotropic" homogenize_alv(triaxial, SelfConsistent(algorithm = NewtonDefault()), :C; times = _SAA_TIMES)
end

@testset "ALV schemes on an anisotropic running estimate: ForwardDiff" begin
    # SC on aligned spheroids and one relaxation function r(t, s) = exp(-(t - s)/(p + s)):
    # the derivatives in the aspect ratio ω and in p against those of r̃ ⊗ ℂᵉˡ(ω).
    times = _SAA_TIMES
    scheme = SelfConsistent(reltol = 1.0e-14)
    cell(w, ω) = _saa_cell(w, _SAA_CM, ((:I, Spheroid(ω), _SAA_CI, 0.3),))
    separable(p) = C -> ViscoLaw((t, s) -> _saa_r(p)(t, s) * C)
    scheme_of(ω, p) = Matrix(homogenize_alv(cell(separable(p), ω), scheme, :C; times))
    reference(ω, p) = kron(trapezoidal_matrix(ViscoLaw(_saa_r(p)), times), _saa_mandel(homogenize(cell(identity, ω), scheme, :C)))
    ω₀, p₀ = 0.3, 0.5
    dω = ForwardDiff.derivative(ω -> scheme_of(ω, p₀), ω₀)
    @test _saa_relerr(dω, ForwardDiff.derivative(ω -> reference(ω, p₀), ω₀)) < 1.0e-7
    dp = ForwardDiff.derivative(p -> scheme_of(ω₀, p), p₀)
    @test _saa_relerr(dp, ForwardDiff.derivative(p -> reference(ω₀, p), p₀)) < 1.0e-7
end

@testset "ALV schemes on an anisotropic running estimate: order 2" begin
    K_M, K_I = TensISO{3}(1.0), TensISO{3}(10.0)
    r = _saa_r(0.5)
    r̃ = trapezoidal_matrix(ViscoLaw(r), _SAA_SEP_TIMES)
    separable(K) = ViscoLaw((t, s) -> r(t, s) * K)
    for (K_m, phases) in (
                (K_M, ((:I, Spheroid(0.3), K_I, 0.3),)),
                (TensTI{2}(2.0, 0.5, _SAA_E3), ((:I, Spheroid(4.0), TensTI{2}(10.0, 20.0, _SAA_E3), 0.25),)),
            ), scheme in _saa_schemes()
        cell_of = w -> _saa_cell(w, K_m, phases; prop = :K)
        E = _saa_elastic(cell_of, scheme, :K)
        R = homogenize_alv(cell_of(heaviside_law), scheme, :K; times = _SAA_TIMES)
        @test R.class isa TensTI{2}
        diag, below = _saa_elastic_gap(R, E)
        @test diag < 1.0e-8
        @test below < 1.0e-10
        S = homogenize_alv(cell_of(separable), scheme, :K; times = _SAA_SEP_TIMES)
        @test _saa_relerr(Matrix(S), kron(r̃, E)) < 1.0e-8
    end
    # A triaxial ellipsoid: the dense class.
    cell_of = w -> _saa_cell(w, K_M, ((:I, Ellipsoid(1.0, 0.6, 0.3), K_I, 0.3),); prop = :K)
    for scheme in _saa_schemes()
        R = homogenize_alv(cell_of(heaviside_law), scheme, :K; times = _SAA_TIMES)
        diag, below = _saa_elastic_gap(R, _saa_elastic(cell_of, scheme, :K))
        @test diag < 1.0e-8
        @test below < 1.0e-10
    end
end

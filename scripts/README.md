# `scripts/` — MeanFieldHomogenization.jl demos & validation

Numbered demonstration / validation scripts, grouped in blocks by theme.
Each is self-contained and, where relevant, states the reference benchmark it
reproduces.

## Which environment a script activates

Every script here activates **`docs/`**:

```julia
import Pkg                                                          #jl
Pkg.activate(joinpath(@__DIR__, "..", "docs"); io = devnull)         #jl
```

That is deliberate, and it is not the package's own environment. Most of these
scripts use `Plots`, and several use `SymPyPythonCall`, `Symbolics` or `DECUHR` — none of
which the package environment can load: `Plots` is not a dependency of
`MeanFieldHomogenization` at all, and the other three are *weak* dependencies, so
they are unavailable from `Project.toml` too. Activating `..` therefore only ever
worked by falling back to whatever the machine happened to have in its global
environment: on a fresh clone, `julia scripts/30_average_nlayers.jl` failed on
`using Plots`.

`docs/` is the one environment in this repository guaranteed to load everything a
published script uses — that is precisely what lets Literate execute the notebook
version of the same file. Running standalone and running inside the build are
then the same statement, instead of two that can drift apart.

The four finite-element scripts are the exception: `Ferrite`, `FerriteGmsh` and
`Gmsh` are not in `docs/` either, so `81`, `83`, `88` and `89` activate and
instantiate [`scripts/fe/`](fe/) instead, keeping `gmsh_jll` out of every
documentation build.

The two cross-validation scripts that `pyimport("echoes")` through `PythonCall`
(`15`, `60`) need a Python environment with `echoes` installed (and `sympy`,
which `SymPyPythonCall` asks for), pointed at as described in
[`bench_echoes/README.md`](bench_echoes/README.md), and depend
on the machine whichever project is active. They are validation scripts, not
demos.

Shared code lives in [`common/`](common/) — currently the quasi-brittle strength
three-scale model (`common/quasibrittle_strength.jl`), used by both the demo script
`41_multiscale_strength.jl` and the cross-check
`bench_echoes/benchmark_strength.jl`.

## Numbering blocks

| Block | Theme |
|---|---|
| 01–09 | Tensor / Hill / Eshelby toolbox |
| 10–19 | Cracks & COD (16–19 reserved for future conductive / resistive conduction cracks) |
| 20–29 | Elastic homogenization schemes |
| 30–39 | Layered n-layer sphere / spheroid, periodic multilayer |
| 40–49 | Strength & multiscale |
| 50–59 | Viscoelasticity & ALV |
| 60–69 | ALV cracks, interfaces, cross-validations & the Laplace-Carson route |
| 70–79 | Symmetrization showcases (70), Stokes-to-Darcy permeability (71), a concave pore by every route (77) |
| 80–89 | Custom (user-defined) inclusions, finite-element and neural-surrogate coupling |
| 90–99 | Interacting particle assemblies: EIM & cluster model |

## Coverage map

`—` = no direct reference benchmark (native demonstration).

### 01–09 Tensor toolbox
| Script | reference / topic | Notes |
|---|---|---|
| `01_auxiliary_tensors.jl` | — | geometric tensors `tens_IA/UA/VA` |
| `02_hill_elasticity.jl` | `eshelby`/`hill` API | **published tutorial** — `hill_tensor` on sphere / prolate / oblate / triaxial, `:residues` vs `:nestedquadgk` on a cubic matrix, the Eshelby tensor against Eshelby (1957), and a dilute estimate checked three ways |
| `03_hill_conductivity.jl` | 2nd-order `hill` | conductivity Hill |
| `04_forwarddiff.jl` | — | AD through Hill tensors |
| `05_symbolic.jl` | — | SymPy genericity |
| `06_cylinder.jl` | cylinder Hill | transverse-plane quadrature |
| `08_hill_derivatives.jl` | `hill_derivative` | ∂P/∂C by ForwardDiff (ISO, TI), validated vs finite differences |
| `09_cod_symbolic_green.jl` | `barthelemyIJSS2026` | SymPy, end-to-end derivation of the COD tensor 𝐁 from the Fourier Green operator: the ξ₃ integral of `Q̂*ₙₙ`, the crack-plane integral, ISO and aligned-TI closed forms recovered (σᵞ included), oracles = `cod_tensor` |

### 10–19 Cracks & COD
| Script | reference / topic | Notes |
|---|---|---|
| `10_cod_isotropic.jl` | `crack_compliance` (iso) | COD / H tensor |
| `11_cod_TI.jl` | `crack_compliance` (TI) | Hoenig / Kanaun-Levin |
| `12_cod_aniso_residue.jl` | `crack_compliance(...,RESIDUES)` | general anisotropy |
| `13_cod_ribbon.jl` | ribbon crack | 2D ribbon COD |
| `14_sif_computation.jl` | — | stress/displacement intensity factors |
| `15_cracks_iso_interface.jl` | iso cracks + spring interface | Sevostianov spring interface |
| `16_cod_symbolic_thermal.jl` | `barthelemyIJSS2026` (transport twin) | SymPy, end-to-end derivation of the **thermal** COD scalar from the order-2 Green operator. The acoustic form is a scalar, so the ξₙ integral closes at **full anisotropy**: `Q̂*ₙₙ = ½√[(n̲∧ξ̲*)·adj(K₀)·(n̲∧ξ̲*)]`, and the contour integral reduces to an effective ellipse (`√λ₁`, `η′`). Cross-checked against the Hill flattening limit and the textbook penny jump |
| `17_crack_routes.jl` | `barthelemyIJSS2026` / `barthelemyIJSS2009` | **published tutorial** (`crack_routes`): 𝐁 from the reduced kernel (cubature, residues, DECUHR) and ℍ from the first-order term of the Hill tensor of the flattened ellipsoid, ℚ₁ = −ℂ:ℙ₁:ℂ inverted on the kernel of ℚ₀; exact in SymPy for an isotropic matrix (Sneddon), ℙ₁ by ForwardDiff in random anisotropic matrices (routes within 3e-8); the transformation rule of an elliptically orthotropic matrix as an analytic anchor |

### 20–29 Elastic schemes
| Script | reference / topic | Notes |
|---|---|---|
| `20_voigt_reuss_bounds.jl` | VOIGT/REUSS | bounds |
| `21_dilute_vs_mori_tanaka.jl` | DIL/MT | dilute vs MT |
| `22_self_consistent_porous.jl` | SC | porous SC percolation |
| `23_differential_trajectories.jl` | DIFF | Norris DEM trajectories |
| `24_differential_loading_paths.jl` | DIFF | path-dependence demo |
| `25_echoes_crosscheck.jl` | Christensen 1990 | cross-check |
| `26_sensitivities.jl` | `homogenize_derivative` | AD sensitivities tour |
| `27_user_inclusion_sensitivity.jl` | — | user-defined inclusion + AD |
| `28_porous_schemes.jl` | porous benchmark | porous scheme comparison |
| `29_symbolic_schemes.jl` | — | SymPy/Symbolics closed forms: Eshelby/Hill, dilute, MT, porous/rigid limits, hand-derived self-consistent |

### 30–39 Layered n-layer sphere / spheroid, periodic multilayer
| Script | reference / topic | Notes |
|---|---|---|
| `30_average_nlayers.jl` | n-layer sphere | volume-average concentration (sphere) |
| `31_local_nlayers.jl` | n-layer sphere | pointwise concentration fields (sphere) |
| `32_spheroid_effective_conductivity.jl` | Kushch 2015 setting | **published tutorial** — confocal geometry and API, Kapitza sweep, exact equivalent particle (`𝐤ᵉᑫ = 𝐁_Ω·𝐀_Ω⁻¹`), series-truncation convergence and quadrature vs. BigFloat |
| `35_spheroid_interfaces.jl` | local fields (spheroid) | **published tutorial** — what an interface does to the local fields: temperature map, streamlines (bilateral seeding), GIF over β, interactive 3D |
| `37_spheroid_hc_conductivity.jl` | Kushch 2015, HC interface | **published tutorial** — highly conducting (surface-conductive) interfaces vs. aspect ratio |
| `33_laminate_basics.jl` | Backus 1962 | **published tutorial** — the exact periodic multilayer: closed form, the two bound saturations (in-plane Voigt, out-of-plane Reuss), transport, concentration, arbitrary normal |
| `34_laminate_interfaces.jl` | Hervé-Luanco 2014, planar case | **published tutorial** — primal (spring/Kapitza) vs dual (membrane/surface-conductive) interfaces act on complementary halves of the answer; the `1/L` size effect; displacement jumps |
| `36_laminate_multiscale.jl` | — | **published tutorial** — a three-scale model written explicitly *and* declaratively (`Homogenized`), shown to agree exactly; `NestedParameter` sensitivities across every scale; one microstructure, two physics |
| `38_laminate_symbolic.jl` | Backus 1962 | **not published** (SymPy-heavy): derives the closed forms *from the code*, symbolically, and prints the effective matrix in five averages — the check that the pseudo-inverse is a cofactor inverse and not an SVD. Hand-written companion: `docs/src/tutorials/symbolic_laminate.md` |
| `39_laminate_alv.jl` | — | **published tutorial** — the multilayer in aging viscoelasticity: elastic limit, a creeping binder between elastic reinforcements, the saturations surviving the Volterra transposition |
| `69_layered_sphere_symbolic.jl`, `68_layered_cylinder_symbolic.jl` (numbered out of the block, which is full) | Hervé & Zaoui (1993, 1995) | **published tutorials** (`layered_sphere_symbolic`, `layered_cylinder_symbolic`): the radial modes of a layer, the jumps of the interfaces and the transfer matrices, derived with symbols; the order of the products for aging operators |
| `103_layered_sphere_first_order_symbolic.jl`, `104_layered_cylinder_first_order_symbolic.jl` | — | **published tutorials** (`layered_sphere_first_order_symbolic`, `layered_cylinder_first_order_symbolic`): the systems of the first order of each loading mode built from the field equations for moduli that depend on the radius, their eigenvalues and eigenvectors, and the transfer matrices of the modes found again as powers of a matrix |
| `101_layered_sphere_radial_symbolic.jl`, `102_layered_cylinder_radial_symbolic.jl` | Kushch (2021); Kushch & Mogilevskaya (2022) | **published tutorials** (`layered_sphere_radial_symbolic`, `layered_cylinder_radial_symbolic`): the same systems for layers transversely isotropic about the radius, non-integer and complex exponents, a layer graded as a power of the radius in closed form |
| `105_graded_layers_interfaces.jl` | profile of Lutz & Zimmerman (2005) | **published tutorial** (`graded_layers_interfaces`): a sphere and a fiber whose isotropic moduli are functions of the radius, with imperfect interfaces at chosen radii, integrated numerically and checked against thin uniform layers |

### 40–49 Strength & multiscale
| Script | reference / topic | Notes |
|---|---|---|
| `40_porous_strength_criterion.jl` | — | porous strength criterion |
| `41_multiscale_strength.jl` | quasi-brittle strength (CCR 2011) | full 3-scale + strength (ω=1e4). Cross-checked in `bench_echoes/benchmark_strength.jl` (moduli 1 %, fc 2 %) |
| `42_cementpaste_iso.jl` | quasi-brittle strength (CCR 2011), ISO | elasticity-only ISO variant (**ω=100**, αmax·(1−1e-3)) |
| `43_secant_elastoplasticity.jl` | Suquet (1997) / Ponte Castañeda (1991); Gurson (1977) | **published tutorial** — modified secant method on a porous plastic solid: n-shell composite sphere + SC + `ForwardDiff` second moments; ported from echoes `echoes_tests/elastoplasticity_porous.py` |
| `44_stoichiometric_hydration_micromechanics.jl` | Lavergne et al. (CCR 2018) | **chemistry-driven** four-scale SC/SC/MT/MT paste: volume fractions computed by ChemistryLab (Parrott-Killoh + Waller + molar volumes) instead of a Powers correlation. Activates `docs/`, not the repo root. Backs `applications/hydrating_blended_paste.md` |
| `46_lamellar_porous_swelling.jl` | lamellar swelling model, C. R. Mécanique **334** (2006) 304-310, [doi:10.1016/j.crme.2006.03.008](https://doi.org/10.1016/j.crme.2006.03.008) | **SymPy, not in the gallery.** Two-scale clay/CSH model derived symbolically: the particle is a `Laminate` whose interfoliar layer has a normal stiffness alone (singular ⇒ regularized then `tlimit`), the platelets are incompressible (`kₛ → ∞`), the assembly of randomly oriented particles + macropores is closed by the self-consistent scheme with `isotropify` as the exact orientation average. Recovers (5)-(18) of the article, including `μᵃᶜ`, `νᵃᶜ`, `g(φ)` and the `φ = 1/4` percolation threshold. Numeric cross-check against `SelfConsistent()`, figure in `figures/`. Backs `applications/lamellar_clay.md`, which derives the same model without the checking layer |
| `47_aging_basic_creep_concrete.jl` | Lavergne & Barthélémy (CCR 2020) | **aging basic creep** of two concretes of Le Roy (1995) from their composition: ChemistryLab hydration, one aging phase per step (`precipitated`, `dissolved`), four ALV scales nested by `operator_law`, against the NU database tests. Activates `docs/`. Writes the results that `applications/aging_basic_creep.md` reads |

### 50–59 Viscoelasticity & ALV
| Script | reference / topic | Notes |
|---|---|---|
| `50_visco_law_basics.jl` | `visco_law` | Maxwell/Kelvin kernels |
| `51_frequency_sweep_viscoelastic.jl` | complex moduli | frequency sweep, built on `iso_rheology` + `zener_maxwell` |
| `52_rabotnov_mittag_leffler.jl` | Rabotnov / Mittag-Leffler | Rabotnov closed form; free of any Python bridge since the `Rabotnov` model landed |
| `53_aging_creep_solid.jl` | solidifying creep | ALV creep |
| `54_aging_creep_ellipsoid2.jl` | ellipsoid-2 creep | ALV creep |
| `55_aging_creep_dirichlet_chains.jl` | Granger creep | aging creep (Granger–Bažant 1995 law) |
| `56_aging_creep_order2.jl` | order-2 creep | order-2 ALV |
| `57_aging_creep_cracks.jl` | crack creep | ALV crack creep |
| `58_volterra_operators.jl` | [operators and histories](../docs/src/manual/aging_viscoelasticity.md) | aging viscoelastic operators and histories on a shared grid, stored by symmetry blocks |
| `59_alv_sensitivities.jl` | — | **published tutorial** — `ForwardDiff` through the ALV pipeline: `set_param` lens vs closure capture, joint gradient, relaxation-time sensitivity, all validated against central finite differences |

### 60+ ALV cracks, cross-validations, the Laplace-Carson route / symmetrization
| Script | reference / topic | Notes |
|---|---|---|
| `60_alv_cracks_interface.jl` | crack + interface creep | finite interface stiffness |
| `61_freq_vs_time.jl` | trapezoidal Volterra (2013) | **published tutorial** — the **three** routes on one composite: complex moduli, `homogenize_alv`, and `homogenize_lc`. O(Δt²) agreement forward, and the reverse direction now closed by numerical inversion, with the trapezoidal error, the inversion error and the Gaver-Stehfest budget separated column by column. Ported from echoes `creep/comparison_freq_time.py` |
| `62_alv_schemes.jl` | Barthélémy et al. (2019), IJES 144, 103104 | **published tutorial** — Dilute / Mori–Tanaka / Maxwell / PCW on one aging creep test; the aspect-ratio sweep at fixed fraction; the collapse MT = Maxwell = PCW when the distribution shape equals the inclusion shape, and the PCW admissibility limit when it does not |
| `63_kelvin_maxwell.jl` | echoes `Abderrahim/Kelvin2Maxwell.py` | **published tutorial** — the exact generalized-Kelvin ⇄ generalized-Maxwell conversion: the interlacing that isolates every root before any arithmetic, the round trip staying at `1e-15` out to twenty branches (where the symbolic route fails), and two independent closed forms — the Zener relations and the Burgers `cosh`/`sinh` relaxation — as oracles |
| `64_laplace_inversion.jl` | Abate & Valkó; de Hoog et al.; Trefethen et al. | **published tutorial** — the four inversion algorithms measured on four exact pairs; branch cuts are fine and oscillation is what separates them; the Gaver-Stehfest optimum and why more terms is worse; `ForwardDiff` straight through |
| `65_rheological_models.jl` | Di Benedetto & Olard (2S2P1D); Huet-Sayegh | **published tutorial** — the model catalog in one place: classical chains, the fractional family, the bituminous models with master curves, Cole-Cole and Black diagrams, and the exact 2S2P1D pair in both domains |
| `66_symbolic_viscoelasticity.jl` | SymPy / Symbolics | symbolic model parameters and symbolic Laplace-Carson inversion; deliberately **not** published (SymPy costs ~45 s of build time), the hand-written `tutorials/symbolic_viscoelasticity.md` covers it |
| `70_symmetrization_showcase.jl` | `symmetrize` / `.paramsym` | **exact rotation average vs best-fit projection** on a non-major-symmetric concentration tensor |
| `71_brinkman_permeability.jl` | Bignonnet (2022), IJES 172, 103622 | Brinkman inhomogeneities solved symbolically with TensND's curvilinear operators and SymPy (sphere, cylinder, layer, coated sphere) and held to the `Brinkman*` inclusions; the symbolic dilute and Mori–Tanaka estimates, the self-consistent percolation threshold and dilute expansion, Stokes' paradox; then granular, fibrous, tubular and double-porosity media through every scheme, with AD sensitivities. **published application** (`stokes_darcy_permeability`), with figures in the normalizations of the paper |
| `73_conformal_holes.jl` | Ekneligoda & Zimmerman (2006, 2008), Proc. R. Soc. A 462 and 464 | **published application** (`conformal_holes`): prismatic pores whose section is given by a conformal map (`ConformalHole`); published compressibilities and shear compliances of maps of two to four terms, regular polygons carried to the limit of the map, a matrix with prismatic pores by three schemes, a perforated plate in plane stress, as cells of the plane |
| `74_coated_inclusion_estimates.jl` | Hori & Nemat-Nasser (1993), Mech. Mater. 14, 189-206; Dinzart, Sabar & Berbenni (2016), IJES 100, 136-151; Lipinski, Barhdadi & Cherkaoui (2006), Phil. Mag. 86, 1305-1326; Bonfoh, Dinzart & Sabar (2020), Appl. Math. Model. 87, 584-605 | **published application** (`coated_inclusion_estimates`): the published closures of the coated ellipsoid (two distinct ones, a third shown to coincide with the second) written as custom inclusions on the Hill tensors, each with its assumption, beside the exact layered sphere on the cases of the second article and beside the exact confocal spheroid in conduction |
| `77_supersphere_pore_routes.jl` | Chen, Sevostianov, Giraud & Grgic (2018), IJSS 134, 161-172 | **published application** (`pore_routes`): one superspherical pore by a published table (custom inclusion), a finite-element cell, a neural surrogate and a grid of Gaussians, with the deviations measured |
| `78_insulating_torus.jl` | Radi & Sevostianov (2016), Proc. R. Soc. A 472, 20150781 | **published application** (`insulating_torus`): the toroidal pore in conduction (`InsulatingTorus`) against the ratio of its radii, the flux read on a published figure, spheroids of the same volume, schemes for random and aligned pores |
| `90_elliptic_hole.jl` | Muskhelishvili (1977), Some Basic Problems of the Mathematical Theory of Elasticity, section 82a; Lekhnitskii (1981), Theory of Elasticity of an Anisotropic Body, section 31 | **published application** (`elliptic_hole`): the stress along the edge of an elliptic hole (`contour_stress`) in an isotropic plate, against the closed form, and in an orthotropic plywood sheet, against Eqs. (31.13)-(31.16) and Tables 8, 9 and 10; the hole as an inclusion against `Ellipsoid`, its derivatives and its symbolic tip stress |
| `79_graded_interphase.jl` | Lutz & Zimmerman (2005), IJSS 42, 429-437 | **published application** (`graded_interphase`): a zone whose moduli vary with the radius as thin layers (`graded_layers`), against the exact Frobenius series in elasticity and conduction; the shear modulus from the layers |

### 80–89 Custom inclusions, finite elements & neural surrogates

| Script | reference / topic | Notes |
|---|---|---|
| `80_custom_inclusion_contract.jl` | echoes `user_inclusion` | the three entry levels (Hill / concentration / contribution) driven through every scheme — identical to the last digit; plus the density seam and free orientation averaging |
| `81_fe_crack_eshelby.jl` | Adessina et al. (2017), IJES 119, 1-15 | elliptical crack by finite elements (`Ferrite` + `Gmsh`): mesh, first-order corrected boundary condition, `‖B_u‖ ∝ (a/R)³`, convergence and Richardson extrapolation vs the closed-form COD |
| `82_fe_crack_schemes.jl` | — | the finite-element crack as a drop-in `EllipticCrack` in Dilute / MT / SC / Differential, with `IsoSymmetrize` and the memoization count |
| `83_fe_excentered_sphere.jl` | Adessina et al. (2017), IJES 119, 1-15 | the sphere with an off-center core by **axisymmetric Fourier** elements: the concentric limit against Hervé-Zaoui, what the boundary correction buys in `R/a`, the eccentricity sweep, the schemes, and transport |
| `81_aging_coated_spheres.jl` | Honorio, Bary, Sanahuja & Benboudjema (2017), IJSS 124, 1-13 | **published application** (`aging_coated_spheres`): elastic spheres, coated or not, in an aging viscoelastic matrix (generalized Maxwell model times a function of the age); Mori–Tanaka and generalized self-consistent relaxation functions at five ages, the fixed point written on the layered sphere of the aging case; checks by the bulk modulus of the assemblage of spheres and by the elastic response at loading |
| `84_neural_inclusion_ellipsoid.jl` | — | **published tutorial** (`neural_inclusion`): a trained network as an inclusion, both phases. §1 how one is trained — Mermaid schematics of the network and of the fitting loop, the recipe (shown, not run) and the committed learning curve; §2 onwards how one is used — what stays exact whatever the fit (zero contrast, homogeneity, symmetry class, frame), accuracy against the closed form, the `AffineHill` factorization that makes ν₀ exact, every scheme, and `ForwardDiff` on the aspect ratio. Loads the committed models: no ML dependency, nothing trained at build time |

| `85_neural_excentered_sphere.jl` | Adessina et al. (2017), IJES 119, 1-15 | **published tutorial** (`neural_excentered_sphere`): a surrogate trained on the *finite-element* concentration tensors of `FEExcenteredSphere`. Level B with the 6-component TI pair, why the features are contrast ratios and not the level-A homogeneity, accuracy and speed-up against the finite elements, and `ForwardDiff` on the eccentricity — which the finite-element type refuses. Trained by `scripts/nn/train_excentered.jl` (~1500 solves), compared by `scripts/nn/make_excentered_figures.jl`; the page loads the committed models |
| `86_crack_distributions.jl` | echoes `crack` + `symmetrize=[ISO]` | **published tutorial** (`crack_distributions`): the same penny cracks at ε = 0.6 under two orientation rules. MT and the symmetric SC match Echoes 1.0 to ~1e-7 in both cases; `AsymmetricSelfConsistent` is the compliance-form fixed point instead; both percolate but at different densities (9/16 exactly for the compliance form, about 1.158 for the stiffness one, both independent of the matrix Poisson ratio). Also documents the local-versus-canonical component trap of a `TensRotated` result, and reads the five Walpole coefficients with `TensND.ti_params_from_mandel` |
| `87_aging_ages_aspect.jl` | — | **published tutorial** (`aging_ages_aspect`): aging creep with `ViscoLaw(J, :creep)` on both phases — three loading ages t' x three inclusion aspect ratios under Mori–Tanaka. Shows that the morphological effect is a near-constant offset independent of t', and that flattening the inclusions *reduces* the effective creep. Eleven ALV runs on a 60-point grid |

Scripts 84 and 85 need nothing beyond the package: it loads the surrogates committed
under `src/NeuralInclusions/models/`. *Training* them is
`scripts/nn/train_models.jl`, which activates its own `scripts/nn/` environment
carrying `Lux`, `Optimisers` and `Zygote` (weak dependencies).

Scripts 81 to 83 need `Ferrite`, `FerriteGmsh` and `Gmsh` (weak dependencies of
`MeanFieldHomogenization`). 81 and 82 take a minute or so — they mesh a ball and factorize
a ~10⁵-dof system per case; 83 is two-dimensional and runs in seconds.

All three also run on the second backend if `Gridap` and `GridapGmsh` are added
to `scripts/fe/`: pass `backend = GridapBackend()` to the constructor. The two
agree to round-off.

The two `scripts/fe/make_*_figures.jl` are maintenance scripts, run by hand,
that regenerate the committed PNGs and result tables of the documentation pages
`manual/fe_inclusions.md` and `applications/recycled_aggregate.md`. Nothing
finite-element runs at documentation-build time.

### 90–99 Interacting particle assemblies (EIM & cluster model)

The two **N-body** schemes: unlike every other scheme of the package they resolve
the interaction between individual inclusions, so they act on a
`ParticleAssembly` (which carries positions) rather than on an `RVE`. Both are
built on the same two-inclusion interaction tensor — Brisard et al. (2014) §3.1
note that their order-zero influence pseudotensors *are* the interaction tensors
of Molinari & El Mouden (1996). The package follows the sign convention of
Brisard, Bertin & Legoll (2023), Eq. (9), for which 𝕋^{aa} = +ℙ; Molinari's is
the opposite, so anything transcribed from his papers is flipped on the way in.

| Script | reference / topic | Notes |
|---|---|---|
| `90_pair_interaction_tensor.jl` | Molinari & El Mouden (1996) App. A; Berveiller et al. (1987) | the shared kernel 𝕋^{ab}: transverse isotropy about the line of centers, the vanishing isotropic part, 𝕋^{aa} = +ℙ (the Brisard sign convention), R⁻³ decay and the ρ² correction, the three back-ends against each other, and the spherical-cutoff lattice sum |
| `91_cluster_cubic_arrays.jl` | Molinari & El Mouden (1996), Figs. 3, 5, 6, 16 | **published tutorial** (`cluster_model`): convergence in cluster radius and the exact Mori–Tanaka degeneracy at R_c = 0, comparison with SC / differential / MT, the bulk modulus that stays exactly Mori–Tanaka, cubic anisotropy, SC vs BCC vs FCC porous arrays, and the EIM ≡ cluster identity |
| `92_multiscale_assemblies.jl` | — | **published tutorial** (`multiscale_assemblies`): an assembly as the inner and as the outer cell of the declarative multiscale seam, the cubic anisotropy a cluster estimate produces (and the bulk modulus that stays exactly Mori–Tanaka), a three-level chain that needs the anisotropic Green operator, a nested sensitivity, and the cost of an anisotropic reference |
| `93_eim_disk_assembly_2d.jl` | equivalent inclusion method, Table 1 | **published tutorial** (`eim_assembly`): 160 circular pores at φ = 0.4 in a circular SVE of radius 20a, plane strain, ν₀ = 0.3 — reproduces the p = 0 row (0.310 μ₀) by Monte-Carlo, with the HS bound and the FEM reference for scale |
| `95_multipole_spheres.jl` | Kushch (2013), Tables 3.1 to 3.3 and appendix A; Kushch & Sevostianov (2014), Table 2 | **published application** (`multipole_spheres`): the conductivity of the simple cubic, body-centered and face-centered arrays against the published tables, the convergence with the degree from the Mori–Tanaka estimate of the dipoles, the conductivity and the stiffness of the finite cluster of 27 spheres with its cubic anisotropy, and the temperature between two close spheres rebuilt from the coefficients of the series |
| `96_nano_spheroids.jl` (published under *Inclusions*, not here: no N-body content) | equivalent particle, Lemarchand & Brisard (2016), Eqs. (72)–(78) | **published tutorial** (`nano_spheroids`): the interface stiffness ℂ^int across aspect ratios, its three limiting cases (sphere, platelet, nanofiber) reproduced exactly, and the size effect it produces through an ordinary Mori–Tanaka estimate |
| `97_hill_reduction.jl` (published under *The Eshelby problem*, not here: no N-body content; the 00-09 block is full) | Barthélémy (2020), eqs. 8, 14, 19–36 | **published tutorial** (`hill_reduction`): the Hill tensor of an ellipsoid as that of a sphere in the stretched medium 𝔹:ℂ:𝔹, computed both ways on a spheroid in a coaxial transversely isotropic matrix (closed forms), a rotated triaxial ellipsoid in a triclinic matrix (residues against a cubature on the sphere) and an elliptically orthotropic matrix (the isotropic closed form against a cubature) |
| `98_hill_transformation_2020.jl` (published under *Applications, General concepts*, not here: no N-body content; the 00-09 block is full) | Barthélémy (2020), the whole paper, and its Python script | **published application** (`hill_transformation`): the transformation and the reduction to a sphere on the definition of the Hill tensor, the elliptically orthotropic and the coaxial transversely isotropic closed forms with every step proved in SymPy, the integrals of Appendix D and their correspondence with those of the package, the script transcribed with its Figure 1, and the flat (crack compliance) and needle limits |
| `99_multipole_spheroids.jl` | Kushch et al. (2015), Tables 1, 3, 4, 6, 8; Kushch (2018), Table 2; Kushch (2020), Table 2 | **published application** (`multipole_spheroids`): the conductivity of oblate spheroids on the SP, BCP and FCP proportional lattices by `MultipoleExpansion`, with perfect, low-conducting and highly conducting interfaces, its convergence with the degree, the effect of the interface parameter against Mori–Tanaka, the stiffness of spheroids bonded by springs and ellipsoids with a Kapitza interface |

Number 99 is free. What is deliberately **not** covered:
Table 2 of Brisard et al. (polydisperse spheres at φ = 0.45) needs a polydisperse
close-packing generator the package does not have, and the slender-fiber
specialization of Martin et al. (2023) needs the axial polynomial enrichment,
which is not implemented — see `docs/src/developer/roadmap.md`.

## Conventions worth knowing

- **Exact vs best-fit symmetrization.** Inside scheme kernels the orientation
  average is EXACT (`transverse_isotropify` → `TensTI{4,T,8}`, non-major-
  symmetric content preserved). `best_fit_ti` (→ `TensTI{4,T,5}`) is the
  echoes `.paramsym(sym=TI)` reporting projection — never used in kernels.
  `70_symmetrization_showcase.jl` demonstrates the difference.
- **Water/air TINY = 1e-3.** The strength scripts regularize the exactly-zero
  echoes water/air stiffness with a small positive `TINY`, which selects the
  physical (percolating) Self-Consistent branch. Expect a matching small
  offset from echoes near α→0. The ISO variant (`42_cementpaste_iso.jl`) uses
  the exact echoes convention where it is robust.
- **Needle aspect ratio.** The full CCR2011 model uses ω = 1e4; the companion
  iso variant uses ω = 100 (both faithful to their echoes originals).

## Not yet ported
Biaxial strength envelope (CCR 2013) and the multi-model
`E(w/c)` comparison — future ports.

## Literate.jl convention (pilot, 2026-07-24)

A script converted to this format stays runnable exactly as before
(`julia scripts/NN_*.jl`) **and** becomes a source for
[Literate.jl](https://github.com/fredrikekre/Literate.jl), which generates a
Documenter markdown page, a Jupyter notebook, and a cleaned standalone
script from the same file (`julia --project=docs docs/literate.jl`).

**Publication policy** — a script is only *published as a tutorial page*
(added to `PUBLISHED_SCRIPTS` in `docs/literate.jl` and to the `pages`
tree of `docs/make.jl`) if no other tutorial or application already
covers its topic. Scripts that duplicate one (the majority — see
`Assets/plans/MFH_LITERATE_SCRIPTS.md` for the full classification) keep
the plain banner style and are never regenerated into a competing page.

There is no separate "Gallery" section any more: a page generated from a
script and one written by hand are both tutorials, and the reader has no
reason to care which is which. `PUBLISHED_SCRIPTS` maps each script to
its **page name**, so scripts keep their numeric prefixes (a running
order) while pages carry thematic names — inserting a tutorial never
forces a renumbering. That mapping is what Literate's `name` option is
for.

Converting a script to this format, whether or not it ends up promoted:

- **Title & prose.** Replace the `# ===...===` banner with a Literate
  header: `# # Title`, then prose paragraphs as plain `# ` lines, math as
  ```` # ```math ... ``` ````, section dividers as `# ## §N Title`.
- **`Pkg.activate`.** Suffix both the `import Pkg` and `Pkg.activate(...)`
  lines with `#jl` — kept in the standalone script and the generated
  "cleaned script", stripped from the generated markdown/notebook (which
  run inside the `docs` environment, where `MeanFieldHomogenization` is already
  available via `[sources] path=".."`).
- **Figures.** End the plotting code with the plot object as a bare,
  unmarked final expression (captured inline by `@example`/notebook
  execution). Suffix `figdir`/`mkdir`/`savefig`/`display`/the "Saved:"
  `@printf` with `#jl` — the standalone run still writes the PNG to
  `scripts/figures/`, the doc page shows the figure inline instead.
- **Determinism.** Any script using `Random` needs `Random.seed!(<const>)`
  near the top, so the generated doc page (and notebook) render identical
  numbers on every rebuild.
- **Don't combine `#md #nb` on one line** — Literate's marker matching only
  recognizes a single trailing tag; a line with two strips it from *all*
  three outputs. `gr()` needs no marker at all — leave it plain, exactly as
  the hand-written tutorials already do.

See `docs/literate.jl` for the generator entry point and
`Assets/plans/MFH_LITERATE_SCRIPTS.md` for the gap-filler vs. duplicate
classification of all 41 scripts.

## 88 — MeanFieldHomogenization *inside* a finite-element code
| `89_fe_concave_pores.jl` | Chen, Sevostianov, Giraud & Grgic (2015), IJES 97, 60-68 | a **concave superspherical cavity** by finite elements, in an **octant**: the closed-form volume against `shape_volume`, the resistivity contribution against their `η(p)`, and the compliance contribution on its **three** cubic constants — where their two-constant isotropic form, and their own data, carry no anisotropy at all. Also shows that their linear fit for `η` is non-monotone and goes negative below `p = 0.2` |

`88_fe_thick_cylinder.jl` is the other direction of the 80-89 block: not an
inclusion whose response comes from a finite-element solve, but a whole
microstructure acting as the constitutive law at every Gauss point of a
structural computation (`src/Constitutive/`). It runs a thick-walled cylinder
twice — a linear composite checked against the Lamé closed form, then a
microcracked solid whose cracks close — and needs only `Ferrite` (no gmsh).

Figures for the documentation come from
`scripts/fe/make_thick_cylinder_figures.jl`, run by hand; the pages are static
so no documentation build re-runs a finite-element solve.

## 94 — the layered spheroid, end to end

`94_fe_neural_layered_spheroid.jl` is the whole computation behind
[`FEAxiLayeredSpheroid`](../docs/src/tutorials/axi_layered_spheroid.md) in one
runnable file: the two ways of building a nest (confocal, and free semi-axes),
the mesh report, the Fourier cell against **both** closed forms that cross this
space (`LayeredSpheroid` in prolate and oblate, `LayeredSphere` at arbitrary
radii), the near-sphere failure the comparison found inside the analytic
solution, the trained surrogate against the cell, both in the schemes, and the
derivative by the core fraction that the cell refuses.

    julia --project=scripts/fe scripts/94_fe_neural_layered_spheroid.jl

The number falls in the 90-99 range although the script has no N-body content:
the 30-39 and 80-89 blocks are both full. `96_nano_spheroids.jl` is the same
case and sets the precedent.

Sections 5 to 7 need the two surrogates `layered_spheroid_strain` and
`layered_spheroid_stress`, trained by
`scripts/nn/train_layered_spheroid.jl 1200 100` (1300 finite-element solves,
close to three hours on two cores — checkpointed, so `MFH_NN_MAX_NEW` splits it
into as many short runs as you like). Without them the script runs and reports which
sections it skipped, rather than failing.

Figures for the documentation come from
`scripts/fe/make_layered_spheroid_figures.jl` and
`scripts/nn/make_layered_spheroid_figures.jl`, both run by hand. The tutorial
page is static: no documentation build meshes or trains anything.

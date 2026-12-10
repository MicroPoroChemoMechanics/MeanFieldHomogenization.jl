```@meta
EditURL = "../../../../scripts/92_multiscale_assemblies.jl"
```

# [Chaining scales through an N-body scheme](@id tut-multiscale-assemblies)

!!! tip "The whole page as one script"
    Every block of this page, in order, is [`scripts/92_multiscale_assemblies.jl`](https://github.com/MicroPoroChemoMechanics/MeanFieldHomogenization.jl/blob/main/scripts/92_multiscale_assemblies.jl).
    From a clone of the repository, `julia --project=docs -e 'using Pkg; Pkg.instantiate()'`
    once, then `julia scripts/92_multiscale_assemblies.jl`, runs it end to end.

!!! info "Before this page"
    The manual page [Particle assemblies and N-body schemes](@ref man-assemblies),
    where a [`ParticleAssembly`](@ref) is built and the cluster model called,
    and the theory page [The cluster model](@ref th-cluster), whose estimate is
    chained across scales below.

The declarative multiscale mechanism of the package — a property whose value is
`Homogenized(cell, scheme)` — is generic over cells. This page shows that a
[`ParticleAssembly`](@ref) plugs into it from **both** sides: as the inner
cell whose effective property feeds an outer one, and as the outer cell one of
whose particles is itself a homogenized medium.

There is a catch specific to the N-body schemes, and it is the point of this
page. A cluster estimate on a cubic array is **cubic, not isotropic**: its two
shear constants differ. Feeding it to a second N-body scheme therefore
requires the interaction tensor in an *anisotropic* reference — which is what
the Barnett line integral of `Core/green_aniso.jl` provides,

```math
\boldsymbol{G}(\underline{x}) = \frac{1}{8\pi^2 r}
  \oint_{\underline{\xi}\perp\underline{n}}
    \big[\boldsymbol{K}(\underline{\xi})\big]^{-1}\,\mathrm{d}\varphi ,
\qquad \boldsymbol{K}(\underline{\xi}) = \underline{\xi}\cdot\mathbb{C}\cdot\underline{\xi} .
```

```@raw html
<div class="index-form">
```

```math
G_{ij}(\underline{x}) = \frac{1}{8\pi^2 r}
  \oint_{\underline{\xi}\perp\underline{n}}
    \big[\boldsymbol{K}(\underline{\xi})\big]^{-1}_{ij}\,\mathrm{d}\varphi ,
\qquad K_{ij}(\underline{\xi}) = \xi_k\, C_{kijl}\, \xi_l
```

```@raw html
</div>
```

Theory: [the interaction tensors](@ref th-interaction), [the cluster
model](@ref th-cluster); the API is on the [particle-assembly
page](@ref man-assemblies).

````@example multiscale_assemblies
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using Printf
using Plots
gr();

k_m, μ_m = 1.0, 0.4
C_m = TensISO{3}(3k_m, 2μ_m)
C_i = TensISO{3}(3 * 10.0, 2 * 6.0)
C_f = TensISO{3}(3 * 40.0, 2 * 25.0)
C_void = TensISO{3}(3 * 1.0e-9, 2 * 1.0e-9)

𝟏 = TensISO{3}(1.0)
μ_of(C) = canonical_components(C)[1, 2, 1, 2]
μ2_of(C) = (A = canonical_components(C); (A[1, 1, 1, 1] - A[1, 1, 2, 2]) / 2)
κ_of(C) = (𝟏 ⊡ C ⊡ 𝟏) / 9;         # 𝟏 : ℂ : 𝟏 / 9
nothing #hide
````

## §1 An assembly as the inner cell

A composite whose *matrix* is itself a particulate material: the inner scale
is a simple-cubic array solved by the cluster model, the outer one an ordinary
`RVE` solved by Mori–Tanaka. Writing `Homogenized(inner, ClusterModel())` as
the matrix property is all it takes — the inner cell is resolved lazily, and
memoized for the duration of the outer call.

````@example multiscale_assemblies
inner = cubic_lattice(:sc, Dict(:C => C_m), Dict(:C => C_i); fraction = 0.3, cutoff = 2.0)

outer = RVE()
add_phase!(outer, :M, Sphere(), Dict(:C => Homogenized(inner, ClusterModel())); fraction = :rest)
add_phase!(outer, :F, Sphere(), Dict(:C => C_f); fraction = 0.2)

C_two_scale = homogenize(outer, MoriTanaka(), :C)

# The same thing by hand, to show the mechanism introduces nothing of its own.
ref = RVE()
add_phase!(ref, :M, Sphere(), Dict(:C => homogenize(inner, ClusterModel(), :C)); fraction = :rest)
add_phase!(ref, :F, Sphere(), Dict(:C => C_f); fraction = 0.2)

@printf "declarative : C1111 = %.10f\n" canonical_components(C_two_scale)[1, 1, 1, 1]
@printf "by hand     : C1111 = %.10f\n" canonical_components(homogenize(ref, MoriTanaka(), :C))[1, 1, 1, 1]
@printf "difference  : %.2e\n" norm(C_two_scale - homogenize(ref, MoriTanaka(), :C))
````

## §2 An assembly as the outer cell

The other direction: a particle of the assembly is a composite in its own
right. Nothing changes but where the `Homogenized` sits.

````@example multiscale_assemblies
sub = RVE()
add_phase!(sub, :S, Sphere(), Dict(:C => C_i); fraction = :rest)
add_phase!(sub, :n, Sphere(), Dict(:C => C_f); fraction = 0.25)

asm = ParticleAssembly(; boundary = PeriodicBox(1.0; cutoff = 2.0))
add_matrix!(asm, Dict(:C => C_m))
add_particle!(asm, :p1, (0.0, 0.0, 0.0), Sphere(0.3), Dict(:C => Homogenized(sub, MoriTanaka())))

@printf "\nassembly with a homogenized particle: C1111 = %.6f\n" canonical_components(homogenize(asm, ClusterModel(), :C))[1, 1, 1, 1]
````

## §3 Why chaining N-body schemes needs the anisotropic Green operator

The cluster estimate on a cubic array is cubic: the shear response depends on
the direction, and the gap grows with the volume fraction. It is exactly this
anisotropy that the one-site schemes cannot express — and exactly this
anisotropy that a second N-body scheme must then work in.

````@example multiscale_assemblies
println("\n  f      C_1212/μ_m   (C_1111-C_1122)/2μ_m   ratio      κ/κ_MT")
for f in (0.1, 0.2, 0.3, 0.4)
    a1 = cubic_lattice(:sc, Dict(:C => C_m), Dict(:C => C_i); fraction = f, cutoff = 2.0)
    C1 = homogenize(a1, ClusterModel(), :C)
    rve = RVE()
    add_phase!(rve, :M, Sphere(), Dict(:C => C_m); fraction = :rest)
    add_phase!(rve, :I, Sphere(), Dict(:C => C_i); fraction = f)
    Cmt = homogenize(rve, MoriTanaka(), :C)
    @printf " %.1f     %.5f      %.5f             %.4f     %.12f\n" f (μ_of(C1) / μ_m) (μ2_of(C1) / μ_m) (μ_of(C1) / μ2_of(C1)) (κ_of(C1) / κ_of(Cmt))
end
````

The last column is the invariant behind all of this: the interaction tensor
has a vanishing isotropic part, so the effective **bulk** modulus of a cubic
array is *exactly* the Mori–Tanaka one, at every fraction. Only the shear
response sees the arrangement.

## §4 Three scales

Level 1 is a cubic array (cluster model, anisotropic output); level 2 is a
second assembly *in that anisotropic medium* — the step that needs the Barnett
Green operator; level 3 adds porosity through an ordinary `RVE`.

````@example multiscale_assemblies
lvl1 = cubic_lattice(:sc, Dict(:C => C_m), Dict(:C => C_i); fraction = 0.2, cutoff = 1.5)

lvl2 = ParticleAssembly(; boundary = PeriodicBox(1.0; cutoff = 1.5))
add_matrix!(lvl2, Dict(:C => Homogenized(lvl1, ClusterModel())))
add_particle!(lvl2, :q, (0.0, 0.0, 0.0), Sphere(0.25), Dict(:C => C_f))

lvl3 = RVE()
add_phase!(lvl3, :T, Sphere(), Dict(:C => Homogenized(lvl2, ClusterModel())); fraction = :rest)
add_phase!(lvl3, :v, Sphere(), Dict(:C => C_void); fraction = 0.05)

C1 = homogenize(lvl1, ClusterModel(), :C)
C2 = homogenize(lvl2, ClusterModel(), :C)
C3 = homogenize(lvl3, MoriTanaka(), :C)

@printf "\nlevel 1 (cubic array, cluster)          : C1111 = %.5f   type %s\n" canonical_components(C1)[1, 1, 1, 1] string(nameof(typeof(C1)))
@printf "level 2 (assembly in that medium)       : C1111 = %.5f\n" canonical_components(C2)[1, 1, 1, 1]
@printf "level 3 (porosity added, Mori–Tanaka)   : C1111 = %.5f\n" canonical_components(C3)[1, 1, 1, 1]

p1 = bar(
    ["matrix", "level 1", "level 2", "level 3"],
    [
        canonical_components(C_m)[1, 1, 1, 1], canonical_components(C1)[1, 1, 1, 1],
        canonical_components(C2)[1, 1, 1, 1], canonical_components(C3)[1, 1, 1, 1],
    ];
    ylabel = "C₁₁₁₁", title = "Three scales", legend = false, color = :steelblue
)
p1
````

## §5 Sensitivity across the scales

A `nested` lens addresses a scalar *inside* the inner cell, so a derivative of
the outermost estimate with respect to an inner-scale modulus costs one
forward-mode pass through the whole chain.

````@example multiscale_assemblies
lens = nested(:M, :C, property(:matrix, :C, :μ))
idx = C -> canonical_components(C)[1, 2, 1, 2]
d_ad = derivative(outer, MoriTanaka(), lens; indexer = idx)
x₀ = get_param(outer, lens)
d_fd = (
    idx(homogenize(set_param(outer, lens, x₀ + 1.0e-6), MoriTanaka(), :C)) -
        idx(homogenize(set_param(outer, lens, x₀ - 1.0e-6), MoriTanaka(), :C))
) / 2.0e-6
@printf "\nd(outer C₁₂₁₂)/d(inner matrix μ) : AD %.10f   FD %.10f\n" d_ad d_fd
````

The lenses an assembly answers are its own: `radius_param` and `center_param`
for the geometry, `property` for the moduli. It has no `amount` — volume
fractions are *derived* from the geometry and the cell size, so there is
nothing to vary independently — and asking for one says so.

````@example multiscale_assemblies
for lens in (amount(:p1), shape_param(:semi_axes))
    try
        get_param(inner, lens)
    catch e
        println("  ", nameof(typeof(lens)), " → ", first(split(sprint(showerror, e), ";")))
    end
end
````

## §6 The cost of an anisotropic reference

The isotropic interaction tensor is a closed form; the anisotropic one is a
quadrature differentiated twice, so it is some three orders of magnitude
dearer. That is the cost of the chaining above, and it is why the dispatcher
keeps the closed form whenever the reference is isotropic.

````@example multiscale_assemblies
ia, ib, r = Sphere(), Sphere(0.8), [0.0, 0.0, 4.0]
Cgen = Tens(components(C_m))
interaction_tensor(ia, ib, r, C_m); interaction_tensor(ia, ib, r, Cgen)   # warm up
t_iso = @elapsed for _ in 1:200
    interaction_tensor(ia, ib, r, C_m)
end
t_ani = @elapsed for _ in 1:20
    interaction_tensor(ia, ib, r, Cgen)
end
@printf "\nisotropic closed form : %8.1f µs\n" t_iso / 200 * 1.0e6
@printf "anisotropic multipole : %8.1f µs   (same values, generic type)\n" t_ani / 20 * 1.0e6
T_iso, T_gen = interaction_tensor(ia, ib, r, C_m), interaction_tensor(ia, ib, r, Cgen)
@printf "agreement             : %.2e\n" norm(T_gen - T_iso) / norm(T_iso)

p_full = plot(p1; size = (700, 430))
p_full
````

The last figure repeats the bar chart of §4, the component ``C_{1111}`` of the
matrix and of each of the three scales built on it.

## Where to go next

Every scheme above, mean-field or N-body, gives concentration tensors as well
as an effective stiffness. [Thermal expansion and Biot tensor](@ref tut-levin)
closes the tutorials on schemes with what those tensors give beyond the
stiffness, through Levin's theorem. The two N-body schemes are taken to published results
in [The cluster model on cubic arrays](@ref app-cluster-model) and
[The equivalent inclusion method, against a published table](@ref app-eim-assembly),
and the `Homogenized` mechanism used throughout this page is described in
[Multiscale models](@ref man-multiscale).

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


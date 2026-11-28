# # [Frequency or time? Three approaches to the same viscoelastic composite](@id tut-freq-vs-time)
#
# !!! info "Before this page"
#     The tutorials [Viscoelastic composites](@ref tut-viscoelasticity), where
#     the three approaches are first called, and
#     [Choosing a numerical Laplace inversion](@ref tut-laplace-inversion), whose
#     default algorithm runs the third one; the correspondence principle that
#     makes them agree is stated in
#     [The Laplace-Carson approach](@ref th-laplace-carson).
#
# `MeanFieldHomogenization` reaches the effective behavior of a linear viscoelastic
# composite by three entirely separate roads:
#
# - the **frequency approach** — replace every modulus by its complex counterpart
#   and call [`homogenize`](@ref) unchanged, as in the
#   [viscoelastic composites tutorial](@ref tut-viscoelasticity);
# - the **time approach** — [`homogenize_alv`](@ref), which discretizes the
#   Volterra operators on a time grid and never leaves the time domain, as in
#   the [aging creep application](@ref app-aging-creep);
# - the **Laplace-Carson approach** — [`homogenize_lc`](@ref), which does the same
#   and then inverts the answer back to the time domain numerically.
#
# They share no code. For a **non-aging** material the correspondence principle
# says all three must nevertheless agree, and this page checks that they do —
# quantitatively, and with each source of discrepancy identified rather than
# merely bounded.
#
# ## Which way the transform runs
#
# The forward direction is easy: the time approach produces a sampled relaxation
# function ``\mu^{\mathrm{hom}}(t)``, and its **Laplace-Carson transform**
#
# ```math
# \mu^{*}(p) \;=\; p\int_{0}^{\infty}\mu^{\mathrm{hom}}(t)\,e^{-pt}\,\mathrm{d}t,
# \qquad p = i\omega,
# ```
#
# is a plain quadrature. Evaluated at ``p = i\omega`` it is exactly what the
# frequency approach computes directly, and §4 compares the two that way.
#
# The reverse direction — inverting the frequency answer back into the time
# domain — is genuinely ill-posed. §6 runs it with
# [`inverse_carson`](@ref) and reaches the curve of the time-domain approach, so the
# comparison closes in both directions.

import Pkg                                                          #jl
Pkg.activate(joinpath(@__DIR__, "..", "docs"); io = devnull)                 #jl

using MeanFieldHomogenization
using TensND
using LinearAlgebra
using QuadGK
using Printf
using Plots
gr();  # headless backend; GKSwstype is set to "100" before Literate runs

# ## §1 Two standard-solid phases
#
# Each phase is a **standard solid** (Zener): a relaxation function decaying
# from an instantaneous modulus to a finite long-time modulus,
#
# ```math
# \mu(t) = \mu_\infty + \mu_d\,e^{-t/\tau_\mu},
# ```
#
# with ``\mu_\infty`` the relaxed (long-time) shear modulus, ``\mu_d`` the
# relaxing part, ``\tau_\mu`` the shear relaxation time, and likewise
# ``(k_\infty, k_d, \tau_k)`` in bulk. A finite ``\mu_\infty`` keeps the
# composite from flowing indefinitely, so the relaxation function has a plateau
# that the truncated time grid can actually reach — the one requirement of the
# comparison below.
#
# The Laplace-Carson transform of such a kernel is elementary,
# ``\mathrm{LC}\{a + b\,e^{-t/\tau}\}(p) = a + b\,\dfrac{p\tau}{1+p\tau}``,
# which is what feeds the frequency approach.

# A standard solid in each channel is [`zener_maxwell`](@ref), and
# [`iso_rheology`](@ref) pairs the two into an isotropic fourth-order model. The
# point of describing the material this way is that **one object serves all
# three approaches**: `carson_relaxation(z, p)` is the transformed stiffness the
# frequency and Laplace-Carson approaches need, and `ViscoLaw(z)` is the
# time-domain kernel the aging approach needs. Nothing has to be written twice,
# so the three approaches are guaranteed to be comparing the same material.

standard_solid(k∞, k_d, τk, μ∞, μ_d, τμ) =
    iso_rheology(zener_maxwell(k∞, k_d, τk), zener_maxwell(μ∞, μ_d, τμ))

const Z_MATRIX = standard_solid(30.0, 20.0, 1.0, 10.0, 8.0, 0.7)
const Z_INCL = standard_solid(80.0, 10.0, 2.0, 30.0, 5.0, 1.5)
const F_INCL = 0.3

# ## §2 The frequency approach
#
# Nothing viscoelastic happens here: an RVE of `ComplexF64` moduli goes through
# the ordinary Mori-Tanaka scheme, and the effective shear modulus is read off
# the result.

function mu_frequency(ω)
    p = im * ω
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => carson_relaxation(Z_MATRIX, p)); fraction = :rest)
    add_phase!(
        rve, :I, Ellipsoid(1.0), Dict(:C => carson_relaxation(Z_INCL, p));
        fraction = F_INCL
    )
    return TensND.get_data(homogenize(rve, MoriTanaka()))[2] / 2
end;

# ## §3 The time approach, and how to read a relaxation function out of it
#
# [`homogenize_alv`](@ref) returns the effective operator as a ``6n \times 6n``
# block matrix ``\widetilde{\mathbb{C}}`` acting on a *strain history* sampled on
# the grid — the trapezoidal representation of the Stieltjes integral
# ``\boldsymbol\sigma(t_i) = \int_{t_0}^{t_i}\mathbb{C}(t_i,t'):\mathrm{d}\boldsymbol\varepsilon(t')``
# [sanahuja2013](@cite). Its blocks are *differences* of kernel values, not
# kernel values, so reading ``\mathbb{C}^{\mathrm{hom}}(t)`` off a column would be wrong.
#
# The physical extraction is a relaxation test. Applying a **unit strain step at
# ``t = 0``** means a history vector whose every time slot holds the same strain,
# so the stress at ``t_i`` is the row sum:
#
# ```math
# \mathbb{C}^{\mathrm{hom}}(t_i) \;=\; \sum_j \widetilde{\mathbb{C}}_{ij}.
# ```
#
# [`iso_params_from_blocks`](@ref) splits the block matrix into its two isotropic
# parts ``\alpha = 3k`` and ``\beta = 2\mu``, so the row sums of ``\beta`` give
# ``2\mu^{\mathrm{hom}}(t_i)`` directly.

function mu_relaxation(times)
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => ViscoLaw(Z_MATRIX)); fraction = :rest)
    add_phase!(
        rve, :I, Ellipsoid(1.0), Dict(:C => ViscoLaw(Z_INCL));
        fraction = F_INCL
    )
    R̃ = homogenize_alv(rve, MoriTanaka(), :C; times = times)
    _, β = iso_params_from_blocks(R̃)
    return vec(sum(β, dims = 2)) ./ 2      # 2μ(tᵢ) → μ(tᵢ)
end

times = collect(range(0.0, 40.0; length = 401))
μ_t = mu_relaxation(times)

@printf(
    "μ_hom(0) = %.5f  (instantaneous)      μ_hom(T = %.0f) = %.5f  (relaxed)\n",
    μ_t[1], times[end], μ_t[end]
)

# The grid must be long enough for the plateau to be reached: the tail beyond
# ``T`` is then a constant, and its contribution to the transform is the closed
# form ``\mu^{\mathrm{hom}}(T)\,e^{-pT}`` rather than a truncation error.

function mu_from_time(ω, times, μ_t)
    p = im * ω
    interp(t) = begin
        i = searchsortedlast(times, t)
        i ≥ length(times) && return μ_t[end]
        θ = (t - times[i]) / (times[i + 1] - times[i])
        (1 - θ) * μ_t[i] + θ * μ_t[i + 1]
    end
    I, _ = quadgk(t -> interp(t) * exp(-p * t), times[1], times[end]; rtol = 1.0e-11)
    return p * I + μ_t[end] * exp(-p * times[end])
end;

# ## §4 The comparison

ωs = exp10.(range(-1.5, 1.5; length = 25))
μ_freq = [mu_frequency(ω) for ω in ωs]
μ_time = [mu_from_time(ω, times, μ_t) for ω in ωs]
rel_err = abs.(μ_freq .- μ_time) ./ abs.(μ_freq)

@printf("\n   ω      Re μ* (freq)  Re μ* (time)  Im μ* (freq)  Im μ* (time)   rel. err\n")
for i in eachindex(ωs)[1:4:end]
    @printf(
        "%7.3f   %11.5f  %12.5f  %12.5f  %12.5f   %.2e\n",
        ωs[i], real(μ_freq[i]), real(μ_time[i]),
        imag(μ_freq[i]), imag(μ_time[i]), rel_err[i]
    )
end

p1 = plot(
    ωs, real.(μ_freq); xscale = :log10, lw = 2, color = :blue,
    label = "Re — frequency approach", xlabel = "ω", ylabel = "μ*_hom(ω)",
    title = "Mori-Tanaka, f = $F_INCL", legend = :right,
)
plot!(p1, ωs, imag.(μ_freq); lw = 2, color = :red, label = "Im — frequency approach")
scatter!(
    p1, ωs, real.(μ_time); marker = :circle, ms = 3, color = :blue,
    markerstrokewidth = 0, label = "Re — time approach + LC"
)
scatter!(
    p1, ωs, imag.(μ_time); marker = :circle, ms = 3, color = :red,
    markerstrokewidth = 0, label = "Im — time approach + LC"
)

p2 = plot(
    ωs, rel_err; xscale = :log10, yscale = :log10, lw = 2, color = :black,
    xlabel = "ω", ylabel = "relative difference", legend = false,
    title = "Δt = $(round(times[2] - times[1], digits = 3))",
)
plt = plot(
    p1, p2; layout = (1, 2), size = (950, 400),
    left_margin = 5Plots.mm, bottom_margin = 5Plots.mm,
)

# ## §5 The difference is the time step, and nothing else
#
# The two approaches do not agree exactly, and they should not: the time approach
# integrates the Volterra operator with the trapezoidal rule. Halving ``\Delta t``
# should therefore divide the discrepancy by four — which is a much stronger
# statement than a single small number, because it identifies *what* the
# remaining difference is.

@printf("\n   Δt        relative difference at ω = 1\n")
prev = NaN
for npts in (101, 201, 401)
    tg = collect(range(0.0, 40.0; length = npts))
    e = abs(mu_from_time(1.0, tg, mu_relaxation(tg)) - mu_frequency(1.0)) / abs(mu_frequency(1.0))
    ratio = isnan(prev) ? "" : @sprintf("   (÷ %.2f)", prev / e)
    @printf("%7.3f     %.3e%s\n", tg[2] - tg[1], e, ratio)
    global prev = e
end

# The factor is 4 to two digits: the entire gap between the frequency and the
# time approach is the trapezoidal error, and the two implementations agree in the
# continuum limit.

# ## §6 The third approach: inverting the frequency answer
#
# Everything so far ran the transform the *easy* way. The reverse direction is
# now available too: [`homogenize_lc`](@ref) evaluates the same Mori-Tanaka
# estimate at the Carson variables an inversion algorithm asks for, and hands
# back ``\mu^{\mathrm{hom}}(t)`` directly.
#
# Note what is *not* needed: no time grid, no Volterra operator, no trapezoidal
# rule. The answer at `t = 7` costs a couple of dozen elastic homogenizations
# and nothing else, whereas the time approach has to march the whole history up to
# `t = 7` to get there.

function cell_lc(p)
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => carson_relaxation(Z_MATRIX, p)); fraction = :rest)
    add_phase!(
        rve, :I, Ellipsoid(1.0), Dict(:C => carson_relaxation(Z_INCL, p));
        fraction = F_INCL
    )
    return rve
end

probe_times = [0.05, 0.2, 1.0, 3.0, 10.0, 30.0]
μ_lc = [
    TensND.get_data(C)[2] / 2
        for C in homogenize_lc(cell_lc, MoriTanaka(), :C; times = probe_times)
]

# The three inversion algorithms should agree with *each other* far more
# closely than any of them agrees with the discretized time approach, because they
# are approximating the same exact quantity while the time approach approximates a
# different one.

μ_lc_gs = [
    TensND.get_data(C)[2] / 2
        for C in homogenize_lc(
            cell_lc, MoriTanaka(), :C; times = probe_times, method = GaverStehfest(16)
        )
]
μ_lc_dh = [
    TensND.get_data(C)[2] / 2
        for C in homogenize_lc(
            cell_lc, MoriTanaka(), :C; times = probe_times, method = DeHoog()
        )
]

interp_time(t) = begin
    i = clamp(searchsortedlast(times, t), 1, length(times) - 1)
    θ = (t - times[i]) / (times[i + 1] - times[i])
    (1 - θ) * μ_t[i] + θ * μ_t[i + 1]
end

@printf("\n     t     μ (time approach)   μ (LC/Talbot)   LC/GS − Talbot   LC/deHoog − Talbot   time − LC\n")
for (i, t) in enumerate(probe_times)
    @printf(
        "%7.2f   %13.7f   %13.7f   %14.2e   %18.2e   %9.2e\n",
        t, interp_time(t), μ_lc[i],
        abs(μ_lc_gs[i] - μ_lc[i]) / μ_lc[i],
        abs(μ_lc_dh[i] - μ_lc[i]) / μ_lc[i],
        abs(interp_time(t) - μ_lc[i]) / μ_lc[i]
    )
end

# The last three columns are the point of the whole page. Reading them right to
# left:
#
# * **`time − LC`** is the *trapezoidal* error of the time approach on this grid —
#   the same quantity §5 showed converging at order 2. It is by far the largest
#   discrepancy (`8e-4` at `t = 0.05`) and it is a property of the time approach
#   alone. It shrinks to `3e-13` by `t = 30`, not because the quadrature
#   improves but because the relaxation function has reached its plateau and
#   there is nothing left to integrate badly.
# * **`LC/deHoog − Talbot`**, a flat `1e-9` across five decades of time, is the
#   *inversion* error. Two completely different quadratures — a Hankel contour
#   and an accelerated Fourier series on a Bromwich line — landing on the same
#   number to nine digits is a strong statement that both have converged.
# * **`LC/GS − Talbot`**, between `1e-8` and `3e-6`, is
#   [`GaverStehfest`](@ref)'s own budget: it gives five to eight digits instead
#   of twelve, in exchange for evaluating the scheme at **real** `p` only, which
#   keeps the whole sweep in real arithmetic.
#
# So the errors separate cleanly and each is attributable — which is a far more
# useful statement than "the three approaches agree to a millesimal", and a much
# better test: a regression in any one of the three would move exactly one
# column.

## Log time axis: the whole relaxation happens in the first two decades, and a
## linear axis would pile every probe point against the left edge.
p3 = plot(
    times[2:end], μ_t[2:end];
    xscale = :log10, lw = 2, color = :black,
    label = "time approach (ALV, Δt = $(round(times[2] - times[1], digits = 3)))",
    xlabel = "t", ylabel = "μ_hom(t)", legend = :topright,
    title = "Back in the time domain, three ways"
)
scatter!(
    p3, probe_times, μ_lc;
    marker = :circle, ms = 7, color = :crimson, markerstrokewidth = 0,
    label = "Laplace-Carson + FixedTalbot"
)
scatter!(
    p3, probe_times, μ_lc_gs;
    marker = :diamond, ms = 5, color = :seagreen, markerstrokewidth = 0,
    label = "…+ GaverStehfest (real p)"
)

p4 = plot(
    probe_times, abs.(μ_lc_dh .- μ_lc) ./ μ_lc;
    xscale = :log10, yscale = :log10, lw = 2, marker = :circle, color = :royalblue,
    label = "inversion error (deHoog vs Talbot)",
    xlabel = "t", ylabel = "relative difference", legend = :right,
    title = "the two error sources, separated"
)
plot!(
    p4, probe_times, abs.(μ_lc_gs .- μ_lc) ./ μ_lc;
    lw = 2, marker = :diamond, color = :seagreen, label = "GaverStehfest budget"
)
plot!(
    p4, probe_times, [abs(interp_time(t) - μ_lc[i]) / μ_lc[i] for (i, t) in enumerate(probe_times)];
    lw = 2, marker = :square, color = :black, label = "trapezoidal error of the time approach"
)

plt3 = plot(
    p3, p4; layout = (1, 2), size = (1050, 420),
    left_margin = 5Plots.mm, bottom_margin = 5Plots.mm
)
plt3

# !!! note "This only works because the material does not age"
#     Both transform approaches need ``\mathbb{C}(t, t')`` to depend on ``t - t'``
#     alone. When a phase solidifies progressively, ``t`` and ``t'`` enter
#     independently, the Laplace-Carson transform no longer factorizes the
#     convolution, and *two of the three approaches simply cease to exist* — which
#     is why [`homogenize_alv`](@ref) is not a redundant implementation. See the
#     [aging creep application](@ref app-aging-creep) for a case
#     where only the time approach applies.

const figdir = joinpath(@__DIR__, "figures")                        #jl
isdir(figdir) || mkdir(figdir)                                       #jl
figpath = joinpath(figdir, "61_freq_vs_time.png")                    #jl
savefig(plt, figpath)                                                #jl
figpath3 = joinpath(figdir, "61_three_routes.png")                   #jl
savefig(plt3, figpath3)                                              #jl
display(plt)                                                         #jl
display(plt3)                                                        #jl
@printf "\nSaved : %s\n        %s\n" figpath figpath3                #jl

# ## Where to go next
#
# Once the matrix ages, the time approach is the only one left. Its objects, a history
# on a time grid, a kernel turned into a matrix and the inverse that turns a
# relaxation into a creep function, are taken apart on scalar examples in
# [Volterra operators: interpolation and inversion](@ref tut-volterra-inversion).
# [Aging viscoelastic schemes side by side](@ref tut-alv-schemes) then runs four
# schemes along it on an aging matrix, and shows where the shape assumed for the
# spatial distribution of the inclusions decides the answer. The time
# discretization behind [`homogenize_alv`](@ref) is derived in
# [Aging linear Volterra behavior (ALV)](@ref th-viscoelasticity).

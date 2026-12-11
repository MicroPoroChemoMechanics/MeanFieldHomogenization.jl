# docs/literate.jl
#
# Runs Literate.jl over the `scripts/` demos that are published as tutorial
# pages. Produces, per script:
#
#   - a Documenter-ready markdown page  -> docs/src/tutorials/generated/
#     (executed by Documenter itself via `@example` when `makedocs` runs —
#     Literate's `markdown(...; documenter=true)` leaves `execute=false`)
#   - a cleaned standalone .jl script   -> docs/generated_scripts/
#     (markup-only lines stripped, `#jl` directives resolved)
#   - optionally, a pre-run Jupyter notebook -> docs/generated_notebooks/
#     — off by default, see NOTEBOOKS below
#
# Called from `docs/make.jl` *before* `makedocs`, so the generated markdown
# exists when Documenter's `pages` list references it.
#
# There is no longer a separate "Gallery" section: a page generated from a
# script and a page written by hand are both just tutorials, and the reader has
# no reason to care which is which. What decides whether a script is published
# is the same as before — does it cover a topic no other tutorial does — with
# the classification kept in `Assets/plans/MFH_LITERATE_SCRIPTS.md`. Scripts
# that duplicate an existing tutorial stay plain scripts, and SymPy-heavy ones
# are published only when the symbolic derivation is the subject of the page
# (they are re-executed on every docs build).
#
# `PUBLISHED_SCRIPTS` maps each script to its **page name**. Scripts keep their
# numeric prefixes (they encode a running order), while pages carry thematic
# names, so inserting a tutorial never forces a renumbering. The mapping is what
# Literate's `name` option is for.

using Literate

const SCRIPTS_DIR = joinpath(@__DIR__, "..", "scripts")
const TUTORIAL_MD_DIR = joinpath(@__DIR__, "src", "tutorials", "generated")
const APPLICATION_MD_DIR = joinpath(@__DIR__, "src", "applications", "generated")

# A generated page whose subject is **one published result** belongs under
# Applications, not Tutorials: a tutorial teaches how to drive the library,
# whereas these exist to reproduce a particular paper's numbers and are read for
# the comparison. Listed by page name, so the routing is visible here rather
# than implied by the navigation in `make.jl`.
const APPLICATION_PAGES = Set(["pore_routes", "insulating_torus", "conformal_holes", "elliptic_hole", "coated_inclusion_estimates", "aging_coated_spheres", "graded_interphase", "hill_transformation", "cluster_model", "eim_assembly", "multipole_spheres", "multipole_spheroids", "stokes_darcy_permeability", "itz_elastic_limit", "crack_contacts", "narrow_cracks", "squirt_dispersion", "ktb_cracks", "fluid_filled_pores", "interacting_cracks", "cross_property", "elliptical_holes_anisotropic", "stress_induced_anisotropy", "ellipsoidal_cavities"])

# The chapter on material laws (`MaterialLaws`) is written as one script per
# model, theory and code together, under `scripts/material_laws/`; its pages,
# named `ml_*`, go to that chapter.
const MATERIAL_LAW_MD_DIR = joinpath(@__DIR__, "src", "material_laws", "generated")

"Where a generated page is written, by what it is for."
page_md_dir(page) = startswith(page, "ml_") ? MATERIAL_LAW_MD_DIR : page in APPLICATION_PAGES ? APPLICATION_MD_DIR : TUTORIAL_MD_DIR
const NOTEBOOK_DIR = joinpath(@__DIR__, "generated_notebooks")
const CLEAN_SCRIPT_DIR = joinpath(@__DIR__, "generated_scripts")

const PUBLISHED_SCRIPTS = [
    "02_hill_elasticity.jl" => "hill_tensors",
    "17_crack_routes.jl" => "crack_routes",
    "18_rice_cracks.jl" => "rice_cracks",
    "30_average_nlayers.jl" => "layered_sphere",
    "31_local_nlayers.jl" => "layered_sphere_local_fields",
    "69_layered_sphere_symbolic.jl" => "layered_sphere_symbolic",
    "68_layered_cylinder_symbolic.jl" => "layered_cylinder_symbolic",
    "72_layered_cylinder.jl" => "layered_cylinder",
    "32_spheroid_effective_conductivity.jl" => "layered_spheroid_effective",
    "33_laminate_basics.jl" => "laminate",
    "34_laminate_interfaces.jl" => "laminate_interfaces",
    "36_laminate_multiscale.jl" => "laminate_multiscale",
    "39_laminate_alv.jl" => "laminate_alv",
    "112_aging_layered_spheroid.jl" => "aging_layered_spheroid",
    "115_aging_anisotropic_reference.jl" => "aging_anisotropic_reference",
    "35_spheroid_interfaces.jl" => "layered_spheroid_interfaces",
    "37_spheroid_hc_conductivity.jl" => "layered_spheroid_hc",
    "43_secant_elastoplasticity.jl" => "secant_elastoplasticity",
    "59_alv_sensitivities.jl" => "alv_sensitivities",
    "61_freq_vs_time.jl" => "freq_vs_time",
    "62_alv_schemes.jl" => "alv_schemes",
    "67_volterra_interpolation_inversion.jl" => "volterra_inversion",
    "63_kelvin_maxwell.jl" => "kelvin_maxwell",
    "64_laplace_inversion.jl" => "laplace_inversion",
    "65_rheological_models.jl" => "rheological_models",
    "48_itz_elastic_limit.jl" => "itz_elastic_limit",
    "70_symmetrization_showcase.jl" => "symmetrization",
    "71_brinkman_permeability.jl" => "stokes_darcy_permeability",
    "73_conformal_holes.jl" => "conformal_holes",
    "90_elliptic_hole.jl" => "elliptic_hole",
    "74_coated_inclusion_estimates.jl" => "coated_inclusion_estimates",
    "75_crack_contact_islands.jl" => "crack_contacts",
    "76_narrow_cracks.jl" => "narrow_cracks",
    "77_supersphere_pore_routes.jl" => "pore_routes",
    "78_insulating_torus.jl" => "insulating_torus",
    "79_graded_interphase.jl" => "graded_interphase",
    "80_custom_inclusion_contract.jl" => "custom_inclusion_contract",
    "81_aging_coated_spheres.jl" => "aging_coated_spheres",
    "84_neural_inclusion_ellipsoid.jl" => "neural_inclusion",
    "85_neural_excentered_sphere.jl" => "neural_excentered_sphere",
    "86_crack_distributions.jl" => "crack_distributions",
    "87_aging_ages_aspect.jl" => "aging_ages_aspect",
    "91_cluster_cubic_arrays.jl" => "cluster_model",
    "92_multiscale_assemblies.jl" => "multiscale_assemblies",
    "93_eim_disk_assembly_2d.jl" => "eim_assembly",
    "95_multipole_spheres.jl" => "multipole_spheres",
    "99_multipole_spheroids.jl" => "multipole_spheroids",
    "96_nano_spheroids.jl" => "nano_spheroids",
    "97_hill_reduction.jl" => "hill_reduction",
    "116_field_around_inclusion.jl" => "field_around_inclusion",
    "98_hill_transformation_2020.jl" => "hill_transformation",
    "100_derivative_routes.jl" => "derivative_routes",
    "101_layered_sphere_radial_symbolic.jl" => "layered_sphere_radial_symbolic",
    "102_layered_cylinder_radial_symbolic.jl" => "layered_cylinder_radial_symbolic",
    "103_layered_sphere_first_order_symbolic.jl" => "layered_sphere_first_order_symbolic",
    "104_layered_cylinder_first_order_symbolic.jl" => "layered_cylinder_first_order_symbolic",
    "105_graded_layers_interfaces.jl" => "graded_layers_interfaces",
    "106_squirt_dispersion.jl" => "squirt_dispersion",
    "107_ktb_crack_characterization.jl" => "ktb_cracks",
    "108_fluid_filled_pores.jl" => "fluid_filled_pores",
    "109_interacting_cracks.jl" => "interacting_cracks",
    "110_cross_property_connections.jl" => "cross_property",
    "111_elliptical_holes_anisotropic_plate.jl" => "elliptical_holes_anisotropic",
    "113_stress_induced_anisotropy_cracks.jl" => "stress_induced_anisotropy",
    "114_ellipsoidal_cavities.jl" => "ellipsoidal_cavities",
    "material_laws/01_plasticity.jl" => "ml_plasticity",
    "material_laws/02_damage.jl" => "ml_damage",
    "material_laws/03_biot.jl" => "ml_biot",
    "material_laws/10_secant.jl" => "ml_secant",
    "material_laws/11_uniform_fields.jl" => "ml_uniform_fields",
    "material_laws/12_polycrystals.jl" => "ml_polycrystals",
    "material_laws/13_incremental_tangent.jl" => "ml_incremental_tangent",
    "material_laws/14_affine.jl" => "ml_affine",
    "material_laws/15_crack_damage.jl" => "ml_crack_damage",
    "material_laws/16_closing_cracks.jl" => "ml_closing_cracks",
    "material_laws/17_strength.jl" => "ml_strength",
    "material_laws/18_frictional_strength.jl" => "ml_frictional_strength",
    "material_laws/19_affine_evp.jl" => "ml_affine_evp",
    "material_laws/20_quasi_elastic.jl" => "ml_quasi_elastic",
]

# `81_fe_crack_eshelby.jl`, `82_fe_crack_schemes.jl`,
# `83_fe_excentered_sphere.jl` and `89_fe_concave_pores.jl` are
# deliberately *not* published: they mesh and
# factorize (up to a 2·10⁵-dof system, several times over, for the crack), so a
# gallery page would add minutes to every documentation build and pull
# `gmsh_jll` into the docs environment.  They are standalone scripts, run from
# `scripts/fe/`, and their content is covered by the hand-written manual pages
# `manual/fe_inclusions.md` and
# `applications/recycled_aggregate.md`.

"""
    check_pkg_markers()

Fail loudly if a published script carries a bare `Pkg.activate` — the one
mistake that breaks the whole build rather than a single page. Cheap enough to
run on every build.

The box at the top of this file explains what it costs to find this out the
expensive way: on 2026-07-30 a single missing marker failed 125 `@example`
blocks across 18 pages, most of them in files nobody had touched.
"""
function check_pkg_markers()
    offenders = String[]
    for (script, _) in PUBLISHED_SCRIPTS
        path = joinpath(SCRIPTS_DIR, script)
        isfile(path) || continue
        for line in eachline(path)
            occursin(r"^\s*(import\s+Pkg|Pkg\.activate)", line) &&
                !occursin("#jl", line) &&
                push!(offenders, "$script: $(strip(line))")
        end
    end
    isempty(offenders) || error(
        "Published scripts carry a bare `Pkg.activate` (missing the `#jl` marker).\n" *
            "This would switch the active project mid-build and break every @example\n" *
            "block in the documentation, not just these pages:\n  " *
            join(offenders, "\n  ")
    )
    return nothing
end

# ── NOTEBOOKS ────────────────────────────────────────────────────────────────
# The notebook pass *executes* every published script, and on this manual that
# costs more wall clock than the whole rest of the build put together. It was
# generating an artifact nothing consumed: no page links to
# `docs/generated_notebooks/`, no workflow uploads it, and the directory is
# gitignored, so the notebooks never left the machine that built them. They are
# therefore off by default.
#
# `MFH_DOCS_NOTEBOOKS=1` turns the pass back on — that is all that is needed to
# get the pre-run notebooks back, unchanged.
#
# To actually *publish* them, three things are missing, none of them here:
#   1. write them under `docs/src/` (Documenter only copies what is in `src`),
#      e.g. `docs/src/notebooks/`;
#   2. link to each one from its tutorial page, so a reader can reach it;
#   3. set `MFH_DOCS_NOTEBOOKS=1` in `.github/workflows/Documentation.yml`,
#      or the deployed site links to files the CI never produced.
const BUILD_NOTEBOOKS = get(ENV, "MFH_DOCS_NOTEBOOKS", "0") == "1"

# On the default branch, not at the commit of the build: the generated pages are
# versioned, and a commit in the link would change every one of them at each build.
const SCRIPTS_URL = "https://github.com/MicroPoroChemoMechanics/MeanFieldHomogenization.jl/blob/main/scripts/"

"""
    with_script_link(script) -> Function

A Literate `preprocess` that puts, under the title of the page, where its code
lives as one runnable file: the blocks of a generated page are the script
itself, so a reader can copy it in one piece or run it end to end.
"""
function with_script_link(script)
    return function (content)
        lines = split(content, '\n'; keepempty = true)
        i = findfirst(l -> startswith(l, "# # "), lines)
        i === nothing && return content
        tip = [
            "#",
            "# !!! tip \"The whole page as one script\"",
            "#     Every block of this page, in order, is [`scripts/$(script)`]($(SCRIPTS_URL)$(script)).",
            "#     From a clone of the repository, `julia --project=docs -e 'using Pkg; Pkg.instantiate()'`",
            "#     once, then `julia scripts/$(script)`, runs it end to end.",
        ]
        return join(vcat(lines[1:i], tip, lines[(i + 1):end]), '\n')
    end
end

function build_tutorial_pages()
    check_pkg_markers()
    mkpath(TUTORIAL_MD_DIR)
    mkpath(APPLICATION_MD_DIR)
    mkpath(MATERIAL_LAW_MD_DIR)
    mkpath(CLEAN_SCRIPT_DIR)
    BUILD_NOTEBOOKS && mkpath(NOTEBOOK_DIR)
    for (script, page) in PUBLISHED_SCRIPTS
        src = joinpath(SCRIPTS_DIR, script)
        isfile(src) || error("docs/literate.jl: published script not found: $src")
        Literate.markdown(src, page_md_dir(page); documenter = true, name = page, preprocess = with_script_link(script))
        Literate.script(src, CLEAN_SCRIPT_DIR; name = page)
        BUILD_NOTEBOOKS && Literate.notebook(src, NOTEBOOK_DIR; name = page)
    end
    return nothing
end

build_tutorial_pages()

# =============================================================================
#  green_decuhr.jl — direct 2-D DECUHR cubature for the elliptic-crack COD.
#  Uses `Integrals.jl` with `DecuhrAlgorithm` (Espelid & Genz 1994), which
#  integrates over hyperrectangles of dimension two or more: the ribbon, whose
#  reduced kernel is a single 1-D integral, has no DECUHR path (see the ribbon
#  `_kernel` in `api.jl`).
#
#  The integrand is smooth on (φ, α) ∈ [0, 2π] × [0, π/2].  We pass
#  `singul = 1, alpha = 0.0` to `DecuhrAlgorithm`, which degrades to
#  ordinary adaptive Gauss and bypasses the Float64-only `alpha`
#  auto-estimation path — keeping ForwardDiff compatibility.
#
#  The integrand and the closing step are those of the nested-QuadGK
#  counterpart, in `green_nestedquadgk.jl` (`_elliptic_cod_kernel` and what
#  follows it).
# =============================================================================

# -----------------------------------------------------------------------------
#  Direct 2-D cubature for elliptic COD — DECUHR version
# -----------------------------------------------------------------------------

"""
    _cod_elliptic_decuhr_direct(c, C₀; abstol, reltol, maxiters)

Direct 2-D DECUHR cubature (via `Integrals.DecuhrAlgorithm`) over the
elliptic-crack COD integrand on ``(\\varphi, \\alpha) \\in [0, 2\\pi]\\times[0, \\pi/2]``.
Smooth integrand — `alpha = 0.0` forced for ForwardDiff compatibility.
"""
function _cod_elliptic_decuhr_direct(
        c::EllipticCrack{T}, C₀;
        abstol::Real = 1.0e-8,
        reltol::Real = 1.0e-6,
        maxiters::Int = 100_000
    ) where {T <: Number}
    k = _elliptic_cod_kernel(c, C₀)
    function integrand(u, _)
        ρ, section = _elliptic_cod_section(k, u[1])
        return _elliptic_cod_integrand(k, ρ, section, u[2])
    end
    Tvec = MFH_Core._decuhr_cubature(
        integrand, [0.0, 0.0], [2π, π / 2];
        wrksub = max(5000, maxiters ÷ 32),
        abstol = abstol, reltol = reltol, maxiters = maxiters
    )
    return _elliptic_cod_from_integral(k, Tvec)
end

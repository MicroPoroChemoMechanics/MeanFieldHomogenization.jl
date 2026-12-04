# =============================================================================
#  green_nestedquadgk.jl — ForwardDiff-compatible evaluation of Q̂*_{nn}
#  and direct 2D cubature for the elliptic-crack COD, using **nested 1-D
#  QuadGK quadrature** (historical default shipped under the `_decuhr`
#  suffix).  Shared 2-D helpers (`_A_and_Tn`, `_phi_cache`,
#  `_qnn_pair_components`; the 3×3 inverse is TensND's `inv3`) live in
#  `src/Core/green_helpers.jl`.  The true DECUHR-based counterpart lives
#  in `green_decuhr.jl`.
# =============================================================================

"""
    _Qnn_star_nestedquadgk(C, ξs, n̂; abstol, reltol, maxiters) -> Matrix

ForwardDiff-compatible evaluation of the reduced kernel
``\\hat{\\boldsymbol{Q}}^{\\star}_{nn}(\\underline{\\xi}^{\\star})``
[kanaunlevin2009, barthelemyIJSS2026](@cite) by adaptive quadrature of its line
integral along the normal, with ``\\xi_n = \\rho\\cot\\alpha`` and the two
signs of ``\\xi_n`` taken together.
"""
function _Qnn_star_nestedquadgk(
        C::AbstractArray{TC, 4},
        ξs::AbstractVector{Tξ},
        n̂::AbstractVector{Tnh};
        abstol::Real = 1.0e-8,
        reltol::Real = 1.0e-6,
        maxiters::Int = 100_000
    ) where {TC <: Number, Tξ <: Number, Tnh <: Number}
    T = promote_type(TC, Tξ, Tnh)

    ρ² = T(ξs[1])^2 + T(ξs[2])^2 + T(ξs[3])^2
    ρ = sqrt(ρ²)
    iszero(ρ) && return zeros(T, 3, 3)

    nhat = SVector{3, T}(T(n̂[1]), T(n̂[2]), T(n̂[3]))
    ξshat = SVector{3, T}(T(ξs[1]) / ρ, T(ξs[2]) / ρ, T(ξs[3]) / ρ)

    A, Tn = MFH_Core._A_and_Tn(C, nhat, T)
    Vs, Ks, Kns = MFH_Core._phi_cache(C, Tn, nhat, ξshat, T)

    function vec_at(α)
        ca = T(cos(α)); sa = T(sin(α))
        M = MFH_Core._qnn_pair_components(A, Vs, Ks, Kns, ca, sa, inv(sa * sa))
        return SVector{6, T}(M[1, 1], M[2, 2], M[3, 3], M[1, 2], M[1, 3], M[2, 3])
    end

    # Bounds are plain numbers: the derivatives live in the integrand, and QuadGK
    # has no Gauss–Kronrod rule for a dual interval.
    F = typeof(float(MFH_Core.primal(zero(T))))
    Tvec, _ = QuadGK.quadgk(
        vec_at, zero(F), F(π) / 2;
        atol = abstol, rtol = reltol, maxevals = maxiters, norm = MFH_Core._quadgk_norm
    )

    fac = ρ / (2 * T(π))
    result = Matrix{T}(undef, 3, 3)
    result[1, 1] = Tvec[1] * fac; result[2, 2] = Tvec[2] * fac; result[3, 3] = Tvec[3] * fac
    result[1, 2] = result[2, 1] = Tvec[4] * fac
    result[1, 3] = result[3, 1] = Tvec[5] * fac
    result[2, 3] = result[3, 2] = Tvec[6] * fac
    return result
end

# -----------------------------------------------------------------------------
#  The integrand of the elliptic COD, shared by the two cubatures
# -----------------------------------------------------------------------------

# What does not depend on the point of integration: the stiffness in the frame
# of the crack, that frame, and the two tensors built on its normal.
function _elliptic_cod_kernel(c::EllipticCrack{T}, C₀) where {T <: Number}
    # Frame consistency — see `_crack_local_frame`.
    Carr, lhat, mhat, nhat, basis = _crack_local_frame(c, C₀)
    Tp = promote_type(T, eltype(Carr), eltype(lhat))
    n = Tp[Tp(nhat[1]), Tp(nhat[2]), Tp(nhat[3])]
    l = Tp[Tp(lhat[1]), Tp(lhat[2]), Tp(lhat[3])]
    m = Tp[Tp(mhat[1]), Tp(mhat[2]), Tp(mhat[3])]
    A, Tn = MFH_Core._A_and_Tn(Carr, n, Tp)
    return (; Carr, A, Tn, η = Tp(aspect_ratio(c)), l, m, n, basis)
end

# At the polar angle φ of the crack plane: the radius ρ of the ellipse and the
# quantities of the kernel that depend on φ alone.
@inline function _elliptic_cod_section(k, φ)
    Tp = typeof(k.η)
    cφ = cos(φ); sφ = sin(φ)
    ρ = sqrt(k.η * k.η * cφ * cφ + sφ * sφ)
    invρ = inv(ρ)
    ξshat = SVector{3, Tp}(
        (k.η * cφ * k.l[1] + sφ * k.m[1]) * invρ,
        (k.η * cφ * k.l[2] + sφ * k.m[2]) * invρ,
        (k.η * cφ * k.l[3] + sφ * k.m[3]) * invρ,
    )
    return ρ, MFH_Core._phi_cache(k.Carr, k.Tn, k.n, ξshat, Tp)
end

# The six components of the integrand at (φ, α). In the type of the kernel: the
# angle is a plain number, the stiffness or the aspect ratio may carry
# derivatives.
@inline function _elliptic_cod_integrand(k, ρ, (Vs, Ks, Kns), α)
    Tp = typeof(k.η)
    ca = Tp(cos(α)); sa = Tp(sin(α))
    M = MFH_Core._qnn_pair_components(k.A, Vs, Ks, Kns, ca, sa, ρ / (sa * sa))
    return SVector{6, Tp}(M[1, 1], M[2, 2], M[3, 3], M[1, 2], M[1, 3], M[2, 3])
end

# 𝐁 from the integral of the six components.
function _elliptic_cod_from_integral(k, Tvec)
    Tp = typeof(k.η)
    fac = inv(2 * Tp(π))
    Tmat = Matrix{Tp}(undef, 3, 3)
    Tmat[1, 1] = Tvec[1] * fac; Tmat[2, 2] = Tvec[2] * fac; Tmat[3, 3] = Tvec[3] * fac
    Tmat[1, 2] = Tmat[2, 1] = Tvec[4] * fac
    Tmat[1, 3] = Tmat[3, 1] = Tvec[5] * fac
    Tmat[2, 3] = Tmat[3, 2] = Tvec[6] * fac

    Bmat = (Tp(8) / Tp(3)) .* TensND.inv3(Tmat)
    Bsym = (Bmat .+ transpose(Bmat)) ./ 2
    return TensND.Tens(Tensors.SymmetricTensor{2, 3}((i, j) -> Tp(Bsym[i, j])), k.basis)
end

# -----------------------------------------------------------------------------
#  Direct 2-D cubature for elliptic COD — nested 1-D QuadGK version
# -----------------------------------------------------------------------------

"""
    _cod_elliptic_nestedquadgk_direct(c, C₀; abstol, reltol, maxiters)

Direct 2-D cubature of the elliptic-crack COD integrand via nested
1-D QuadGK (outer over ``\\varphi``, inner over ``\\alpha``).  Same mathematical kernel as
[`_cod_elliptic_decuhr_direct`](@ref); included for comparison with
the DECUHR-based path.
"""
function _cod_elliptic_nestedquadgk_direct(
        c::EllipticCrack{T}, C₀;
        abstol::Real = 1.0e-8,
        reltol::Real = 1.0e-6,
        maxiters::Int = 100_000
    ) where {T <: Number}
    k = _elliptic_cod_kernel(c, C₀)
    inner_atol = abstol / 10
    # Bounds are plain numbers: the derivatives live in the integrand, and QuadGK
    # has no Gauss–Kronrod rule for a dual interval.
    F = typeof(float(MFH_Core.primal(zero(k.η))))

    function outer(φ)
        ρ, section = _elliptic_cod_section(k, φ)
        inner_val, _ = QuadGK.quadgk(
            α -> _elliptic_cod_integrand(k, ρ, section, α), zero(F), F(π) / 2;
            atol = inner_atol, rtol = reltol, maxevals = maxiters, norm = MFH_Core._quadgk_norm
        )
        return inner_val
    end

    Tvec, _ = QuadGK.quadgk(
        outer, zero(F), 2 * F(π);
        atol = abstol, rtol = reltol, maxevals = maxiters, norm = MFH_Core._quadgk_norm
    )
    return _elliptic_cod_from_integral(k, Tvec)
end

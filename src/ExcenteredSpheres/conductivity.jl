# =============================================================================
#  conductivity.jl — conduction through nested spheres of different centers.
#
#  In layer k (between the spheres k − 1 and k) the temperature is harmonic, and
#  is written on the harmonics that are regular in it:
#
#      T_k = Σ b⁽ᵏ⁾_nm y_n^m(x − O_k) + Σ c⁽ᵏ⁾_nm Y_n^m(x − O_{k−1}) ,
#
#  y the regular solid harmonics, bounded inside the sphere k, and Y the
#  irregular ones, singular at O_{k−1}, which is outside the layer. The core has
#  no c, and the matrix is the layer N + 1 about O_N, its regular part being the
#  remote field.
#
#  The interface k is a sphere about O_k, where the harmonics about O_k are
#  orthogonal: its two conditions hold degree by degree and order by order once
#  both sides are written about O_k. Two of the four families already are. The
#  other two are carried there by the addition theorems of TensND
#  (`solid_harmonic_translation`):
#
#    - Y about O_{k−1} → Y about O_k (`IrregularToIrregular`), a series that
#      converges outside the sphere of center O_k through O_{k−1}, hence on the
#      interface k, like (‖O_k − O_{k−1}‖ / r_k)ⁿ;
#    - y about O_{k+1} → y about O_k (`RegularToRegular`), a finite sum.
#
#  Truncated at the degree `nmax`, the conditions of the N interfaces are one
#  linear system. The first translation is the only approximation.
#
#  What a scheme needs is read on the matrix side of the outer sphere: with the
#  remote gradient G and the dipole D of the decaying part, D·x/‖x‖³,
#
#      ⟨grad T⟩ = G + D / r_N³ ,        ⟨k grad T⟩ = k₀ (G − 2 D / r_N³) ,
#
#  the averages being those of the whole particle, the jumps of its interfaces
#  and the flux carried along them included.
# =============================================================================

# Position of the harmonic (n, m) in a vector of the degrees 0:nmax.
@inline _hindex(n::Int, m::Int) = n * (n + 1) + m + 1
_hcount(nmax::Int) = (nmax + 1)^2

# Size on the sphere of radius r of the two harmonics of degree n and order m:
# y_n^m = rⁿ χ_n^m/(n+m)! and Y_n^m = (n−m)! χ_n^m/rⁿ⁺¹, the surface harmonic
# χ_n^m having the mean square (n+m)!/((2n+1)(n−m)!), so that both are measured
# by the norm N_nm = √((n−m)!(n+m)!) of TensND. The unknowns of the system are
# the coefficients times these sizes, each family on the sphere it is centered
# on, and every entry is then of order one: raw coefficients span rⁿ/(n+m)! to
# (n−m)!/rⁿ⁺¹, and the surface harmonics as much again from one order to the
# next, which loses every digit beyond a dozen degrees.
_regular_value(n::Int, m::Int, r::T) where {T} = r^n / TensND.solid_harmonic_norm(TensND.primal_type(T), n, m)
_irregular_value(n::Int, m::Int, r::T) where {T} = TensND.solid_harmonic_norm(TensND.primal_type(T), n, m) / r^(n + 1)

# Temperature and outward flux −k ∂T/∂r on the sphere of radius r, per unit
# size there, of a regular and of an irregular harmonic of degree n.
_regular_state(n::Int, r, k) = SVector(one(r), -k * n / r)
_irregular_state(n::Int, r, k) = SVector(one(r), k * (n + 1) / r)

# Matrix that takes the values, on the sphere of radius `r_from`, of the
# harmonics about the center `from` to the values, on the sphere of radius
# `r_to`, of the harmonics about the center `to` they expand into: column
# (n′, m′) of the source, row (n, m) of the target.
function _translation_matrix(
        kind::TensND.SolidHarmonicTranslation, from::SVector{3, T}, r_from::T, to::SVector{3, T}, r_to::T, nmax::Int
    ) where {T}
    h = TensND.regular_solid_harmonics(to - from, nmax)
    M = zeros(complex(T), _hcount(nmax), _hcount(nmax))
    for n′ in 0:nmax, m′ in (-n′):n′, n in _translated_degrees(kind, n′, nmax), m in (-n):n
        abs(m′ - m) ≤ abs(n′ - n) || continue
        M[_hindex(n, m), _hindex(n′, m′)] = TensND.solid_harmonic_translation(kind, n′, n, m′, m, h) *
            (_sphere_value(kind, n, m, r_to) / _sphere_value(kind, n′, m′, r_from))
    end
    return M
end
_translated_degrees(::TensND.RegularToRegular, n′::Int, nmax::Int) = 0:n′
_translated_degrees(::TensND.IrregularToIrregular, n′::Int, nmax::Int) = n′:nmax
_sphere_value(::TensND.RegularToRegular, n, m, r) = _regular_value(n, m, r)
_sphere_value(::TensND.IrregularToIrregular, n, m, r) = _irregular_value(n, m, r)

"""
    excentered_conduction_solve(s::ExcenteredSphere, k₀, remote; nmax) -> (; regular, irregular)

Coefficients of the temperature in every layer, for the remote field of
coefficients `remote` on the regular harmonics ``y_n^m`` about the outer center
(a vector over the degrees `0:nmax`, the harmonic ``(n, m)`` at the position
``n(n+1)+m+1``, or a matrix of such columns, one per loading).

`regular[k]` holds the coefficients of layer `k` on the ``y_n^m`` about the center
`k`, for `k = 1:N`; `irregular[k]` those of layer `k + 1` on the decaying
``Y_n^m`` about the same center, the last one being the answer of the matrix.
"""
function excentered_conduction_solve(s::ExcenteredSphere{T, N}, k₀, remote::AbstractVecOrMat; nmax::Int) where {T, N}
    ks = ntuple(k -> _iso_scalar(layer_modulus(s, k)), Val(N))
    TP = promote_type(T, typeof(k₀), typeof.(ks)..., interfaces_eltype(s.interfaces), real(eltype(remote)))
    nh = _hcount(nmax)
    size(remote, 1) == nh || throw(
        DimensionMismatch("excentered_conduction_solve: the remote field has $(size(remote, 1)) coefficients, the degrees 0:$(nmax) have $(nh)")
    )
    radii = TP.(s.radii)
    centers = map(c -> SVector{3, TP}(c), s.centers)
    # unknowns: b⁽¹⁾, then (c⁽ᵏ⁾, b⁽ᵏ⁾) for k = 2:N, then c⁽ᴺ⁺¹⁾, the decaying part of the matrix
    offb(k) = (2k - 2) * nh
    offc(k) = (2k - 3) * nh
    A = zeros(complex(TP), 2 * N * nh, 2 * N * nh)
    rhs = zeros(complex(TP), 2 * N * nh, size(remote, 2))
    for k in 1:N
        r = radii[k]
        k_in = TP(ks[k])
        k_out = k < N ? TP(ks[k + 1]) : TP(k₀)
        rows(i) = (2 * (k - 1) * nh + 2i - 1):(2 * (k - 1) * nh + 2i)
        # the two families that are carried to O_k
        II = k > 1 ? _translation_matrix(TensND.IrregularToIrregular(), centers[k - 1], radii[k - 1], centers[k], r, nmax) : nothing
        RR = k < N ? _translation_matrix(TensND.RegularToRegular(), centers[k + 1], radii[k + 1], centers[k], r, nmax) : nothing
        # state⁺ − J·state⁻ = 0 on each harmonic about O_k
        for n in 0:nmax, m in (-n):n
            i = _hindex(n, m)
            J = _cond_interface_T(n, layer_interface(s, k), k_in, r)
            A[rows(i), offb(k) + i] .-= J * _regular_state(n, r, k_in)
            A[rows(i), offc(k + 1) + i] .+= _irregular_state(n, r, k_out)
            _carried!(A, rows(i), offc(k), -(J * _irregular_state(n, r, k_in)), II, i:i)
            _carried!(A, rows(i), offb(k + 1), _regular_state(n, r, k_out), RR, i:i)
            k == N && (rhs[rows(i), :] .-= _regular_state(n, r, k_out) * (_regular_value(n, m, r) .* transpose(view(remote, i, :))))
        end
    end
    # The degree 0 stays in: the constants of the layers are fixed by the
    # continuity of the temperature, and their sources vanish with the net flux.
    sol = A \ rhs
    sizes(value, r) = [value(n, m, r) for n in 0:nmax for m in (-n):n]
    block(off) = view(sol, (off + 1):(off + nh), :)
    return (;
        regular = ntuple(k -> _as(remote, block(offb(k)) ./ sizes(_regular_value, radii[k])), Val(N)),
        irregular = ntuple(k -> _as(remote, block(offc(k + 1)) ./ sizes(_irregular_value, radii[k])), Val(N)),
    )
end

# The contribution to the rows of one harmonic of a family carried from another
# center by the matrix M, whose rows `cols` are the coefficients of that
# harmonic (none at the two ends of the stack).
_carried!(A, rows, off, state, ::Nothing, cols) = A
function _carried!(A, rows, off, state, M::AbstractMatrix, cols)
    A[rows, (off + 1):(off + size(M, 2))] .+= state * view(M, cols, :)
    return A
end

# A vector for one loading, a matrix for several.
_as(::AbstractVector, X) = vec(X)
_as(::AbstractMatrix, X) = Matrix(X)

# The regular coefficients of the three unit gradients, and the reading of a
# dipole: Σ_m g_1m y_1^m(x) = G·x and Σ_m d_1m Y_1^m(x) = D·x/‖x‖³, both taken
# at the three unit vectors.
function _dipole_maps(::Type{T}) where {T}
    e = (SVector{3, T}(1, 0, 0), SVector{3, T}(0, 1, 0), SVector{3, T}(0, 0, 1))
    y = [TensND.regular_solid_harmonics(e[i], 1)[1, m] for i in 1:3, m in -1:1]
    Y = [TensND.irregular_solid_harmonics(e[i], 1)[1, m] for i in 1:3, m in -1:1]
    return inv(y), Y
end

"""
    excentered_dipole(s::ExcenteredSphere, k₀; nmax) -> SMatrix{3,3}

The tensor ``\\boldsymbol{D}`` such that, under the remote gradient ``\\underline{G}``, the
field of the matrix decays as ``r_N^3\\,(\\boldsymbol{D}\\cdot\\underline{G})\\cdot\\underline{x}/\\|\\underline{x}\\|^3``
about the outer center.
"""
function excentered_dipole(s::ExcenteredSphere{T, N}, k₀; nmax::Int) where {T, N}
    ks = ntuple(k -> _iso_scalar(layer_modulus(s, k)), Val(N))
    TP = promote_type(T, typeof(k₀), typeof.(ks)..., interfaces_eltype(s.interfaces))
    G, Y = _dipole_maps(TP)
    remote = zeros(complex(TP), _hcount(nmax), 3)
    remote[_hindex(1, -1):_hindex(1, 1), :] .= G
    d = last(excentered_conduction_solve(s, k₀, remote; nmax).irregular)
    return SMatrix{3, 3, TP}(real.(Y * d[_hindex(1, -1):_hindex(1, 1), :])) / TP(last(s.radii))^3
end

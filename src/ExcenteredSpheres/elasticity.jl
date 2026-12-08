# =============================================================================
#  elasticity.jl — elasticity of nested spheres of different centers.
#
#  The construction is that of `conductivity.jl`, a harmonic function giving way
#  to the three solutions of the Lamé equation of TensND per harmonic, regular
#  u⁽ʲ⁾_nm and decaying U⁽ⁱ⁾_nm. In layer k, of shear modulus μ_k and Poisson
#  ratio ν_k,
#
#      u_k = Σ b⁽ᵏ⁾ʲ_nm u⁽ʲ⁾_nm(x − O_k) + Σ c⁽ᵏ⁾ⁱ_nm U⁽ⁱ⁾_nm(x − O_{k−1}) ,
#
#  and the matrix is the layer N + 1 about O_N, its regular part being the remote
#  strain E·x. The degree 0 holds one regular solution, the dilatation u⁽³⁾_00,
#  and one decaying one, the center of dilatation U⁽¹⁾_00.
#
#  On the sphere k the displacement and the traction of each solution about O_k
#  are combinations of the three vector surface harmonics of its degree and
#  order: the six-component state of `LayeredSpheres/harmonic_transfer.jl`
#  (`_lame_state`), which the interface relates from one side to the other by
#  the jump of its model (`_lame_interface_T`: perfect, spring, membrane). The
#  two families that are not centered at O_k are carried there by
#  `lame_solution_translation`: the coefficient is a + 4(1 − ν) b, ν being the
#  Poisson ratio of the layer the family lives in. A solution of the third
#  family brings in solutions of the first one two degrees above, so that the
#  regular-to-regular expansion, finite, is cut at `nmax` as well.
#
#  SCALING, that of the multipole expansion (`Assemblies/mem_elasticity.jl`):
#  every unknown is a displacement on the sphere its family is centered on,
#  divided by N_nm = √((n−m)!(n+m)!),
#
#      b̂⁽ʲ⁾_nm = b⁽ʲ⁾_nm r^{n−2+j} / N_nm ,      ĉ⁽ⁱ⁾_nm = c⁽ⁱ⁾_nm N_nm / r^{n+3−i} .
#
#  WHAT A SCHEME READS.  The stress polarization of the particle, σ − ℂ₀:ε
#  averaged over its volume, is carried by the dipoles of the decaying series of
#  the matrix, the center of dilatation and the five solutions of the third
#  family at the degree 2 (`_mem_dipole_polarization`). The average strain,
#  interface openings included, is the moment of the displacement on the matrix
#  side of the outer sphere, where the decaying solutions of the degrees 0 and 2
#  alone have one; it is integrated by a quadrature exact for them.
# =============================================================================

# The scaled states on the sphere of radius r, per unit scaled coefficient
# there, of the regular and of the decaying solutions of degree n ≥ 1 (6 × 3
# each), and of the degree 0 (2 × 1 each: the dilatation, the center of
# dilatation).
function _scaled_states(n::Int, r, μ, ν)
    reg = _lame_state(n, r, μ, ν) .* transpose([r^(2 - n - j) for j in 1:3])
    irr = _lame_state(-(n + 1), r, μ, ν) .* transpose([r^(n + 3 - i) for i in 1:3])
    return reg, irr
end
function _scaled_states0(r, μ, ν)
    S = _lame_state0(r, μ, ν)
    return S[:, 1:1] ./ r, S[:, 2:2] .* r^2
end

# Size of a solution on the sphere of radius r, per unit coefficient: the
# factor of the scaling above.
_lame_size(::TensND.RegularToRegular, j::Int, n::Int, m::Int, r::T) where {T} =
    r^(n - 2 + j) / TensND.solid_harmonic_norm(TensND.primal_type(T), n, m)
_lame_size(::TensND.IrregularToIrregular, i::Int, n::Int, m::Int, r::T) where {T} =
    TensND.solid_harmonic_norm(TensND.primal_type(T), n, m) / r^(n + 3 - i)

# The families of a kind at a degree, and the degrees a source reaches.
_lame_families(::TensND.RegularToRegular, n::Int) = _mem_received(n)
_lame_families(::TensND.IrregularToIrregular, n::Int) = _mem_sent(n)
_lame_targets(::TensND.RegularToRegular, n′::Int, i::Int, j::Int, nmax::Int) = 0:min(nmax, n′ + i - j)
_lame_targets(::TensND.IrregularToIrregular, n′::Int, i::Int, j::Int, nmax::Int) = max(0, n′ - i + j):nmax

# Matrix that takes the scaled coefficients of the solutions about the center
# `from`, on the sphere of radius `r_from`, to those of the solutions about the
# center `to`, on the sphere of radius `r_to`, in a solid of Poisson ratio ν.
function _lame_translation_matrix(
        kind::TensND.SolidHarmonicTranslation, from::SVector{3, T}, r_from::T, to::SVector{3, T}, r_to::T, ν::T, nmax::Int
    ) where {T}
    R = to - from
    h = TensND.regular_solid_harmonics(R, nmax + 2)
    M = zeros(complex(T), _mem_eblock(nmax), _mem_eblock(nmax))
    for n′ in 0:nmax, m′ in (-n′):n′, i in _lame_families(kind, n′), j in 1:i
        for n in _lame_targets(kind, n′, i, j, nmax), m in (-n):n
            j in _lame_families(kind, n) || continue
            a, b = TensND.lame_solution_translation(kind, i, j, n′, n, m′, m, h, R)
            M[_mem_eindex(j, n, m), _mem_eindex(i, n′, m′)] = (a + 4 * (1 - ν) * b) *
                (_lame_size(kind, j, n, m, r_to) / _lame_size(kind, i, n′, m′, r_from))
        end
    end
    return M
end

# The rows of the harmonic (n, m) among the conditions of one interface: two at
# the degree 0, six per harmonic above; and its columns in a block of unknowns.
_erows(n::Int, m::Int) = n == 0 ? (1:2) : (2 + 6 * (_hindex(n, m) - 2)) .+ (1:6)
_ecols(n::Int, m::Int) = n == 0 ? (1:1) : _mem_eindex(1, n, m):_mem_eindex(3, n, m)

"""
    excentered_elasticity_solve(s::ExcenteredSphere, C₀, remote; nmax) -> (; regular, irregular)

Scaled coefficients of the displacement in every layer, for the remote field of
scaled coefficients `remote` on the regular solutions of the Lamé equation
about the outer center (a vector or a matrix of columns over the solutions of
the degrees `0:nmax`: the dilatation first, then the three solutions of each
harmonic, in the order of the harmonics of [`excentered_conduction_solve`](@ref)).

`regular[k]` holds the coefficients of layer `k` on the regular solutions about
the center `k`, `irregular[k]` those of layer `k + 1` on the decaying solutions
about the same center, each scaled on the sphere `k`: times
``r_k^{n-2+j}/N_{nm}`` for the regular solution ``j`` and ``N_{nm}/r_k^{n+3-i}``
for the decaying solution ``i``, ``N_{nm} = \\sqrt{(n-m)!\\,(n+m)!}``.
"""
function excentered_elasticity_solve(
        s::ExcenteredSphere{T, N}, C₀::TensND.TensISO{4, 3}, remote::AbstractVecOrMat; nmax::Int
    ) where {T, N}
    κμ = ntuple(k -> TensND.k_mu(layer_modulus(s, k)), Val(N))
    κ₀, μ₀ = TensND.k_mu(C₀)
    TP = promote_type(
        T, typeof(κ₀), typeof(μ₀), ntuple(k -> typeof(κμ[k][1]), N)..., ntuple(k -> typeof(κμ[k][2]), N)...,
        interfaces_eltype(s.interfaces), real(eltype(remote))
    )
    ne = _mem_eblock(nmax)
    size(remote, 1) == ne || throw(
        DimensionMismatch("excentered_elasticity_solve: the remote field has $(size(remote, 1)) coefficients, the degrees 0:$(nmax) have $(ne)")
    )
    radii = TP.(s.radii)
    centers = map(c -> SVector{3, TP}(c), s.centers)
    κ(k) = k ≤ N ? TP(κμ[k][1]) : TP(κ₀)
    μ(k) = k ≤ N ? TP(κμ[k][2]) : TP(μ₀)
    ν(k) = TP(_lame_poisson(κ(k), μ(k)))
    # unknowns: b⁽¹⁾, then (c⁽ᵏ⁾, b⁽ᵏ⁾) for k = 2:N, then c⁽ᴺ⁺¹⁾, the decaying part of the matrix
    offb(k) = (2k - 2) * ne
    offc(k) = (2k - 3) * ne
    A = zeros(complex(TP), 2 * N * ne, 2 * N * ne)
    rhs = zeros(complex(TP), 2 * N * ne, size(remote, 2))
    for k in 1:N
        r = radii[k]
        intf = layer_interface(s, k)
        II = k > 1 ? _lame_translation_matrix(TensND.IrregularToIrregular(), centers[k - 1], radii[k - 1], centers[k], r, ν(k), nmax) : nothing
        RR = k < N ? _lame_translation_matrix(TensND.RegularToRegular(), centers[k + 1], radii[k + 1], centers[k], r, ν(k + 1), nmax) : nothing
        for n in 0:nmax
            # state⁺ − J·state⁻ = 0 on each harmonic about O_k
            J, (reg_in, irr_in), (reg_out, irr_out) = _interface_states(n, intf, r, κ(k), μ(k), ν(k), μ(k + 1), ν(k + 1), TP)
            for m in (-n):n
                rows = 2 * (k - 1) * ne .+ _erows(n, m)
                cols = _ecols(n, m)
                A[rows, offb(k) .+ cols] .-= J * reg_in
                A[rows, offc(k + 1) .+ cols] .+= irr_out
                _carried!(A, rows, offc(k), -(J * irr_in), II, cols)
                _carried!(A, rows, offb(k + 1), reg_out, RR, cols)
                k == N && (rhs[rows, :] .-= reg_out * view(remote, cols, :))
            end
        end
    end
    sol = A \ rhs
    block(off) = _as(remote, view(sol, (off + 1):(off + ne), :))
    return (; regular = ntuple(k -> block(offb(k)), Val(N)), irregular = ntuple(k -> block(offc(k + 1)), Val(N)))
end

# The jump of an interface at the degree n and the scaled states of its two
# sides: the six components above the degree 0, the radial pair at the degree 0.
function _interface_states(n::Int, intf, r, κ_in, μ_in, ν_in, μ_out, ν_out, ::Type{T}) where {T}
    n == 0 && return (_bulk_interface_T(intf, κ_in, μ_in, r), _scaled_states0(r, μ_in, ν_in), _scaled_states0(r, μ_out, ν_out))
    return (_lame_interface_T(n, intf, r, T), _scaled_states(n, r, μ_in, ν_in), _scaled_states(n, r, μ_out, ν_out))
end

# The six unit strains of the Kelvin-Mandel basis as scaled regular
# coefficients about the outer center.
function _remote_strains(r::T, ν₀::T, nmax::Int) where {T}
    return _mem_remote_strain!(zeros(complex(T), _mem_eblock(nmax), 6), 0, r, ν₀)
end

# Moment ∮ sym(u ⊗ n) dS on the sphere of radius r, in Kelvin-Mandel components,
# of the decaying solutions of the degrees 0 and 2 of a solid of Poisson ratio
# ν₀, per unit scaled coefficient: a matrix over the solutions of the degrees
# 0:2. The integrand is a polynomial of degree 4 at most on the sphere, for
# which the product of a 4-point Gauss rule and of 8 equal steps is exact.
function _strain_moments(r::T, ν₀::T) where {T}
    P = TensND.primal_type(T)
    xg, wg = QuadGK.gauss(P, 4)
    nφ = 8
    M = zeros(complex(T), 6, _mem_eblock(2))
    h = sqrt(T(2))
    for (c, w) in zip(xg, wg), q in 0:(nφ - 1)
        φ = 2 * T(π) * q / nφ
        ν = SVector{3, T}(sqrt(1 - c^2) * cos(φ), sqrt(1 - c^2) * sin(φ), c)
        Y = TensND.irregular_solid_harmonics(r * ν, 3)
        dS = r^2 * w * 2 * T(π) / nφ
        for n in (0, 2), m in (-n):n, i in _mem_sent(n)
            u = TensND.irregular_lame_solution(i, n, m, r * ν, ν₀, Y) / _lame_size(TensND.IrregularToIrregular(), i, n, m, r)
            e = (u * transpose(ν) + ν * transpose(u)) / 2
            M[:, _mem_eindex(i, n, m)] .+= dS .* SVector(e[1, 1], e[2, 2], e[3, 3], h * e[2, 3], h * e[1, 3], h * e[1, 2])
        end
    end
    return M
end

"""
    excentered_strain_and_polarization(s::ExcenteredSphere, C₀; nmax) -> (A, N)

Kelvin-Mandel matrices of the average strain of the whole particle and of its
average polarization ``\\boldsymbol{\\sigma} - \\mathbb{C}_0:\\boldsymbol{\\varepsilon}``,
per unit remote strain: the strain concentration tensor, the openings of the
interfaces included, and the stiffness contribution tensor.
"""
function excentered_strain_and_polarization(s::ExcenteredSphere{T, N}, C₀::TensND.TensISO{4, 3}; nmax::Int) where {T, N}
    nmax ≥ 2 || throw(ArgumentError("excentered sphere in elasticity: the uniform strain is of degree 2, got nmax = $(nmax)"))
    κμ = ntuple(k -> TensND.k_mu(layer_modulus(s, k)), Val(N))
    κ₀, μ₀ = TensND.k_mu(C₀)
    TP = promote_type(
        T, typeof(κ₀), typeof(μ₀), ntuple(k -> typeof(κμ[k][1]), N)..., ntuple(k -> typeof(κμ[k][2]), N)...,
        interfaces_eltype(s.interfaces)
    )
    r = TP(last(s.radii))
    ν₀ = TP(_lame_poisson(κ₀, μ₀))
    ĉ = last(excentered_elasticity_solve(s, C₀, _remote_strains(r, ν₀, nmax); nmax).irregular)
    V = 4 * TP(π) * r^3 / 3
    low = 1:_mem_eblock(2)
    A = I + real.(_strain_moments(r, ν₀) * view(ĉ, low, :)) ./ V
    Nc = _mem_dipole_polarization(view(ĉ, low, :), r, TP(μ₀), ν₀) ./ V
    return A, Nc
end

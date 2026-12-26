################################################################################
#  Copyright 2022, Tom Van Acker (BASF), Jose Antonio de la O Serna (UANL)     #
################################################################################
# TaylorFourierTransform.jl                                                    #
# A Julia package for Taylor-Fourier Transform.                                #
# See http://github.com/timmyfaraday/TaylorFourierTransform.jl                 #
################################################################################

"""
    TaylorFourierTransform.sample_ospline(D::Int, K::Int, N::Int)

Function to obtain samples of the up-to-Dth-degree derivatives of the Kth-degree
o-spline.

The o-spline is sampled at `u = (j - M) / N, ∀ j ∈ {0,..,(K+1)N-1}`, where 
`M = ⌊(K+1)N/2⌋`, so that `u = 0` is always a sample, see [`center`](@ref). 

Input:
- `D::Int`  | maximum degree of the derivative [-], D ≤ K
- `K::Int`  | degree of the o-spline [-]
- `N::Int`  | number of samples of the fundamental cycle [-]

Output:
- `Φ::Matrix{Float64}`  | samples of the up-to-Dth-degree derivatives of the 
                        | Kth-degree o-spline, one column for each degree
"""
function sample_ospline(D::Int, K::Int, N::Int)
    0 <= D <= K || throw(ArgumentError("the degree of the derivative D = $D is not in 0:K, with K = $K the degree of the o-spline"))
    N >= 1      || throw(ArgumentError("the number of samples per fundamental cycle N = $N is not positive"))

    # define the knots range `rK`, which excludes zero
    rK  = [-K:-1; 1:K]
    # sample index of the center of the o-spline
    M   = center(K, N)

    # initialize the Φ-matrix
    Φ   = Matrix{Float64}(undef, (K + 1) * N, D + 1)

    # fill the Φ-matrix, one piece of the o-spline at a time
    for nc in 0:K
        # knots of this piece, whose polynomial is ∏ₖ (1 - u/k)
        k   = rK[(nc + 1):(nc + K)]
        # derivatives of the polynomial of this piece
        ψ   = _POL.fromroots(_POL.Polynomial, float.(k)) / prod(-float.(k))
        dψ  = [_POL.derivative(ψ, nd) for nd in 1:D]
        for j in (nc * N):((nc + 1) * N - 1)
            u = (j - M) / N
            # NB: the product form is more accurate than the expanded polynomial
            Φ[j + 1, 1] = prod(1 - u / nk for nk in k; init = 1.0)
            for nd in 1:D
                Φ[j + 1, nd + 1] = dψ[nd](u)
            end
        end
    end

    # return the samples of the o-spline and its derivatives: Φ
    return Φ 
end

"""
    TaylorFourierTransform.center(K::Int, N::Int)

Function to obtain the zero-based index `M = ⌊(K+1)N/2⌋` of the sample at the 
center of the Kth-degree o-spline, i.e., at `u = 0`.
"""
center(K::Int, N::Int) = ((K + 1) * N) ÷ 2

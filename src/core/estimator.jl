################################################################################
#  Copyright 2022, Tom Van Acker (BASF), Jose Antonio de la O Serna (UANL)     #
################################################################################
# TaylorFourierTransform.jl                                                    #
# A Julia package for Taylor-Fourier Transform.                                #
# See http://github.com/timmyfaraday/TaylorFourierTransform.jl                 #
################################################################################

"""
    TaylorFourierTransform.harmonic_estimator(prob::AbstractDTFTProblem, H::Int)
    TaylorFourierTransform.harmonic_estimator(prob::AbstractDTFTProblem, H::Int, Φ::Matrix{<:Real})

Function to obtain the up-to-Dth-degree derivative of the Hth-harmonic dynamic 
phasor, by convolution of the signal with the bandpass filter of that harmonic.

The signal is taken to be zero outside the discrete time, see [`interior`](@ref).

Input:
- `prob::AbstractDTFTProblem`   | DTFT problem struct
- `H::Int`                      | harmonic number [-]
- `Φ::Matrix{<:Real}`           | samples of the o-spline and its derivatives,
                                | default=`sample_ospline(prob.D, prob.K, prob.N)`

Output:
- `X::Matrix{<:Complex}`        | up-to-Dth-degree derivative of the 
                                | Hth-harmonic dynamic phasor
"""
harmonic_estimator(prob::AbstractDTFTProblem, H::Int) =
    harmonic_estimator(prob, H, sample_ospline(prob.D, prob.K, prob.N))

function harmonic_estimator(prob::AbstractDTFTProblem, H::Int, Φ::Matrix{<:Real})
    # sample index of the center of the o-spline
    M   = center(prob.K, prob.N)

    # modulation of the o-spline to the Hth harmonic. Its phase is zero at the 
    # center of the o-spline, for every o-spline degree K and number of samples N 
    E   = [cispi(2 * mod(H * (j - M), prob.N) / prob.N) for j in 0:(size(Φ, 1) - 1)]

    # range of the convolution which aligns the center of the filter and the 
    # signal, comparable to the keyword 'same' of the MATLAB conv-function 
    rC  = (M + 1):(M + length(prob.s))
    
    # return the up-to-Dth-degree derivative of the H-th harmonic dynamic phasor
    return reduce(hcat, [_DSP.conv(prob.s, Φ[:, nd + 1] .* E .* (prob.F^nd / prob.N))[rC] 
                            for nd in 0:prob.D])
end

"""
    TaylorFourierTransform.fast_estimator(prob::AbstractDTFTProblem)

Function to obtain the Fast Taylor Fourier transform FTFT: at every sample, the 
signal is weighted by the o-spline, folded onto one fundamental cycle, and passed
through the fast Fourier transform, which gives all harmonics at once.

The result equals that of [`harmonic_estimator`](@ref), including the samples at
both ends of the signal.

Input:
- `prob::AbstractDTFTProblem`       | DTFT problem struct

Output:
- `X::Dict{Int,Matrix{<:Complex}}`  | dictionary containing the up-to-Dth-degree 
                                    | derivative of the dynamic phasors for the
                                    | set of harmonics
"""
function fast_estimator(prob::AbstractDTFTProblem)
    s, h, D, K, N = prob.s, prob.h, prob.D, prob.K, prob.N

    # samples of the up-to-Dth-degree derivative of the Kth-degree o-spline `Φ`,
    # scaled to the derivatives with respect to time
    Φ   = sample_ospline(D, K, N) .* (prob.F .^ (0:D))' ./ N
    # sample index of the center of the o-spline
    M   = center(K, N)

    # initialize the folded signal `W`, its fft-plan and the dynamic phasors `X`
    W   = zeros(complex(float(eltype(s))), N, D + 1)
    P   = _FFTW.plan_fft!(W, 1)
    X   = Dict(nh => similar(W, length(s), D + 1) for nh in h)

    for ns in eachindex(s)
        # fold the Hadamard product of the o-spline and the signal, the sample 
        # `ns` itself is the first of the cycle
        fill!(W, 0)
        rJ  = max(0, ns + M - length(s)):min(size(Φ, 1) - 1, ns + M - 1)
        for nd in axes(Φ, 2), j in rJ
            W[mod(M - j, N) + 1, nd] += Φ[j + 1, nd] * s[ns + M - j]
        end
        # perform the fft and store the requested harmonics
        P * W
        for nh in h
            X[nh][ns, :] .= @view W[nh + 1, :]
        end
    end

    return X
end

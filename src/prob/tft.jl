################################################################################
#  Copyright 2022, Tom Van Acker (BASF), Jose Antonio de la O Serna (UANL)     #
################################################################################
# TaylorFourierTransform.jl                                                    #
# A Julia package for Taylor-Fourier Transform.                                #
# See http://github.com/timmyfaraday/TaylorFourierTransform.jl                 #
################################################################################

"""
    TaylorFourierTransform.tft(prob::AbstractDTFTProblem)

Function to obtain the Taylor-Fourier transform, one harmonic at a time. It is the
faster of both functions for a few harmonics or a long signal.

Input:
- `prob::AbstractDTFTProblem`   | DTFT problem struct

Output:
- `sol::AbstractDTFTSolution`   | DTFT solution struct
"""
function tft(prob::AbstractDTFTProblem)
    # the samples of the o-spline are shared by all harmonics
    Φ = sample_ospline(prob.D, prob.K, prob.N)

    return DTFTSolution(Dict(nh => harmonic_estimator(prob, nh, Φ) for nh in prob.h), prob)
end

"""
    TaylorFourierTransform.tft(s::AbstractVector{<:Number}, t::AbstractVector{<:Real}, D::Int, F::Real, K::Int)

Without harmonic numbers `h`, all harmonics up to the Nyquist frequency are 
considered.

Input:
- `s::AbstractVector{<:Number}`     | discrete signal [?]
- `t::AbstractVector{<:Real}`       | discrete time [s]
- `D::Int`                          | maximum degree of the derivatives [-]
- `F::Real`                         | fundamental frequency [Hz]
- `K::Int`                          | degree of the o-spline [-]

Output:
- `sol::DTFTSolution`               | DTFT solution struct
"""
tft(s::AbstractVector{<:Number}, t::AbstractVector{<:Real}, D::Int, F::Real, K::Int) =
    tft(build_problem(s, t, D, F, K))

"""
    TaylorFourierTransform.tft(s::AbstractVector{<:Number}, t::AbstractVector{<:Real}, h::AbstractVector{<:Integer}, D::Int, F::Real, K::Int)

Input:
- `s::AbstractVector{<:Number}`     | discrete signal [?]
- `t::AbstractVector{<:Real}`       | discrete time [s]
- `h::AbstractVector{<:Integer}`    | harmonic numbers [-]
- `D::Int`                          | maximum degree of the derivatives [-]
- `F::Real`                         | fundamental frequency [Hz]
- `K::Int`                          | degree of the o-spline [-]

Output:
- `sol::DTFTSolution`               | DTFT solution struct
"""
tft(s::AbstractVector{<:Number}, t::AbstractVector{<:Real}, h::AbstractVector{<:Integer}, D::Int, F::Real, K::Int) =
    tft(build_problem(s, t, h, D, F, K))

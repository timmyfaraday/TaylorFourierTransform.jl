################################################################################
#  Copyright 2022, Tom Van Acker (BASF), Jose Antonio de la O Serna (UANL)     #
################################################################################
# TaylorFourierTransform.jl                                                    #
# A Julia package for Taylor-Fourier Transform.                                #
# See http://github.com/timmyfaraday/TaylorFourierTransform.jl                 #
################################################################################

"""
    TaylorFourierTransform.ftft(prob::AbstractDTFTProblem)

Function to obtain the fast Taylor-Fourier transform, all harmonics at once for 
each sample. Its result equals that of [`tft`](@ref).

Input:
- `prob::AbstractDTFTProblem`   | DTFT problem struct

Output:
- `sol::AbstractDTFTSolution`   | DTFT solution struct
"""
ftft(prob::AbstractDTFTProblem) = DTFTSolution(fast_estimator(prob), prob)

"""
    TaylorFourierTransform.ftft(s::AbstractVector{<:Number}, t::AbstractVector{<:Real}, D::Int, F::Real, K::Int)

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
ftft(s::AbstractVector{<:Number}, t::AbstractVector{<:Real}, D::Int, F::Real, K::Int) =
    ftft(build_problem(s, t, D, F, K))

"""
    TaylorFourierTransform.ftft(s::AbstractVector{<:Number}, t::AbstractVector{<:Real}, h::AbstractVector{<:Integer}, D::Int, F::Real, K::Int)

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
ftft(s::AbstractVector{<:Number}, t::AbstractVector{<:Real}, h::AbstractVector{<:Integer}, D::Int, F::Real, K::Int) =
    ftft(build_problem(s, t, h, D, F, K))

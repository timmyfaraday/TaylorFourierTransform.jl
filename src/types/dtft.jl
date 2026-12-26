################################################################################
#  Copyright 2022, Tom Van Acker (BASF), Jose Antonio de la O Serna (UANL)     #
################################################################################
# TaylorFourierTransform.jl                                                    #
# A Julia package for Taylor-Fourier Transform.                                #
# See http://github.com/timmyfaraday/TaylorFourierTransform.jl                 #
################################################################################

# abstract problem types
"""
    TaylorFourierTransform.AbstractDTFTProblem
    
Base for types which define discrete taylor-fourier transform problems.
"""
abstract type AbstractDTFTProblem end

# problem types
"""
    TaylorFourierTransform.DTFTProblem

Defines a discrete taylor-fourier transform problem.

Fields:
- `s::Vector{<:Number}`         | discrete signal [?]
- `t::StepRangeLen{<:Real}`     | discrete time [s]
- `h::Vector{Int}`              | harmonic numbers [-]
- `D::Int`                      | degree of the highest derivative [-]
- `F::Real`                     | fundamental frequency [Hz]
- `K::Int`                      | o-spline degree [-]
- `N::Int`                      | number of samples per fundamental cycle [-]
"""
struct DTFTProblem{S<:Number, T<:StepRangeLen{<:Real}, R<:Real} <: AbstractDTFTProblem
    """discrete signal"""
    s::Vector{S}
    """discrete time"""
    t::T
    """harmonic numbers"""
    h::Vector{Int}
    """degree of the highest derivative"""
    D::Int
    """fundamental frequency"""
    F::R
    """o-spline degree"""
    K::Int
    """number of samples per fundamental cycle"""
    N::Int
end

# problem builder
"""
    TaylorFourierTransform.build_problem(s, t, D, F, K)
    TaylorFourierTransform.build_problem(s, t, h, D, F, K)

Function to build a [`DTFTProblem`](@ref TaylorFourierTransform.DTFTProblem), 
which throws an `ArgumentError` if its input is inconsistent:
- the discrete signal and time have the same length,
- the discrete time is increasing and equidistant,
- a fundamental cycle counts an integer number of samples `N`, 
- the degree of the highest derivative does not exceed that of the o-spline, and
- the harmonic numbers are in `{0,..,N/2}`, i.e., up to the Nyquist frequency.

Without harmonic numbers `h`, all harmonics up to the Nyquist frequency are 
considered: `{0,..,⌊N/2⌋}`. 
"""
function build_problem(s, t, D, F, K)
    N = samples_per_cycle(s, t, F)

    return build_problem(s, t, 0:(N ÷ 2), D, F, K)
end
function build_problem(s, t, h, D, F, K)
    N = samples_per_cycle(s, t, F)

    0 <= D <= K || throw(ArgumentError("the degree of the highest derivative D = $D is not in 0:K, with K = $K the degree of the o-spline"))
    all(nh -> 0 <= nh <= N / 2, h) || throw(ArgumentError("the harmonic numbers are not all in 0:$(N ÷ 2), i.e., up to the Nyquist frequency for N = $N samples per fundamental cycle"))

    # reduce the discrete time to a range `rT`
    rT  = range(float(first(t)), float(last(t)), length=length(t))

    return DTFTProblem(collect(s), rT, collect(Int, h), D, F, K, N)
end

"""
    TaylorFourierTransform.samples_per_cycle(s, t, F)

Function to obtain the number of samples in a fundamental cycle `N`, after 
checking the discrete signal and time.
"""
function samples_per_cycle(s, t, F)
    length(s) == length(t)  || throw(ArgumentError("the lengths of the discrete signal, $(length(s)), and time, $(length(t)), are inconsistent"))
    length(t) >= 2          || throw(ArgumentError("the discrete time has less than two samples"))
    F > 0                   || throw(ArgumentError("the fundamental frequency F = $F is not positive"))

    # NB: the tolerance includes the rounding of the discrete time, which is not
    # negligible compared to the time step for, e.g., a unix time 
    Δt  = (last(t) - first(t)) / (length(t) - 1)
    tol = 1e-3 * Δt + 2 * eps(float(max(abs(first(t)), abs(last(t)))))
    Δt > 0 && all(abs(t[ni + 1] - t[ni] - Δt) <= tol for ni in firstindex(t):(lastindex(t) - 1)) || 
        throw(ArgumentError("the discrete time is not increasing and equidistant"))

    N   = round(Int, 1 / (F * Δt))
    N >= 2 && isapprox(N * F * Δt, 1; rtol = 1e-6) || 
        throw(ArgumentError("a fundamental cycle counts $(1 / (F * Δt)) samples, rather than an integer number of at least two: resample the signal or change the fundamental frequency"))

    return N
end
    
# solution types
"""
    TaylorFourierTransform.AbstractDTFTSolution

Base for types which define discrete taylor-fourier transform solutions.
"""
abstract type AbstractDTFTSolution end

"""
    TaylorFourierTransform.DTFTSolution

Defines a discrete taylor-fourier transform solution.

Fields:
- `X::Dict{Int,<:Matrix{<:Complex}}`    | dictionary of dynamic phasors ξₕ⁽ᴰ⁾(t)
- `prob::AbstractDTFTProblem`           | DTFT problem struct
"""
struct DTFTSolution{M<:Matrix{<:Complex}, P<:AbstractDTFTProblem} <: AbstractDTFTSolution 
    """dictionary of dynamic phasors ξₕ⁽ᴰ⁾"""
    X::Dict{Int,M}
    """DTFT problem struct"""
    prob::P
end

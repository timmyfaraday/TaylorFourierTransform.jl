# TaylorFourierTransform.jl

## Overview

TaylorFourierTransform.jl is a Julia package for Taylor-Fourier Transform.

## Installation

The latest stable release of TaylorFourierTransform.jl can be installed using the Julia package 
manager:

```
] add TaylorFourierTransform
```

In order to test whether the package works, run:
```
] test TaylorFourierTransform
```

## Usage

```julia
using TaylorFourierTransform

t   = 0.0:0.0001:1.0                                    # discrete time [s]
s   = (10.0 .- t) .* cos.(2 * pi * 50.0 .* t .+ 0.5)    # discrete signal

# harmonics 1 to 5, up to the 2nd derivative, at 50 Hz with a 9th-degree o-spline
sol = tft(s, t, 1:5, 2, 50.0, 9)

rI  = interior(sol)                 # samples not affected by the ends of the signal
amplitude(sol, 0, 1)[rI]            # amplitude of the fundamental, 10 - t
amplitude(sol, 1, 1)[rI]            # its first derivative, -1
frequency(sol, 1)[rI]               # frequency of the fundamental, 50 Hz
```

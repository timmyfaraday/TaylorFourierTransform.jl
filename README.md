# TaylorFourierTransform.jl

<a href="https://github.com/timmyfaraday/TaylorFourierTransform.jl/actions?query=workflow%3ACI"><img src="https://github.com/timmyfaraday/TaylorFourierTransform.jl/workflows/CI/badge.svg"></img></a>
<a href="https://codecov.io/gh/timmyfaraday/TaylorFourierTransform.jl"><img src="https://img.shields.io/codecov/c/github/timmyfaraday/TaylorFourierTransform.jl?logo=Codecov"></img></a>
<a href="https://timmyfaraday.github.io/TaylorFourierTransform.jl/"><img src="https://github.com/timmyfaraday/TaylorFourierTransform.jl/workflows/Documentation/badge.svg"></img></a>

[![Active Development](https://img.shields.io/badge/Maintenance%20Level-Actively%20Developed-brightgreen.svg)](https://github.com/timmyfaraday/TaylorFourierTransform.jl)

## Overview

TaylorFourierTransform.jl is a Julia package for Taylor-Fourier transform. Similar to the Fourier transform, a Taylor-Fourier transform enables decomposing a time-variant function into its corresponding temporal frequency components. However, contrary to the Fourier transform, the Taylor-Fourier transform does not require the input signal to be periodic, rather approximates its aperiodicity through a Taylor polynomial. Consequently, the resulting frequency components are called dynamic phasors, rather than, as for the Fourier transform, simply phasors.

## Installation

The latest stable release of TaylorFourierTransform.jl can be installed using the Julia package 
manager:

```julia
(v1.10) pkg> add TaylorFourierTransform
```
This package supports Julia v1.10 and later.

In order to test whether the package works, run:
```julia
(v1.10) pkg> test TaylorFourierTransform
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

## Examples

The numerical illustrations and case studies of the papers written as part of the package development can be found in the `examples`-folder. They run on the current version.

## Contributing

Changes reach `main` through a pull request that the package owner, Tom Van Acker ([@timmyfaraday](https://github.com/timmyfaraday)), reviews. The template asks for a summary, the changes, any breaking changes and how they were validated.

## Acknowledgements

The primary developers are:
- Tom Van Acker - Elia Transmission Belgium and KU Leuven ([@timmyfaraday](https://github.com/timmyfaraday)), and 
- Jose Antonio de la O Serna - UANL ([@jadlos](https://github.com/jadlos)).

## License

This code is provided under a BSD license.


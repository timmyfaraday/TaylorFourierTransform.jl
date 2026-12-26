################################################################################
# TaylorFourierTransform.jl                                                    #
# A Julia package for Taylor-Fourier Transform.                                #
# See http://github.com/timmyfaraday/TaylorFourierTransform.jl                 #
################################################################################
# Helpers shared by the example scripts.                                       #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - init                                                                #
################################################################################

ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")     # figures go to a file, not to a window

using TaylorFourierTransform
using Plots, Printf, Statistics

# TABLES AND FIGURES ###########################################################
"the file `name` in the folder `output` beside the script in the folder `dir`"
output_file(dir, name) = joinpath(mkpath(joinpath(dir, "output")), name)

"write the `rows` under the `header` to the comma-separated file `name`, see `output_file`"
function write_csv(dir, name, header, rows)
    open(output_file(dir, name), "w") do io
        println(io, join(header, ","))
        foreach(row -> println(io, join(row, ",")), rows)
    end
    return nothing
end

"the columns of the comma-separated file `name` in the folder `data` beside the script, by the symbols of its header"
function read_csv(dir, name)
    lines   = readlines(joinpath(dir, "data", name))
    values  = reduce(vcat, permutedims(parse.(Float64, split(line, ","))) for line in lines[2:end])
    return (; (Symbol(key) => values[:, nc] for (nc, key) in enumerate(split(lines[1], ",")))...)
end

"write the figure `plt` to the file `name`, see `output_file`"
write_figure(dir, name, plt) = (savefig(plt, output_file(dir, name)); nothing)

"the style every figure shares, that of the papers: a white ground, thin black lines and a light grid"
PAPER = (fontfamily = "Computer Modern", framestyle = :box, grid = true, gridalpha = 0.15, linewidth = 1.2,
         markersize = 3.5, markerstrokewidth = 0.8, titlefontsize = 10, guidefontsize = 10, tickfontsize = 8,
         legendfontsize = 8, foreground_color_legend = nothing, background_color_legend = :white)

"the ticks of a logarithmic axis at the powers of ten `exponents`"
decades(exponents) = (10.0 .^ exponents, ["\$10^{$n}\$" for n in exponents])

# DYNAMIC PHASORS ##############################################################
"""
    positive_sequence(sols, D, H)

The positive-sequence component of the `D`th derivative of the `H`th-harmonic 
dynamic phasor, given the solutions `sols` of the phases a, b and c.
"""
function positive_sequence(sols, D, H)
    a = cispi(2 / 3)
    return (phasor(sols[1], D, H) .+ a .* phasor(sols[2], D, H) .+ a^2 .* phasor(sols[3], D, H)) ./ 3
end

"whether the o-spline of odd degree is used at time `t`: in the first half of every fundamental cycle"
uses_odd(t, F) = iseven(floor(Int, 2 * F * t + 1e-6))

"""
    combine(odd, even, t, F)

The combination of an estimate by an o-spline of odd and of even degree at the times
`t`: the odd degree in the first half of every fundamental cycle, the even degree in 
the second half. The knots of both are half a cycle apart, and so are the ripples
which an abrupt event in the signal causes.
"""
combine(odd, even, t, F) = [uses_odd(t[n], F) ? odd[n] : even[n] for n in eachindex(t, odd, even)]

# RECORDS ######################################################################
"""
    extend_record(x, t, tx, F; tsw, harmonics, decay) -> Vector

The signal `x`, known at the times `t`, over the longer range of times `tx` with the 
same time step, for an O-spline that spans more than the known part. The signal has 
an event, e.g., a transformer switched in, at the time `tsw`:
- before the known part, it is the steady state from before the event: the 
  `harmonics` fitted to the known samples before `tsw`, 0 for a constant, and
- after the known part, it is the same steady state, plus the deviation from it in 
  the last known fundamental cycle, repeated and multiplied by `decay` every cycle.
The known samples are kept. The result is an assumption outside of them.
"""
function extend_record(x, t, tx, F; tsw, harmonics, decay)
    basis(τ) = reduce(hcat, [h == 0 ? ones(length(τ)) : [cospi.(2 * h * F .* τ) sinpi.(2 * h * F .* τ)] for h in harmonics])
    N       = round(Int, 1 / (F * step(tx)))        # samples per fundamental cycle
    first_  = findfirst(>=(first(t) - step(tx) / 2), tx)
    known   = first_:(first_ + length(t) - 1)
    before  = findall(<(tsw), t)

    steady  = basis(tx) * (basis(t[before]) \ x[before])
    y       = copy(steady)
    y[known] .= x
    for n in (last(known) + 1):length(y)
        y[n] = steady[n] + decay * (y[n - N] - steady[n - N])
    end
    return y
end

"the decay per fundamental cycle of the signals `xs` over their last two cycles of `N` samples, by least squares"
cycle_decay(xs, N) = sum(sum(x[(end - N + 1):end] .* x[(end - 2N + 1):(end - N)]) for x in xs) / 
                     sum(sum(abs2, x[(end - 2N + 1):(end - N)]) for x in xs)

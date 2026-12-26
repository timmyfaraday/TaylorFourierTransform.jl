################################################################################
# TaylorFourierTransform.jl                                                    #
# A Julia package for Taylor-Fourier Transform.                                #
# See http://github.com/timmyfaraday/TaylorFourierTransform.jl                 #
################################################################################
# Assessment of Harmonic Network Impedance based on Transient Harmonic Signals #
# measured at an Industrial Power System, § II-B: Transient invasive           #
# application.                                                                 #
#                                                                              #
# The method of the paper, with its settings, on a simulated inrush for which  #
# the network impedance is known:                                              #
# 1. the dynamic phasors of the voltage and current of every phase, by an odd  #
#    (K = 9) and an even (K = 10) O-spline,                                    #
# 2. their positive-sequence component, eqs. (12) and (13), and                #
# 3. the impedance, eq. (11), by the odd and even O-spline in turn, half a     #
#    fundamental cycle each, over a time frame.                                #
#                                                                              #
# This is not a figure of the paper: the measured record is lost, see          #
# measured_transformer_inrush.jl. The results go to output/:                   #
# - fig_simulated_signals.pdf, the voltages and currents, cf. Fig. 2,          #
# - fig_simulated_derivatives.pdf, the seventh harmonic current in phase a, cf.#
#   Fig. 3,                                                                    #
# - fig_simulated_impedance.pdf and .csv, the impedance against its true value,#
#   cf. Fig. 6, by the first derivative, eq. (11), and by the zeroth, and      #
# - tab_records.csv, the same for a record that starts at 0 s, only            #
#   65 ms before the transformer is switched in. The O-spline then reaches     #
#   beyond the start of the record, where the transform takes the voltage to be#
#   zero, see `interior`. And the same for the part from 0.05 to 0.11 s only,  #
#   extended as the measured record is in measured_transformer_inrush.jl, which#
#   gives the error of that workaround.                                        #
#                                                                              #
# Results:                                                                     #
# - The mean impedance by the first derivative is within 3 % of the true value #
#   at the fundamental and, at the median, within 4 % at the harmonics 2 to 29.#
#   The largest deviation, 18 %, is close to the resonance.                    #
# - The zeroth derivative fails at the fundamental, where the voltage phasor is#
#   mostly the source voltage. The derivative removes that constant. At the    #
#   harmonics, where the source has no voltage, both are alike.                #
# - The part from 0.05 to 0.11 s, extended, is as good as the full record: 3 %   #
#   at the fundamental and, at the median, 3 % at the harmonics, 21 % at most. #
#   The simulated signals have no noise, so this is the error of the extension #
#   only, and not that of the measured impedances.                             #
# - If the record starts at 0 s, the deviation is 38 % at the fundamental and, #
#   at the median, 9 % at the harmonics. The time axis of the paper starts at  #
#   0 s as well. Whether its record holds samples before that is not known.    #
#                                                                              #
# The simulated system, per phase, with a solidly earthed star point:          #
# - a 35 kV source behind R = 0.095 Ω and L = 3 mH, i.e., 1.3 GVA, with a shunt#
#   capacitance that puts a parallel resonance at the 31st harmonic, and       #
# - a transformer with a winding resistance of 0.25 Ω and a magnetizing        #
#   current of 2 A up to its knee at 1.15 pu flux, above which its inductance  #
#   is 15.6 mH. It is switched in at 65 ms with a remanent flux of 0.3, -0.6   #
#   and 0.3 pu.                                                                #
# These are round values, not those of the industrial network of the paper.    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - init                                                                #
################################################################################

include("../common.jl")

# SETTINGS OF THE PAPER ########################################################
const F             = 50.0              # fundamental frequency [Hz]
const H             = 1:29              # harmonic numbers [-]
const D             = 1                 # degree of the highest derivative [-]
const Kodd, Keven   = 9, 10             # degrees of the O-splines [-]
const FRAME         = (0.05, 0.08)      # time frame of the impedance [s]

# SIMULATED INRUSH #############################################################
const ω     = 2 * pi * F
const Û     = 35e3 * sqrt(2 / 3)                                    # source voltage, peak [V]
const Rn, Ln, Cn = 0.095, 0.94 / ω, 1 / ((31 * ω)^2 * 0.94 / ω)     # network [Ω, H, F]
const Rt, Ls     = 0.25, 4.9 / ω                                    # transformer [Ω, H]
const ΛN, KNEE, IM  = Û / ω, 1.15, 2.0                              # nominal flux [Wb], knee [pu], magnetizing current [A]
const TSW   = 0.065                                                 # switching time [s]

"the true network impedance at harmonic `h` [Ω]"
network_impedance(h) = 1 / (1 / (Rn + im * h * ω * Ln) + im * h * ω * Cn)

"the magnetizing current [A] at the flux `λ` [Wb]"
magnetizing_current(λ) = IM * λ / ΛN + sign(λ) * max(abs(λ) - KNEE * ΛN, 0.0) / Ls

"""
    simulate_phase(t, θ, λr; substeps = 8) -> u, i

The voltage and current at the transformer at the times `t`, for a source with the
phase angle `θ` and a remanent flux `λr`, by the fourth-order Runge-Kutta method. 
The simulation starts in the steady state of the unloaded network.
"""
function simulate_phase(t, θ, λr; substeps = 8)
    Δt  = step(t) / substeps
    # states: the current through the network, its voltage and the flux
    function f(τ, (iL, uC, λ), on)
        iT = on ? magnetizing_current(λ) : 0.0
        return ((Û * cos(ω * τ + θ) - Rn * iL - uC) / Ln, (iL - iT) / Cn, on ? uC - Rt * iT : 0.0)
    end
    Uc  = Û * cis(θ) / (1 + (Rn + im * ω * Ln) * im * ω * Cn)
    x   = (real(im * ω * Cn * Uc * cis(ω * first(t))), real(Uc * cis(ω * first(t))), λr)
    u, i = similar(t, Float64), similar(t, Float64)
    for (n, tn) in enumerate(t)
        on = tn >= TSW - 1e-9
        u[n], i[n] = x[2], on ? magnetizing_current(x[3]) : 0.0
        for m in 0:(substeps - 1)
            τ   = tn + m * Δt
            k1  = f(τ, x, on)
            k2  = f(τ + Δt / 2, x .+ Δt / 2 .* k1, on)
            k3  = f(τ + Δt / 2, x .+ Δt / 2 .* k2, on)
            k4  = f(τ + Δt, x .+ Δt .* k3, on)
            x   = x .+ Δt / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
        end
    end
    return u, i
end

time    = (-8000:16000) .* 25e-6            # 40 kHz, from 200 ms before to 400 ms after 0 s
phases  = [simulate_phase(time, θ, λr * ΛN) for (θ, λr) in ((0.0, 0.3), (-2pi / 3, -0.6), (2pi / 3, 0.3))]
u, i    = first.(phases), last.(phases)

# METHOD OF THE PAPER ##########################################################
"""
    estimate(u, i, t, d) -> Vector

The amplitude of the network impedance over the time frame, a vector for every 
harmonic, by the `d`th derivative of the positive-sequence voltage and current. 
"""
function estimate(u, i, t, d)
    frame   = findall(τ -> FRAME[1] - 1e-9 <= τ <= FRAME[2] + 1e-9, t)
    Z       = map((Kodd, Keven)) do K
        U = [tft(x, t, H, D, F, K) for x in u]
        I = [tft(x, t, H, D, F, K) for x in i]
        [abs.(positive_sequence(U, d, h)[frame] ./ positive_sequence(I, d, h)[frame]) for h in H]
    end
    return [combine(Z[1][nh], Z[2][nh], t[frame], F) for nh in eachindex(H)]
end

Ztrue   = abs.(network_impedance.(H))
Z0, Z1  = estimate(u, i, time, 0), estimate(u, i, time, 1)
start   = findall(>=(-1e-9), time)          # the record that starts at 0 s
Zstart  = estimate([x[start] for x in u], [x[start] for x in i], time[start], 1)
# the part from 0.05 to 0.11 s, extended as in measured_transformer_inrush.jl
part    = findall(τ -> 0.05 - 1e-9 <= τ <= 0.11 + 1e-9, time)
decay   = cycle_decay([x[part] for x in i], 800)
Zext    = estimate([extend_record(x[part], time[part], time, F; tsw = TSW, harmonics = [1, 5, 7], decay) for x in u],
                   [extend_record(x[part], time[part], time, F; tsw = TSW, harmonics = [0], decay) for x in i], time, 1)

# TABLES AND FIGURES ###########################################################
spread(z) = (mean(z), quantile(z, 0.9), quantile(z, 0.1))
names_(x) = ("$(x)_mean_ohm", "$(x)_q90_ohm", "$(x)_q10_ohm")
write_csv(@__DIR__, "fig_simulated_impedance.csv", ("harmonic", "true_ohm", names_("first")..., names_("zeroth")...),
          [(H[n], Ztrue[n], spread(Z1[n])..., spread(Z0[n])...) for n in eachindex(H)])
write_csv(@__DIR__, "tab_records.csv", ("harmonic", "true_ohm", names_("full")..., names_("from_0s")..., names_("extended")...),
          [(H[n], Ztrue[n], spread(Z1[n])..., spread(Zstart[n])..., spread(Zext[n])...) for n in eachindex(H)])

println("impedance [Ω], mean (10 % to 90 % quantile) over the time frame $FRAME s")
println("  h      true   first derivative             zeroth derivative            first derivative, record from 0 s   first derivative, extended record")
cell(z) = ((m, q9, q1) = spread(z); @sprintf("%8.2f (%7.2f to %7.2f)", m, q1, q9))
foreach(n -> @printf(" %2d  %8.2f  %s  %s  %s  %s\n", H[n], Ztrue[n], cell(Z1[n]), cell(Z0[n]), cell(Zstart[n]), cell(Zext[n])), eachindex(H))
for (label, z) in (("first derivative", Z1), ("zeroth derivative", Z0), ("first derivative, record from 0 s", Zstart), ("first derivative, extended record", Zext))
    ε = 100 .* abs.(mean.(z) ./ Ztrue .- 1)
    @printf("deviation of the mean from the true impedance, %s: h = 1 %.1f %%, h = 2 to 29 median %.1f %%, largest %.1f %%\n", 
            label, ε[1], median(ε[2:end]), maximum(ε[2:end]))
end

styles  = [:solid :dashdot :dash]
shown   = findall(τ -> 0.05 <= τ <= 0.11, time)
panels  = map(((u ./ 1e3, "u(t) [kV]", "(a) phase voltages"), (i, "i(t) [A]", "(b) phase currents"))) do (x, ylabel, title)
    plot(time[shown], reduce(hcat, x)[shown, :]; PAPER..., color = :black, linestyle = styles, label = ["a" "b" "c"], xlabel = "t [s]", ylabel, title)
end
write_figure(@__DIR__, "fig_simulated_signals.pdf", plot(panels..., layout = (1, 2), size = (900, 320), margin = 5Plots.mm))

shown   = findall(τ -> 0.0 <= τ <= 0.1, time)
odd, even = tft(i[1], time, [7], D, F, Kodd), tft(i[1], time, [7], D, F, Keven)
panels  = map(((0, raw"$|I_7^{(0)}(t)|$ [A]", "(a) zeroth derivative"), (1, raw"$|I_7^{(1)}(t)|$ [A/s]", "(b) first derivative"))) do (d, ylabel, title)
    # eq. (6)
    x, y = 2 .* abs.(phasor(odd, d, 7)[shown]), 2 .* abs.(phasor(even, d, 7)[shown])
    plt = plot(time[shown], combine(x, y, time[shown], F); PAPER..., color = :black, linewidth = 2.5, label = "combination", xlabel = "t [s]", ylabel, title)
    plot!(plt, time[shown], [x y], color = :gray, linestyle = [:solid :dashdot], label = ["odd (K = $Kodd)" "even (K = $Keven)"], legend = :topleft)
end
write_figure(@__DIR__, "fig_simulated_derivatives.pdf", plot(panels..., layout = (2, 1), size = (600, 560)))

rh  = 1:0.02:30
fig = plot(rh, abs.(network_impedance.(rh)); PAPER..., color = :black, linewidth = 2, label = "true", yscale = :log10, yticks = decades(0:3), 
           ylims = (0.5, 1e3), xticks = 0:5:30, xlabel = "harmonic number h [-]", ylabel = "|Z| [Ω]", legend = :bottomright, size = (800, 340), margin = 4Plots.mm)
scatter!(fig, H, mean.(Z1), color = :white, markerstrokecolor = :black, label = "first derivative (mean)")
plot!(fig, H, quantile.(Z1, 0.9), color = :black, linestyle = :dashdot, label = "first derivative (90q.)")
plot!(fig, H, quantile.(Z1, 0.1), color = :black, linestyle = :dash, label = "first derivative (10q.)")
scatter!(fig, H, mean.(Z0), markershape = :xcross, color = :gray, label = "zeroth derivative (mean)")
write_figure(@__DIR__, "fig_simulated_impedance.pdf", fig)

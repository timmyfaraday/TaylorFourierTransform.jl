################################################################################
# TaylorFourierTransform.jl                                                    #
# A Julia package for Taylor-Fourier Transform.                                #
# See http://github.com/timmyfaraday/TaylorFourierTransform.jl                 #
################################################################################
# Assessment of Harmonic Network Impedance based on Transient Harmonic Signals #
# measured at an Industrial Power System, § III: Case study.                   #
#                                                                              #
# The harmonic impedance of a 35 kV network follows from the voltages and      #
# currents measured during the inrush of a 25 MVA transformer, as the ratio of #
# the first derivatives of their positive-sequence dynamic phasors, eq. (11).  #
#                                                                              #
# Workaround for the measured record: the record of one second is lost, only   #
# the part from 0.05 to 0.11 s that Fig. 2 shows is left, in data/. The        #
# O-splines of the paper, K = 9 and K = 10, span 0.20 and 0.22 s. The script   #
# therefore extends the 60 ms to a record from -0.1 to 0.3 s, see              #
# `extend_record` in examples/common.jl:                                       #
# - before 0.05 s, the steady state from before the switching at 65 ms: for    #
#   the voltages the fundamental and the usual background harmonics 5 and 7,   #
#   fitted to the 15 ms that are left, for the currents their offset, i.e., no #
#   current, and                                                               #
# - after 0.11 s, that steady state plus the deviation from it in the last     #
#   cycle, repeated with the decay between the last two cycles of the          #
#   currents, 0.97.                                                            #
# Every sample from 0.05 to 0.11 s is measured, every other one is an          #
# assumption.                                                                  #
#                                                                              #
# The script                                                                   #
# - draws Figs. 2 to 6 from the data of the paper to fig_2.pdf up to           #
#   fig_6.pdf,                                                                 #
# - recomputes the entry of the seventh harmonic in Fig. 6 from the impedance  #
#   over time of Fig. 5, in tab_time_frame.csv, and                            #
# - applies the method with K = 9 and K = 10 to the extended record, in        #
#   fig_3_extended.pdf, fig_5_extended.pdf, and fig_6_extended.pdf and .csv.   #
#   The csv also has the method on the 60 ms alone, with the O-spline of the   #
#   highest degree that fits, K = 2, at 0.08 s, which needs no assumption.     #
# Figs. 2c and 4 are over the whole second and are not recomputed.             #
#                                                                              #
# Results of the extended record:                                              #
# - Up to the 11th harmonic, the impedance is within 8 % of the paper at the   #
#   median, and within 24 % at most.                                           #
# - From the 12th harmonic on it is not reliable: the current is below 1 % of  #
#   the fundamental, and the paper takes the harmonics 16 to 29 from time      #
#   frames after 0.11 s, which are lost. These harmonics are taken from (0.05, #
#   0.08) s.                                                                   #
# - The impedance of the harmonics 5 and 7 depends on the background harmonics #
#   in the steady state: without them it is 4.9 and 8.6 instead of 5.3 and 7.7 #
#   Ω. The decay hardly matters: at most 0.02 Ω up to the 11th harmonic        #
#   without it.                                                                #
# - The same extension of a simulated record, for which the true impedance is  #
#   known, is in simulated_transformer_inrush.jl.                              #
#                                                                              #
# Differences from the paper:                                                  #
# - The time frame of the harmonics 1 to 11, 13 and 14 is (0.05, 0.08) s in    #
#   the data of Fig. 6, against the printed (0.05, 0.07) s. The former is the  #
#   one used: it gives the values of the seventh harmonic to every digit. For  #
#   the 15th harmonic the data have (0.090, 0.095) s, against (0.09, 0.10) s.  #
# - The current of the eleventh harmonic is 1.05 % of the fundamental, so the  #
#   currents are below 1 % from the twelfth harmonic on, not the eleventh.     #
# - The data of Fig. 3 match the fifth harmonic of the current in phase a, not #
#   the seventh of the caption, see tab_fig_3.csv: the zeroth derivative       #
#   deviates by 7 and 12 % (K = 9 and 10) for the fifth, against 69 % for the  #
#   seventh. fig_3_extended.pdf shows both. This cannot be settled without the #
#   record.                                                                    #
################################################################################
# Authors: Tom Van Acker, Hakan Ergun, Jose Antonio de la O Serna              #
################################################################################
# Changelog:                                                                   #
# v0.2.0 - init                                                                #
################################################################################

include("../common.jl")

const F = 50.0              # fundamental frequency [Hz]
const H = 1:29              # harmonic numbers [-]

# FIGURES 2 TO 5, FROM THE DATA OF THE PAPER ###################################
voltages, currents = read_csv(@__DIR__, "voltages.csv"), read_csv(@__DIR__, "currents.csv")
periodogram        = read_csv(@__DIR__, "periodogram.csv")

styles  = [:solid :dashdot :dash]
fig_2a  = plot(voltages.time, [voltages.Va voltages.Vb voltages.Vc] ./ 1e3; PAPER..., color = :black, linestyle = styles,
               label = ["a" "b" "c"], xlabel = "t [s]", ylabel = "u(t) [kV]", title = "(a) phase voltages")
fig_2b  = plot(currents.time, [currents.Ia currents.Ib currents.Ic]; PAPER..., color = :black, linestyle = styles,
               label = ["a" "b" "c"], xlabel = "t [s]", ylabel = "i(t) [A]", title = "(b) phase currents")
fig_2c  = plot(periodogram.freq, periodogram.power; PAPER..., color = :black, linewidth = 0.6, label = nothing, yscale = :log10,
               ylims = (1e-8, 1), yticks = decades(-8:2:0), xlabel = "harmonic [-]", ylabel = "relative amplitude [-]",
               title = "(c) periodogram of current in phase b")
write_figure(@__DIR__, "fig_2.pdf", plot(fig_2a, fig_2b, fig_2c, layout = (1, 3), size = (1200, 320), margin = 6Plots.mm))

fig_3 = map((("zeroth_derivative.csv", raw"$|I_7^{(0)}(t)|$ [A]", "(a) zeroth derivative"),
             ("first_derivative.csv", raw"$|I_7^{(1)}(t)|$ [A/s]", "(b) first derivative"))) do (file, ylabel, title)
    d = read_csv(@__DIR__, file)
    plt = plot(d.time, d.agg; PAPER..., color = :black, linewidth = 2.5, label = "combination", xlims = (0, 0.1), xlabel = "t [s]", ylabel, title)
    plot!(plt, d.time, [d.odd d.even], color = :gray, linestyle = [:solid :dashdot], label = ["odd (K = 9)" "even (K = 10)"], legend = :topleft)
end
write_figure(@__DIR__, "fig_3.pdf", plot(fig_3..., layout = (2, 1), size = (600, 560)))

amplitudes = read_csv(@__DIR__, "max_amplitude.csv")
fig_4 = plot(amplitudes.H, amplitudes.A; PAPER..., color = :black, label = "measured", yscale = :log10, ylims = (5e-4, 1.5),
             yticks = decades(-3:0), xlabel = "h [-]", ylabel = "average relative amplitude [-]", size = (600, 300), margin = 3Plots.mm)
hline!(fig_4, [0.01], color = :black, linestyle = :dash, label = "limit of [4]")
write_figure(@__DIR__, "fig_4.pdf", fig_4)
println("harmonic currents below 1 % of the fundamental: from harmonic ", Int(amplitudes.H[findfirst(<(0.01), amplitudes.A)]), " on")

impedance = read_csv(@__DIR__, "impedance.csv")
fig_5 = plot(impedance.t, impedance.Z; PAPER..., color = :black, label = nothing, xlims = (0.05, 0.07), ylims = (6, 9),
             xlabel = "t [s]", ylabel = raw"$|Z_{7,1}(t)|$ [Ω]", size = (600, 300), margin = 3Plots.mm)
write_figure(@__DIR__, "fig_5.pdf", fig_5)

# TIME FRAME OF THE SEVENTH HARMONIC IN FIGURE 6 ###############################
measured = read_csv(@__DIR__, "meas_impedance.csv")
rows = map((0.07, 0.08)) do t2
    Z = impedance.Z[0.05 - 1e-9 .<= impedance.t .<= t2 + 1e-9]
    ("0.05-$t2", mean(Z), quantile(Z, 0.9), quantile(Z, 0.1))
end
paper = ("paper", measured.mean[7], measured.uquant[7], measured.lquant[7])
write_csv(@__DIR__, "tab_time_frame.csv", ("time_frame_s", "mean_ohm", "quantile_90_ohm", "quantile_10_ohm"), (rows..., paper))
println("\nseventh harmonic impedance [Ω]     mean   90 %   10 %")
foreach(row -> @printf("  %-29s %7.3f %6.3f %6.3f\n", row...), (rows..., paper))

# FIGURE 6, FROM THE DATA OF THE PAPER #########################################
calculated  = read_csv(@__DIR__, "calc_impedance.csv")
function figure_6()
    plt = plot(calculated.H, calculated.Z; PAPER..., color = :black, linewidth = 2, label = "calculated", yscale = :log10, xlims = (0, 30),
               ylims = (0.5, 500), yticks = decades(0:2), xticks = 0:5:30, xlabel = "harmonic number h [-]", ylabel = "|Z| [Ω]", legend = :bottomright, 
               size = (800, 340), margin = 4Plots.mm)
    scatter!(plt, measured.H, measured.mean, color = :white, markerstrokecolor = :black, label = "measured (mean)")
    return plt
end
fig_6 = figure_6()
plot!(fig_6, measured.H, measured.uquant, color = :black, linestyle = :dashdot, label = "measured (90q.)")
plot!(fig_6, measured.H, measured.lquant, color = :black, linestyle = :dash, label = "measured (10q.)")
write_figure(@__DIR__, "fig_6.pdf", fig_6)

# EXTENDED RECORD ##############################################################
const D, Kodd, Keven = 1, 9, 10
const TSW   = 0.0648        # the last time before the switching transient [s]

time    = (-4000:12000) .* 25e-6
decay   = cycle_decay((currents.Ia, currents.Ib, currents.Ic), 800)
u       = [extend_record(x, voltages.time, time, F; tsw = TSW, harmonics = [1, 5, 7], decay) for x in (voltages.Va, voltages.Vb, voltages.Vc)]
i       = [extend_record(x, currents.time, time, F; tsw = TSW, harmonics = [0], decay) for x in (currents.Ia, currents.Ib, currents.Ic)]
@printf("\ndecay of the currents per cycle: %.3f\n", decay)

Uodd, Ueven = [[tft(x, time, H, D, F, K) for x in u] for K in (Kodd, Keven)]
Iodd, Ieven = [[tft(x, time, H, D, F, K) for x in i] for K in (Kodd, Keven)]

# FIGURE 3, WITH THE EXTENDED RECORD ###########################################
paper_3 = (read_csv(@__DIR__, "zeroth_derivative.csv"), read_csv(@__DIR__, "first_derivative.csv"))
shown   = findall(τ -> 0.03 <= τ <= 0.10, paper_3[1].time)
at      = [findfirst(>=(τ - 1e-9), time) for τ in paper_3[1].time]
curve(sols, np, d, h) = 2 .* abs.(phasor(sols[np], d, h)[at])       # eq. (6)
rms(x)  = sqrt(mean(abs2, x))

rows    = map(vec([(h, np) for np in 1:3, h in 5:7])) do (h, np)
    deviations = [rms((curve(sols, np, d, h) .- x)[shown]) / rms(x[shown]) 
                    for d in 0:1 for (sols, x) in ((Iodd, paper_3[d + 1].odd), (Ieven, paper_3[d + 1].even))]
    (h, "abc"[np], round.(deviations, digits = 3)...)
end
write_csv(@__DIR__, "tab_fig_3.csv", ("harmonic", "phase", "zeroth_odd", "zeroth_even", "first_odd", "first_even"), rows)
println("\nrms deviation from the data of Fig. 3, relative, 0.03 to 0.10 s\n  h phase  zeroth K = 9   K = 10  first K = 9   K = 10")
foreach(row -> @printf(" %2d   %s         %8.3f %8.3f     %8.3f %8.3f\n", row...), rows)

panels = map(((0, "|I(t)| [A]", "(a) zeroth derivative"), (1, "|dI(t)| [A/s]", "(b) first derivative"))) do (d, ylabel, title)
    plt = plot(paper_3[d + 1].time, paper_3[d + 1].agg; PAPER..., color = :black, linewidth = 2.5, label = "paper", xlims = (0, 0.1), 
               xlabel = "t [s]", ylabel, title, legend = :topleft)
    for (h, linestyle) in ((5, :solid), (7, :dash))
        plot!(plt, paper_3[1].time, combine(curve(Iodd, 1, d, h), curve(Ieven, 1, d, h), paper_3[1].time, F); 
              color = :gray, linestyle, label = "extended record, h = $h, phase a")
    end
    plt
end
write_figure(@__DIR__, "fig_3_extended.pdf", plot(panels..., layout = (2, 1), size = (600, 560)))

# FIGURES 5 AND 6, WITH THE EXTENDED RECORD ####################################
"the amplitude of the network impedance over the time frame `(t1, t2)`, eq. (11)"
function network_impedance(h, t1, t2)
    frame   = findall(τ -> t1 - 1e-9 <= τ <= t2 + 1e-9, time)
    Z(U, I) = abs.(positive_sequence(U, 1, h)[frame] ./ positive_sequence(I, 1, h)[frame])
    return time[frame], combine(Z(Uodd, Iodd), Z(Ueven, Ieven), time[frame], F)
end

fig_5_extended = plot(impedance.t, impedance.Z; PAPER..., color = :black, linewidth = 2, label = "paper", xlims = (0.05, 0.07), ylims = (6, 9),
                      xlabel = "t [s]", ylabel = raw"$|Z_{7,1}(t)|$ [Ω]", size = (600, 300), margin = 3Plots.mm)
plot!(fig_5_extended, network_impedance(7, 0.05, 0.08)...; color = :gray, label = "extended record")
write_figure(@__DIR__, "fig_5_extended.pdf", fig_5_extended)

# the time frame of the paper where it is measured
frames  = [measured.dt2[h] <= 0.11 ? (measured.dt1[h], measured.dt2[h]) : (0.05, 0.08) for h in H]
Zext    = [last(network_impedance(h, frames[h]...)) for h in H]

# the 60 ms alone: the O-spline is within them at this and the next sample only
U2      = [tft(x, voltages.time, H, D, F, 2) for x in (voltages.Va, voltages.Vb, voltages.Vc)]
I2      = [tft(x, currents.time, H, D, F, 2) for x in (currents.Ia, currents.Ib, currents.Ic)]
nc      = first(interior(first(U2)))
Z2      = [abs(positive_sequence(U2, 1, h)[nc] / positive_sequence(I2, 1, h)[nc]) for h in H]

Zcalc   = [calculated.Z[findfirst(≈(h), calculated.H)] for h in H]
table   = [(h, frames[h]..., Zcalc[h], measured.mean[h], mean(Zext[h]), quantile(Zext[h], 0.9), quantile(Zext[h], 0.1), Z2[h]) for h in H]
write_csv(@__DIR__, "fig_6_extended.csv", ("harmonic", "t1_s", "t2_s", "calculated_ohm", "paper_mean_ohm", "extended_mean_ohm", 
          "extended_q90_ohm", "extended_q10_ohm", "excerpt_K2_ohm"), table)

fig = figure_6()
scatter!(fig, H, mean.(Zext), markershape = :xcross, color = :black, label = "extended record (mean)")
plot!(fig, H, quantile.(Zext, 0.9), color = :gray, linestyle = :dashdot, label = "extended record (90q.)")
plot!(fig, H, quantile.(Zext, 0.1), color = :gray, linestyle = :dash, label = "extended record (10q.)")
write_figure(@__DIR__, "fig_6_extended.pdf", fig)

println("\nimpedance [Ω]                                 extended record, K = 9, 10    60 ms, K = 2")
println("  h  time frame [s]  calculated    paper       mean      90 %      10 %")
foreach(row -> @printf(" %2d  (%.3f, %.3f)  %9.2f %9.2f  %9.2f %9.2f %9.2f      %9.2f\n", row...), table)
for rh in (1:11, 12:29)
    deviation(z, z0) = 100 .* abs.(z[rh] ./ z0[rh] .- 1)
    println("deviation for h = $(first(rh)) to $(last(rh)), median and largest [%]")
    for (label, z, z0) in (("extended record from the paper", mean.(Zext), measured.mean), ("extended record from the calculated", mean.(Zext), Zcalc),
                           ("60 ms, K = 2, from the paper", Z2, measured.mean), ("paper from the calculated", measured.mean, Zcalc))
        @printf("  %-36s %5.0f %5.0f\n", label, median(deviation(z, z0)), maximum(deviation(z, z0)))
    end
end

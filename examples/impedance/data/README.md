# Data of the harmonic network impedance paper

The data the figures of the paper are drawn from, taken from its LaTeX sources.
The measured record of one second is lost, only the part of it that Fig. 2 shows is
left. `measured_transformer_inrush.jl` works around this by extending that part.

| File | Content | Figure |
|:-----|:--------|:-------|
| `voltages.csv`, `currents.csv` | measured phase voltages [V] and currents [A], 0.05 to 0.11 s at 40 kHz | 2a, 2b |
| `periodogram.csv` | periodogram of the current in phase b, over the harmonic | 2c |
| `zeroth_derivative.csv`, `first_derivative.csv` | amplitude of the seventh harmonic current in phase a and of its first derivative, by the odd (K = 9) and even (K = 10) O-spline and their combination `agg` | 3a, 3b |
| `max_amplitude.csv` | average amplitude of the positive-sequence harmonic currents, relative to the fundamental | 4 |
| `impedance.csv` | positive-sequence seventh-harmonic network impedance over time [Ω], up to 0.08 s | 5 |
| `calc_impedance.csv` | calculated positive-sequence network impedance [Ω], up to the 30th harmonic | 6 |
| `meas_impedance.csv` | measured network impedance [Ω]: the mean, 90 % (`uquant`) and 10 % quantile (`lquant`) over the time frame `dt1` to `dt2` | 6 |

`calc_impedance.csv` is cut at the 30th harmonic, the range of Fig. 6.

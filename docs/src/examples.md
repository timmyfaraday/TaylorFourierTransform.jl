# Examples

The folder `examples` of the repository holds one subfolder per paper. Each
subfolder holds the paper, its input data in `data/`, its own environment
(`Project.toml`) and self-contained scripts. The scripts share only
`examples/common.jl`.

Each script says in its header what it reproduces of the paper and how its results
differ. It prints its tables, draws its figures and writes both to `output/` in the
subfolder, which the repository holds: a table as `tab_*.csv`, a figure as 
`fig_*.pdf`, with the data it is drawn from in `data/` or in `fig_*.csv`. A name 
which ends in a number is that of the figure in the paper.

To run a script, instantiate the environment of its subfolder, which requires Julia 
v1.11 or later, e.g.,

```
julia --project=examples/impedance -e 'using Pkg; Pkg.instantiate()'
julia --project=examples/impedance examples/impedance/simulated_transformer_inrush.jl
```

## Harmonic network impedance (`impedance`)

T. Van Acker, H. Ergun and J. A. de la O Serna, *Assessment of Harmonic Network 
Impedance based on Transient Harmonic Signals measured at an Industrial Power System*.

| Section | Script | Content | Tables and figures |
|:--------|:-------|:--------|:-------------------|
| III | `measured_transformer_inrush.jl` | the figures from the data of the paper, and the method of the paper on the extended measured record | Figs. 2 to 6 |
| II-B | `simulated_transformer_inrush.jl` | the method of the paper on a simulated inrush, against the true network impedance | |

The measured record of one second is lost, only the 60 ms shown in Fig. 2 are left. 
The O-splines of the paper, of degree 9 and 10, span 200 and 220 ms. As a workaround,
the first script extends the 60 ms: by the steady state before the transformer is 
switched in, and by a decaying repetition of the last cycle after. The impedance is
then within 8 % of the paper at the median, up to the 11th harmonic. For higher 
harmonics it is not reliable. Figs. 2c and 4, over the whole second, are only drawn
from the data of the paper.

The second script gives the error of this workaround: for a simulated record, the
extended 60 ms are as accurate as the full record, 3 % at the median.

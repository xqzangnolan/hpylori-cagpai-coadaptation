# Reproduce Fig. 3 and Supplementary Fig. 7

These scripts redraw the manuscript's population-specific divergence curves
at the 30 block-representative H1 loci. They use the same precomputed
distance statistics and population colours.

| Manuscript figure | Plotting script | Output basename |
| --- | --- | --- |
| Fig. 3 | `2.FourPOP.py` | `Fig_NEW3_4POPs_landscape` |
| Supplementary Fig. 7 | `5.plot_all_populations_vertical_4col.py` | `Fig_NEW3_Vertical_Flow_4Col` |

Fig. 3 shows the four main populations (hspSWEurope, hspNEurope,
hspEurasia and hspEAsia). Supplementary Fig. 7 shows 17 populations and
subgroups in two pairs of columns.

## Requirements

Use Python 3 with NumPy, pandas, Matplotlib, SciPy and statsmodels.

```sh
python3 -m pip install numpy pandas matplotlib scipy statsmodels
```

## Inputs

Both scripts use the following files. The paths are relative to
`7.1FInal_figure1022/` in the original analysis folder.

| File | Contents |
| --- | --- |
| `../2.distance_statistics/Distance_component_arrays.npz` | Window-level statistics for the 30 H1 loci and 100 matched control sets, organized by population and pairwise cagF status. |
| `../7.Final_figures/data/Population_palette.csv` | The `group` and `color` columns used to assign population colours. |

For a standalone copy, put both scripts in one folder, place
`Distance_component_arrays.npz` next to them, and place the palette at
`data/Population_palette.csv` within that folder. The scripts recognize
this layout automatically.

## Draw the figures

Run from the folder containing the scripts.

```sh
python3 2.FourPOP.py --out_dir results/Fig3
python3 5.plot_all_populations_vertical_4col.py --out_dir results/SuppFig7
```

Each script writes PDF, PNG and SVG files and an `Execution_QC.json`
record. The Fig. 3 script also writes additional layouts. The two PDFs
that correspond to the manuscript figures are:

- `results/Fig3/Fig_NEW3_4POPs_landscape.pdf`
- `results/SuppFig7/Fig_NEW3_Vertical_Flow_4Col.pdf`

## Distance statistics

The total allele distance counts gaps as a distinct state. The
normalized nucleotide mismatch is the mean of per-pair mismatch
proportions across jointly callable A/C/G/T sites. The x-axis uses
5,000-SNP windows of genome-wide distance. The black control curve and
grey band show the pointwise mean and empirical 2.5th–97.5th percentiles,
respectively, across the 100 frequency-matched control curves.

To regenerate the shared NPZ in the original directory structure, first
run `../1.control_selection/1.run_control_selection.py`, then run
`../2.distance_statistics/2.run_distance_statistics.py`. These scripts
use `../analysis_common.py` and the original analysis inputs. See
`../0.inputs_and_control_selection/input_manifest.csv` for input
provenance. The distance statistics step takes the existing genome-wide
pairwise SNP distances as input.


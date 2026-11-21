# BactDating of the 25-isolate Okinawa lineage

This workflow dates the Okinawa lineage from precomputed ClonalFrameML
outputs and the sampling years in `oki25_sampling_dates.tsv`. It requires R
and BactDating. The original analysis script identifies BactDating 1.1.1.
The repository wrapper was tested with BactDating 1.1.4 using the same
25-isolate ClonalFrameML inputs and sampling years.

## Run

Keep the four ClonalFrameML output files together. The first argument is
their common path prefix, without a file suffix. BactDating 1.1.4 reads
`.labelled_tree.newick`, `.em.txt`, `.importation_status.txt`, and
`.position_cross_reference.txt` for this prefix. Supply those files from
the original 25-isolate ClonalFrameML run.

```bash
Rscript run_bactdating_cfml.R \
  /path/to/25OKI-clone-panaroo_core_alignment_CFML \
  oki25_sampling_dates.tsv \
  bactdating_output \
  23.01656 \
  FALSE
```

The fourth argument is the fixed clock rate in substitutions per genome
per year. The script runs 100,000 MCMC iterations with `updateMu = FALSE`.
The final argument sets `useRec`. The example uses `FALSE` to match the
original 25-isolate test call, which loaded the ClonalFrameML output and
omitted this option.

For another cohort, supply a tab-separated date table with `id` and `year`
headers. The script matches the dates to tree tips by ID. Use a fresh
output directory for each run to preserve previous results.

## Outputs

- `tip_dates.tsv` records the sample IDs and dates in tree-tip order.
- `BactDating_traces.pdf` shows the MCMC traces.
- `BactDating_tree_CI.pdf` and `BactDating_tree_CI.png` show the dated tree
  with credible intervals.

The MCMC run is stochastic. This workflow reproduces the dating and
plotting steps. Separate node-level HPD and ESS tables from the exploratory
script are outside this workflow.

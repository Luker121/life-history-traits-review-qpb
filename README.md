# Figure 2 selfing-transition simulations for our *Quantitative Plant Biology* review

This repository contains the minimal code used to generate the two example scenarios shown in Figure 2 of our *Quantitative Plant Biology* review manuscript.

## What is included

- `sim_selfing_transition_WF.slim` - forward simulations in SLiM with tree-sequence recording
- `plot_tmrca_review_figure2.py` - recapitation, mutation overlay, and TMRCA plotting
- `run_review_figure2.sh` - minimal shell script that runs the two manuscript scenarios and generates the plots
- `environment.yml` - example Conda environment

## Scenarios in Figure 2

The repository reproduces the two scenarios shown in the figure:

1. **Constant outcrossing-like regime**
   - selfing rate fixed at `s = 0.001`
   - no transition

2. **Recent selfing transition**
   - selfing rate `s = 0.001` for the early part of the simulation
   - selfing rate switches to `s = 0.95` for the final `20,000` generations before sampling

## Simulation settings

Unless explicitly overridden on the command line, the scripts use the following settings:

- Wright-Fisher model in SLiM
- Hermaphroditic individuals (no explicit sexes)
- Diploid population size: `N = 10,000`
- Sequence length: `1 Mb`
- Forward mutation rate during SLiM simulation: `0.0`
- Recombination rate: `r = 5 x 10^-8` per bp per generation
- Total simulation length: `60,000` generations
- Low selfing rate: `0.001`
- High selfing rate: `0.95`

## Post-processing settings

After the SLiM run, the tree sequences are processed as follows:

- recapitation with `pyslim` / `msprime`
- ancestral `Ne = 10,000`
- neutral mutations added at `mu = 1 x 10^-8` per bp per generation
- TMRCA computed along the genome using `tskit`
- one haploid sample is chosen from each of two distinct diploid individuals
- the TMRCA is plotted along the genome on a log-scaled y-axis

The dashed red line in the transition panel marks the transition time in generations before sampling.

## Important note on `OFFSET`

In the SLiM script, `OFFSET` denotes the **duration of recent high selfing before sampling**.

For example, with `TOTGEN = 60,000` and `OFFSET = 20,000`, high selfing begins at generation `40,001` and continues until the end of the simulation. In the manuscript, this is described as a transition occurring `20,000` generations before sampling.

## Quick start

### 1) Create the Conda environment

```bash
conda env create -f environment.yml
conda activate life-history-traits-review-qpb
```

### 2) Run the two manuscript scenarios

```bash
bash run_review_figure2.sh
```

This will generate two tree-sequence files and one PNG/PDF plot for each scenario.

## Expected output files

Tree sequences:

- `Self_off0_self0.001-0.95_r5e-08_N10000_rep1.trees`
- `Self_off20000_self0.001-0.95_r5e-08_N10000_rep1.trees`

Plots:

- `tmrca_self_0.001_0.95_off0_r5e-08_N10000.png`
- `tmrca_self_0.001_0.95_off0_r5e-08_N10000.pdf`
- `tmrca_self_0.001_0.95_off20000_r5e-08_N10000.png`
- `tmrca_self_0.001_0.95_off20000_r5e-08_N10000.pdf`

## Software used

This workflow relies on the following software packages:

- SLiM
- pyslim
- msprime
- tskit
- NumPy
- Matplotlib

## Citation

If you reuse this code or workflow, please cite the relevant software papers for SLiM, msprime, pyslim, and tskit, in addition to citing the review manuscript.

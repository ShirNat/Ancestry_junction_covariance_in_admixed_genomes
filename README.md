# Ancestry-junction covariance

Code and summary data for analyses of covariance among ancestry junctions in admixed populations.

This repository contains the simulation, extraction, and analysis workflows used to examine how covariance among ancestry junctions contributes to variation in junction number and how that contribution changes with population size and evolutionary time.

## Repository overview

The repository supports two levels of reproducibility:

1. **Figure reproduction:** Replicate-level summary data required to reproduce the analyses and figures are included directly in the repository. The large simulation outputs do not need to be regenerated to reproduce the paper figures.
2. **Full computational reproduction:** The SLiM models, simulation launchers, and extraction code used to generate the summary data are also provided.

```text
JuncCov_paper/
├── analysis/
│   ├── fig1_relative_covar.ipynb
│   ├── fig2_junction_var.ipynb
│   ├── fig3_net_covar.ipynb
│   ├── fig4_scaling_covar.ipynb
│   ├── fig1/
│   ├── fig2/
│   ├── fig3/
│   └── fig4/
├── extraction/
├── simulations/
│   ├── 250mb/
│   │   ├── Ne_140/
│   │   ├── Ne_1400/
│   │   └── Ne_14k/
│   └── 25mb/
│       ├── Ne_140/
│       └── Ne_1400/
├── environment.yml
└── README.md
```

Each figure directory under `analysis/` contains a `figures/` directory with the generated PNG and PDF files and a `summaries/` directory containing the data used by the analysis notebooks.

## Installation

Create the Conda environment from the repository root:

```bash
conda env create -f environment.yml
conda activate junccov
```

The environment includes Python 3.12, SLiM 5.2, tskit 0.6.4, NumPy, pandas, SciPy, matplotlib, seaborn, and IPython/Jupyter kernel support.

The analyses used for this repository were run with:

- Python 3.12.9
- SLiM 5.2
- tskit 0.6.4
- NumPy 2.5.3
- pandas 2.3.1
- SciPy 1.18.1
- matplotlib 3.11.2
- seaborn 0.13.2

## Reproducing the paper figures

The `analysis/` directory contains the four primary analysis notebooks. The included replicate-level summary data are sufficient to reproduce the analyses and figures without regenerating the large simulation intermediates.

Run the notebooks from the `analysis/` directory in the following order:

1. `fig1_relative_covar.ipynb`
2. `fig2_junction_var.ipynb`
3. `fig3_net_covar.ipynb`
4. `fig4_scaling_covar.ipynb`

Figures 3 and 4 use replicate-level variance results included with the Figure 2 analysis.

### Figure 1: Pairwise ancestry-junction covariance

`fig1_relative_covar.ipynb` analyzes covariance between ancestry junctions, including co-born and cross-generation junction pairs, covariance retention through time, and mean covariance.

Data and figures are stored in:

```text
analysis/fig1/summaries/
analysis/fig1/figures/
```

### Figure 2: Junction-count variance

`fig2_junction_var.ipynb` compares observed junction-count variance with the theoretical prediction and examines the corresponding marginal variance.

Data and figures are stored in:

```text
analysis/fig2/summaries/
analysis/fig2/figures/
```

### Figure 3: Variance decomposition

`fig3_net_covar.ipynb` decomposes junction-count variance into marginal variance and net covariance and evaluates covariance-adjusted theoretical predictions. This analysis uses the replicate-level variance data included with Figure 2.

Data and figures are stored in:

```text
analysis/fig3/summaries/
analysis/fig3/figures/
```

### Figure 4: Scaling of covariance

`fig4_scaling_covar.ipynb` examines the importance of covariance using relative covariance, absolute covariance, population-scaled covariance, population size, and scaled evolutionary time.

The main scaled-time analysis uses the 25 Mb simulations. A supplementary analysis applies the same framework to the 250 Mb simulations using the Figure 2 replicate-level variance data.

Data and figures are stored in:

```text
analysis/fig4/summaries/
analysis/fig4/figures/
```

## Full simulation and extraction workflow

### 250 Mb simulations

The 250 Mb simulations were performed for effective population sizes of 140, 1,400, and 14,000.

The workflow is:

```text
SLiM simulation
      |
      v
tree sequence
      |
      v
junction-history extraction
      |
      +----------------------+
      |                      |
      v                      v
co-born pair           cross-generation
extraction             pair extraction
      |                      |
      +----------+-----------+
                 |
                 v
         analysis summaries
```

The shared extraction implementations are located in `extraction/`.

### 25 Mb simulations

The 25 Mb simulations were performed for effective population sizes of 140 and 1,400 and extend farther in scaled evolutionary time for the Figure 4 analysis.

The workflow is:

```text
SLiM simulation
      |
      v
tree sequence
      |
      v
scaled-time variance extraction
      |
      v
analysis summaries
```

The population-specific `extract_scaled_time_variance.py` scripts are included with the corresponding simulations.

## Running the computational workflow

Each simulation directory contains portable Bash scripts (`.sh`) and example SLURM launchers (`.slurm`).

### Portable Bash scripts

The Bash scripts contain the scientific workflow and can be run directly after activating the Conda environment. The replicate number is supplied as the first argument.

For example:

```bash
cd simulations/250mb/Ne_140

./run_junction_simulation.sh 1
./run_extract_junction_history.sh 1
./run_extract_co_born_pairs.sh 1
./run_extract_cross_gen_pairs.sh 1
```

For the 25 Mb workflow:

```bash
cd simulations/25mb/Ne_140

./run_junction_simulation.sh 1
./run_scaled_time_variance.sh 1
```

### SLURM examples

The `.slurm` files provide example launchers for SLURM-based high-performance computing systems.

They retain the memory and wall-time allocations used for the original computations but omit institution-specific partitions, filesystem paths, modules, email addresses, and Conda configuration. Users should adapt these settings to their own computing environment.

The largest 250 Mb extraction stages require substantial computational resources.

## Large intermediate data

The raw tree sequences and full extracted intermediate datasets are not included in this GitHub repository because of their size.

The following directories are retained as placeholders for the full computational workflow:

```text
tree_outputs/
extracted_outputs/
logs/
```

The repository instead includes replicate-level summary datasets sufficient to reproduce the statistical analyses and all main and supplementary figures. These summaries retain the independent simulation replicates used to calculate the reported means, confidence intervals, covariance statistics, and other plotted quantities.

The simulation and extraction code is provided so that the larger intermediate datasets can be regenerated.

## Citation

Citation information will be added upon publication.

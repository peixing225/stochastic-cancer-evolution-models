# Stochastic Modelling of Mutation and Clonal Evolution

This project uses stochastic computational models to investigate mutation accumulation and competition between wild-type and mutant cell populations. It illustrates how random mutation, stochastic population dynamics and positive selection can produce divergent outcomes—including clonal extinction and fixation—that are relevant to cancer evolution.

**Python · NumPy · Matplotlib · Jupyter · stochastic simulation · evolutionary dynamics**

## Overview

Cell division, mutation, differentiation and clonal expansion are probabilistic processes. Deterministic averages describe broad trends, but they do not capture variation between evolutionary histories: an advantageous clone may expand, fluctuate for long periods or disappear while still rare.

Two complementary models are used here. A compound-Poisson process represents mutations accumulated during stochastic cell divisions. A constant-population Moran-style process represents competition between wild-type and positively selected mutant cells. Together, they provide an interpretable framework for exploring stochastic evolutionary dynamics relevant to cancer biology.

## Project objectives

- Simulate mutation accumulation across independent cell-division histories.
- Characterise the distribution and expected time dependence of mutation burden.
- Model competition between wild-type and mutant populations under positive selection.
- Estimate mutant-clone extinction, fixation and conditional fixation time.
- Connect quantitative simulation outputs to clonal evolution and tumour heterogeneity.

## Modelling framework

### Mutation accumulation model

The number of divisions over duration $T$ is modelled as $D \sim \mathrm{Poisson}(pT)$, where $p$ is the division rate. Each division contributes $M_i \sim \mathrm{Poisson}(u)$ mutations, producing total burden

$$Z = \sum_{i=1}^{D} M_i, \qquad E[Z] = pTu.$$

Repeated simulation captures stochasticity in both division number and mutations per division.

### Clonal selection model

The Moran-style model maintains a fixed population of $N$ cells. Each event couples differentiation/death with division. A mutant clone of size $X$ is removed with probability $X/N$ and supplies the dividing cell with probability

$$P(\text{mutant division}) = \frac{wX}{wX + (N-X)},$$

where $w>1$ is mutant relative fitness. The process continues for a fixed duration or until $X=0$ (extinction) or $X=N$ (fixation).

## Key results

All values below were regenerated with the repository seed (`2026`).

### Mutation count distribution

![Distribution of simulated mutation counts](figures/mutation_count_distribution.png)

Across 2,000 simulations with 2 divisions/day, 20 mutations/division and a 50-day duration, the mean burden was **1,992.37 mutations**, close to the analytical expectation of 2,000. The distribution retains substantial variation because both cell division and mutation acquisition are stochastic.

### Mutation accumulation over time

![Expected mutation accumulation over time](figures/mean_mutations_vs_time.png)

Simulation means closely follow the expected linear relationship $E[Z]=pTu$ when mutation and division rates remain constant.

### Clonal dynamics under selection

![Stochastic mutant population trajectories](figures/mutant_population_trajectories.png)

Independent trajectories begin from a single mutant cell in a population of 200 with relative fitness 2.3. Despite positive selection, early demographic stochasticity produces both expanding and extinct lineages.

| Absorption outcome | Fixed-seed result |
|---|---:|
| Simulations | 5,000 |
| Extinction events | 2,157 |
| Fixation events | 2,843 |
| Estimated extinction probability | 0.4314 |
| Estimated fixation probability | 0.5686 |
| Mean fixation time, conditional on fixation | 444.68 model-time units |

Time in the Moran-style simulation is continuous: each event is separated by an exponentially distributed waiting time with rate $Nr_0$. Because the source model does not assign a physical unit to $r_0$, fixation time is reported in model-time units rather than days or event counts.

## Biological relevance

Mutation generates variation before selection determines which lineages expand or disappear. The classic Luria–Delbrück experiment demonstrated this distinction through large fluctuations among independently grown cultures: resistant mutations arose randomly before exposure, rather than being induced by selection.

The same evolutionary logic is relevant to cancer. Mutations may create diverse subclones, but stochastic loss and fitness differences determine which clones persist. Even an advantageous clone can become extinct while rare; surviving clones may expand toward fixation and reshape tumour composition. These simplified models therefore capture basic mechanisms underlying clonal heterogeneity without claiming to reproduce the full complexity of tumour growth.

## Repository structure

```text
.
├── notebooks/
│   └── stochastic_mutation_and_clonal_evolution.ipynb
├── src/
│   └── stochastic_models.py
├── figures/
│   ├── mutation_count_distribution.png
│   ├── mean_mutations_vs_time.png
│   └── mutant_population_trajectories.png
├── results/
│   └── simulation_summary.csv
├── README.md
├── LICENSE
└── requirements.txt
```

The notebook presents the scientific narrative and regenerates all outputs. Reusable simulation functions live in `src/stochastic_models.py`; fixed-seed numerical outputs are recorded in `results/simulation_summary.csv`.

## Reproducibility

```bash
git clone https://github.com/peixing225/stochastic-cancer-evolution-models.git
cd stochastic-cancer-evolution-models

python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

jupyter lab
```

Open `notebooks/stochastic_mutation_and_clonal_evolution.ipynb`, then use **Restart Kernel and Run All Cells**. To execute non-interactively from the repository root:

```bash
jupyter nbconvert \
  --to notebook \
  --execute notebooks/stochastic_mutation_and_clonal_evolution.ipynb \
  --inplace
```

This regenerates the three PNG figures and `results/simulation_summary.csv`. Independent random-number generators derived from the fixed seed keep the results reproducible.

## Technologies

- Python
- NumPy
- Matplotlib
- Jupyter

## Skills demonstrated

- Scientific Python programming and code refactoring
- Stochastic and probabilistic simulation
- Evolutionary and clonal-dynamics modelling
- Extinction and fixation analysis
- Scientific data visualisation
- Reproducible computational analysis
- Biological interpretation of quantitative models

## Limitations

The simulations are deliberately simplified mathematical representations. They assume constant rates, a fixed population and a single mutant clone with one fitness effect. They do not include spatial tumour structure, the tumour microenvironment, multiple interacting subclones or time-varying selection. The models illustrate stochastic evolutionary principles rather than predict the behaviour of a specific tumour.

## Author

[Peixing](https://github.com/peixing225)

This computational modelling project was developed during MSc-level training in Cancer Genomics and Data Science.

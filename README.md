# Detailed Balance, Wegscheider Loops and Haldane Relations

**MATLAB and Python code for the article**

> G. L. Harika, A. Singh and K. Sriram, *Detailed Balance, Wegscheider Loops and Haldane Relations: How Thermodynamics Constrains Rate Constants*, submitted to the *Journal of Chemical Education* (2026).

<p align="center">
  <img src="docs/overview.png" alt="One rule for every loop: detailed balance gives k_f/k_b = K for every step; a closed loop must have cycle ratio Gamma = 1 (Wegscheider); an enzyme's loop gives the Haldane relation; an ATP-driven cycle has Gamma = exp(-dG_ATP/RT), about 10^9." width="720">
</p>

Every number, table and figure in the article and its Supporting Information (SI) comes from a script in this repository. Each script exists twice, as `matlab/<name>.m` and `python/<name>.py`. The two versions have the same name, follow the same steps and print the same output, down to the last digit. In the article and SI, each caption names its script as `<name>.m/.py`.

## Contents

- [The idea in four lines](#the-idea-in-four-lines)
- [Quick start](#quick-start)
- [Repository layout](#repository-layout)
- [Requirements](#requirements)
- [Which script makes which table or figure](#which-script-makes-which-table-or-figure)
- [Finding the loops of your own network](#finding-the-loops-of-your-own-network)
- [Example output](#example-output)
- [MATLAB and Python give the same numbers](#matlab-and-python-give-the-same-numbers)
- [Run time](#run-time)
- [Data](#data)
- [Citing, licence and contact](#citing-licence-and-contact)

## The idea in four lines

1. **Detailed balance.** At equilibrium every elementary step is balanced by its own reverse, so for every step $k_f/k_b = K$.
2. **Wegscheider's condition.** Around any closed loop of steps, the product of forward over reverse rate constants, the cycle ratio $\Gamma$, must equal 1. A loop with $\Gamma \neq 1$ would turn for ever at equilibrium.
3. **The Haldane relation** is the same condition for the loop formed by an enzyme's own states: $k_1k_2/(k_{-1}k_{-2}) = K_{eq}$.
4. **Loops driven by ATP** are not closed, because each turn hydrolyses ATP. Their cycle ratio is $\Gamma = e^{-\Delta G_{ATP}/RT} \approx 10^9$, which breaks neither rule.

One rule covers all four cases: $\Gamma = e^{-\Delta G_{net}/RT}$, where $\Delta G_{net}$ is the free-energy change of what one turn accomplishes. The scripts check this rule on textbook examples and then use it as a test on published rate constants: a random-order two-substrate enzyme, creatine kinase and human mitochondrial aconitase.

## Quick start

**MATLAB** (R2020a or later, no toolboxes):

```matlab
cd code/matlab
run_all          % every script, in the order of the article
tab_bibi         % or any single script
```

**Python** (3.9 or later):

```bash
pip install -r python/requirements.txt
cd python
python run_all.py      # every script, in the order of the article
python tab_bibi.py     # or any single script
```

`run_all` prints every number and draws every figure. It writes the printed output to `output/<language>/run_all_output.txt` and the figures to `output/<language>/figures/`. It ends with a table of the wall-clock and CPU time of each script, the totals in wall-clock hours and core-hours, and the hardware and software versions used.

## Repository layout

```
.
├── README.md                this file
├── LICENSE                  MIT licence
├── docs/
│   └── overview.png         the picture at the top of this page
├── data/
│   └── mansilla2023_figure1.csv   raw initial-rate data of human aconitase (Mansilla et al. 2023)
├── matlab/                  MATLAB scripts (one per table or figure) and shared functions
├── python/                  Python scripts with the same names, and shared modules
│   └── requirements.txt
└── output/
    ├── matlab/              run_all_output.txt and figures/ from the last MATLAB run
    └── python/              run_all_output.txt and figures/ from the last Python run
```

## Requirements

* **MATLAB** R2020a or later. No toolboxes are needed: `ode15s`, `fminsearch`, `null`, `rank` and `exportgraphics` are all in base MATLAB.
* **Python** 3.9 or later with numpy, scipy, matplotlib and sympy (`pip install -r python/requirements.txt`).

## Which script makes which table or figure

### Article

| Item | Script | What it computes |
|---|---|---|
| Table 1 | `tab_rate_constants` | rate, rate constant and equilibrium constant of one step |
| Table 2 | `tab_detailed_balance` | one-way and net rates of the triangle at steady state |
| Figure 3 | `fig_triangle` | relaxation of the triangle with consistent and inconsistent constants |
| Section 4 (free energies of the hexokinase/glucose-6-phosphatase cycle) | `tab_erythrocyte_dG` | ΔG of each reaction and Γ of the cycle at erythrocyte concentrations |
| Table 4, Figure 6 | `tab_bibi`, `fig_bibi` | random-order two-substrate enzyme: reported constants and their relaxation |
| Table 5 | `tab_bibi` | Haldane and Wegscheider tests before and after the correction |
| Table 6 | `haldane_aco2_data` | aconitase specificity constants refitted from the raw data and the Haldane test |
| Figure 9 | `fig_aco2` (model in `aco2_mechanism`) | aconitase in a sealed flask and in the open citric acid cycle |

Figures 1, 2, 4, 5, 7 and 8 of the article are schemes drawn in the LaTeX source.

### Supporting Information

| Item | Script |
|---|---|
| Problems P1–P10 and their solutions | `problems` |
| Tables S1, S2; loop examples of Section S2 | `tab_loops_rank`, `loop_examples` (uses `find_loops`) |
| Figure S1, Table S4 | `fig_king_altman` |
| One-way cycle fluxes (Section S3, stochastic check) | `cycle_flux_check` |
| Table S3 | `tab_detailed_balance` |
| Table S5 | `tab_rapid_equilibrium` |
| Table S6 | `tab_atp_loops_standard` |
| Tables S7, S9, S12 | `tab_erythrocyte_dG` |
| Table S8, Figure S2 | `tab_substrate_cycle`, `fig_substrate_cycle` |
| Table S11 and the safe-form table of Section S7.1 | `tab_pgi_haldane`, `fig_pgi` |
| Figure S3 | `fig_atp_targets` |
| Tables S13–S15, Figure S4 | `tab_ck`, `fig_ck` |
| Tables S9, S16–S18 | `aco2_mechanism` |

### Shared modules and functions

| MATLAB | Python | Contents |
|---|---|---|
| `jce_setup.m`, `save_figure.m`, `read_mansilla.m` | `common.py` | constants (R, RT), paths, figure style and export, reading the aconitase data |
| `bibi_rate.m` | `bibi_model.py` | random-order two-substrate enzyme |
| `ck_model.m`, `ck_prod.m` | `ck_model.py` | creatine kinase constants of Morrison and James (1965), loops and routes |
| `aco2_model.m` | `aco2_mechanism.py` | aconitase mechanism, rate constants and simulation |
| `find_loops.m`, `from_reactions.m` | `find_loops.py` | loop finder: rank, null space and every elementary loop of a stoichiometric matrix |

## Finding the loops of your own network

`find_loops` works on any reaction network of textbook size (up to about 20 reactions). It takes the reactions and returns:

- the rank of the stoichiometric matrix and the number of independent loops;
- every elementary loop;
- an independent set of loops, with every other loop written as a combination of that set;
- the Wegscheider condition of each loop, or its Haldane condition when cofactors are absorbed into apparent constants.

```python
# Python
from find_loops import find_loops, from_reactions
N, species = from_reactions(['A -> B', 'B -> C', 'C -> A', 'A -> C'])
find_loops(N, species, ['r1', 'r2', 'r3', 'r4'])
```

```matlab
% MATLAB
[N, species] = from_reactions({'A -> B', 'B -> C', 'C -> A', 'A -> C'});
find_loops(N, species, {'r1', 'r2', 'r3', 'r4'});
```

```
rank(N) = 2  ->  independent null vectors = 4 - 2 = 2
elementary null vectors found: 3  (3 loop(s), 0 pathway(s))
  L1   nu = [0, 0, 1, 1]   [closed loop, independent]
        Wegscheider: K_r3 K_r4 = 1
  L2   nu = [1, 1, 1, 0]   [closed loop, independent]
        Wegscheider: K_r1 K_r2 K_r3 = 1
  L3   nu = [1, 1, 0, -1]   [closed loop, dependent]
        Wegscheider: K_r1 K_r2 = K_r4
  L3 = -1*L1 + 1*L2   (dependent)
```

Optional arguments:

- `cofactors`: species absorbed into apparent constants, such as ATP, ADP, Pi and H2O. A loop that exchanges them is a driven loop, and its product of constants equals the apparent equilibrium constant of the net cofactor reaction.
- `fixed`: pools held at constant concentration. A route between two fixed pools is reported as a pathway, not a loop.

`loop_examples` runs the seven networks of the article, from the triangle to creatine kinase and aconitase.

## Example output

The aconitase Haldane test (`haldane_aco2_data`, article Table 6) refits the published raw data and compares the measured specificity constant for *cis*-aconitate with the value that the equilibrium constants require:

```
Citrate       kcat  10.2 s^-1  Km  946.2 uM  kcat/Km    10.7 +-   1.0 mM^-1 s^-1
Isocitrate    kcat  14.1 s^-1  Km  100.2 uM  kcat/Km   140.4 +-  14.0 mM^-1 s^-1
cis-Aconitate kcat  23.8 s^-1  Km    7.9 uM  kcat/Km  3025.5 +- 266.1 mM^-1 s^-1

published constants: required k_AC + k_AI = 635 +- 28; measured 3000 +- 200 -> ratio 4.7
```

The measured value is 4.7 times larger than the Haldane relation allows, so the three published specificity constants cannot all be right. The full output of every script is in `output/matlab/run_all_output.txt` and `output/python/run_all_output.txt`.


## MATLAB and Python give the same numbers

Apart from the header and the run times, the two `run_all_output.txt` files agree line by line. This includes the one stochastic calculation, the single-molecule simulation in `cycle_flux_check`. Both languages use the Mersenne Twister with seed 1: MATLAB `rng(1, 'twister')` and numpy `RandomState(1)` produce the same stream of random numbers. Both versions also draw the numbers in the same order, so they count exactly the same forward and backward turns.

Other notes:

* **Figures.** The figures printed in the article and SI were made with the Python scripts. The MATLAB scripts draw the same figures in `output/matlab/figures`. Every plot is drawn with a full box (all four axis lines, as with MATLAB's `box on`).
* **Optional refit.** `python aco2_mechanism.py fit` repeats the multistart fit that produced the consistent aconitase parameter set (`P_FIT`). The fit is provided in Python only; both languages use the same fixed `P_FIT` and print the same report.

## Run time

The code is light: all 23 scripts take well under a minute on a laptop.

| Run | Hardware | Wall-clock time | CPU time |
|---|---|---|---|
| MATLAB R2026b | Apple M4, 10 cores, 24 GB | 29 s | 49 s |
| Python 3.14 | Apple M4, 10 cores, 24 GB | 17 s* | 9 s |

Both runs are on the same MacBook Air (8 December 2026). \*About 8 s of the Python wall-clock time is matplotlib building its font cache on the first figure (`fig_triangle`); a second run is faster. `run_all` measures and prints these numbers on your own machine.

## Data

`data/mansilla2023_figure1.csv` is the raw initial-rate data behind Figure 1 of Mansilla et al., *Free Radic. Biol. Med.* **2023**, *197*, 71–84, unchanged from the authors' public repository. Decimal separators are commas; both readers handle this.

## Citing, licence and contact

If you use this code, please cite the article above; a DOI will be added on publication.

The code is released under the MIT licence; see `LICENSE`.

Contact: K. Sriram (sriramk@iiitd.ac.in), Department of Computational Biology, IIIT-Delhi, New Delhi, India.

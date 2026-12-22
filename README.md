# CRPIT — T Cell Exhaustion Model (MATLAB)

A MATLAB implementation of a mechanistic model for T cell exhaustion in the
tumour microenvironment. The model is a system of integro-differential equations
with distributed (Beta-kernel) delays that tracks the differentiation of
tumour-reactive T cells through progenitor (**P**) → intermediate (**I**) →
terminal (**T**) exhausted states, coupled to tumour cells (**C**) and
tumour-reactive T cells (**R**).

The code provides:

- a fixed-step RK4 solver for the delay system (`Method_Solve.m`, `Model_CRPIT.m`);
- ABC-SMC inference of 10 model parameters from experimental data
  (`Main_ABCSMC.m`);
- Sobol' global sensitivity analysis (`Main_Sobol.m`);
- plotting scripts for the figures reported in the study (`Figure_*.m`).

--------------------------------------------------------------------------------
## IMPORTANT — DATA ARE NOT INCLUDED IN THIS REPOSITORY
--------------------------------------------------------------------------------

**This repository contains code only. No simulation results, no fitted
particles, and no sensitivity matrices are uploaded.** The `Data/` tree is
empty on a fresh clone and is not tracked by Git.

Consequently, the scripts **cannot be run in the order they are listed**.
The correct order is:

    1. create the Data/ directory tree   (once, manually)
    2. run the Main_* scripts to GENERATE data
    3. run the Figure_* scripts to ANALYSE / plot the data

All `save` and `load` calls use relative paths such as `Data/Basic/...`,
`Data/ABCSMC/...`, `Data/PopDynamics/...`, `Data/Sobol/...` and
`Data/TauMechanism/...`. MATLAB's `save` and `load` **do not create missing
directories**, so step 1 is mandatory: running a Main script on a fresh clone
fails with a "directory does not exist" error.

--------------------------------------------------------------------------------
## 1. REPOSITORY STRUCTURE
--------------------------------------------------------------------------------

    .
    ├── Main_CRPIT.m          simulate one treatment condition (Control / Anti-PD-1 / combo)
    ├── Main_ABCSMC.m         ABC-SMC parameter inference; writes Data/ABCSMC/
    ├── Main_Sobol.m          Sobol' sampling; writes Data/Sobol/SobolDataOptimized.mat
    │
    ├── Model_CRPIT.m         ODE right-hand side with distributed-delay integrals
    │                         (local functions Integral_RP / Integral_PI / Integral_IT)
    ├── Parameter.m           default parameter values (global struct `params`)
    ├── Method_Solve.m        fixed-step RK4 solver with history storage
    │                         (local function RK4_step)
    ├── Method_R2.m           coefficient of determination
    ├── Method_DisWeight.m    weighted kernel density estimate
    ├── Method_SobolLHSPara.m map an LHS vector to the parameter struct
    ├── Method_SobolParaSetting.m  parameter names and sampling bounds
    ├── ColorMatrix.m         RGB colour palette for the Sobol' bar charts
    │
    ├── Figure_*.m            figure scripts (see section 5)
    ├── Figure/               output directory for exported figures (empty on clone)
    └── README.md

    Data/   (NOT included; create manually — see section 2)
    ├── Basic/           Main_CRPIT time series
    ├── ABCSMC/          ABC-SMC particles and weights
    ├── PopDynamics/     simulated population trajectories
    ├── Sobol/           Sobol' indices and sampling matrices
    ├── Beta/            pre-computed Beta-kernel sensitivity data
    └── TauMechanism/    delay-mechanism simulation results

--------------------------------------------------------------------------------
## 2. STEP 1 — CREATE THE DATA DIRECTORIES
--------------------------------------------------------------------------------

From the repository root, in MATLAB:

    mkdir Data
    mkdir Data/Basic
    mkdir Data/ABCSMC
    mkdir Data/PopDynamics
    mkdir Data/Sobol
    mkdir Data/Beta
    mkdir Data/TauMechanism
    mkdir Figure

(Or use `mkdir -p Data/{Basic,ABCSMC,PopDynamics,Sobol,Beta,TauMechanism} Figure`
in a shell.)

--------------------------------------------------------------------------------
## 3. STEP 2 — GENERATE DATA WITH THE MAIN SCRIPTS
--------------------------------------------------------------------------------

**3.1 Basic simulation — `Main_CRPIT`**

    >> Main_CRPIT

Selects a treatment arm by the `Index` variable at the top of the script:

    1 = Control,  2 = Anti-PD-1,  3 = Anti-PD-1 + Anti-CTLA-4

Simulates over `tspan = [0 25]` days with `dt = 0.01` and initial state
`[C, R, P, I, T] = [5e5, 0, 0, 0, 0]`. Writes

    Data/Basic/{Control,AntiPD1,AntiPD1CTLA4}_data.mat

containing `Result = [t, C, R, P, I, T]`.

**3.2 ABC-SMC inference — `Main_ABCSMC`**

    >> Main_ABCSMC

Infers the 10 parameters

    [alpha_c, K_c, N, K_t, phi_p, K_P, phi_i, K_I, phi_t, K_T]

from experimental data that are **hard-coded inside the script** (tumour
volume at days 6–18 and P/I/T subset proportions at days 9–21; see the
`2.1 EXPERIMENTAL DATA` block). No external data file is read.

Tune `M` (particles per generation) and `H` (tolerance sequence) near the top
of the script; the Gaussian kernel bandwidth `h` is set inside
`Method_ABCSMC`. The script starts a parallel pool (`parpool`) automatically.
It writes

    Data/ABCSMC/Matrix_<gen>_P1.mat
    Data/ABCSMC/Weight_<gen>_P1.mat

for generation 0 and each subsequent generation.

**3.3 Sobol' sensitivity analysis — `Main_Sobol`**

    >> Main_Sobol

Draws LHS matrices for the 10 parameters from `Method_SobolParaSetting.m`,
evaluates the model at five time points (5, 10, 15, 20, 25 days), and writes

    Data/Sobol/SobolDataOptimized.mat

which contains the raw sampling matrices (`A`, `B`, `ABi`, `BAi`, `C_ij`) and
the corresponding model outputs. Sample size `N` is 10 by default; increase
it for converged indices (the study used a much larger `N`). This step is
computationally intensive.

--------------------------------------------------------------------------------
## 4. DATA THAT MUST BE SUPPLIED BY THE USER
--------------------------------------------------------------------------------

The repository does **not** include the experimental/simulation `.mat` files
that the figure scripts read. The following datasets must be produced or
obtained before the corresponding figures can be generated:

| Directory | Files | Used by | How to obtain |
|---|---|---|---|
| `Data/PopDynamics/` | `C_VP_P*.mat`, `R_VP_P*.mat`, `P_VP_P*.mat`, `I_VP_P*.mat`, `T_VP_P*.mat`, `Matrix_VP_P*.mat` | `Figure_SimABC`, `Figure_Heatmap`, all `Figure_VP_*` | **Not produced by any script in this repo.** Generate from ABC-SMC posterior simulations (three treatment conditions, P1–P3) and save as `[time × simulations]` matrices |
| `Data/Sobol/` | `STi_<state>.mat`, `Si_<state>.mat`, `Sij_<state>.mat`, `data_S.mat`, `data_ST.mat` | `Figure_SobolBarChart_*`, `Figure_SobolTwo`, `Figure_SobolFirst`, `Figure_SobolTotal` | **Not produced by `Main_Sobol`.** Compute first/total/second-order indices from `SobolDataOptimized.mat` and save with the variable names `STi_X`, `Si_X` (X = C,R,P,I,T) |
| `Data/Beta/` | `Data1.mat` … `Data9.mat` | `Figure_Heatmap_Beta` | Pre-computed Beta-kernel sensitivity data from the study; not generated by the included code |
| `Data/TauMechanism/` | `1-1_data.mat`, `1-4_data.mat`, `2-6_data.mat`, `4-1_data.mat`, `4-4_data.mat`, `6-2_data.mat` | `Figure_Beta` | Delay-mechanism simulations, each storing `[time, volume, R, P, I, T]` |

`Main_ABCSMC` writes only the `ABCSMC/` particle files; it does **not** save
the `PopDynamics/` matrices that most `Figure_VP_*` scripts need. Likewise,
`Main_Sobol` saves only the raw sampling matrices, not the derived Sobol'
indices. These post-processing steps are not included in this repository and
must be supplied by the user.

--------------------------------------------------------------------------------
## 5. STEP 3 — ANALYSE AND PLOT
--------------------------------------------------------------------------------

Once the data files above are present, run any of the figure scripts from the
repository root. They are self-contained and read their inputs from `Data/`:

| Script | Figure |
|---|---|
| `Figure_Beta` | Time courses and proportions for six delay mechanisms (Beta kernel) |
| `Figure_Beta_Para` | Shape flexibility of the Beta delay kernel |
| `Figure_Heatmap` | AUC heatmaps over parameter pairs |
| `Figure_Heatmap_Beta` | Nine-panel Beta-parameter sensitivity heatmap |
| `Figure_SimABC` | Model-vs-experiment calibration plots |
| `Figure_SobolBarChart_{C,R,P,I,T}` | First- and total-order Sobol' bar charts |
| `Figure_SobolFirst` / `Figure_SobolTotal` | Convergence of first-/total-order indices |
| `Figure_SobolTwo` | Second-order interaction heatmaps |
| `Figure_VP_AUC` | AUC boxplots with significance tests |
| `Figure_VP_CharaCorr` | Characteristic-time scatter and correlation |
| `Figure_VP_CharaTime` | Ridge plots of characteristic times |
| `Figure_VP_KWTest` | Kruskal–Wallis test plots |
| `Figure_VP_ParaDis` | ABC-SMC posterior densities |
| `Figure_VP_PopRatio` | Population proportions, condition-wise |
| `Figure_VP_PopSubset` | Population proportions, state-wise |

Exported figures go to `Figure/` (PNG / PDF / JPEG; some scripts save
automatically, others leave the `print` command commented out).

**Colour helper:** `Figure_SobolBarChart_*.m` call `ColorMatrix.m`, which
returns a 1×14 cell array of RGB triples; the scripts pick indices
1, 3, 4, 6, 7, 9, 10, 11, 13, 14 for the ten parameters. `ColorMatrix.m` is
included in this repository and uses the same palette as `Figure_SobolFirst.m`,
so the Sobol' figures are colour-consistent.

--------------------------------------------------------------------------------
## 6. DEPENDENCIES
--------------------------------------------------------------------------------

- MATLAB (R2019b or later recommended).
- Statistics and Machine Learning Toolbox — for `ksdensity`, `lhsdesign`,
  `prctile`, `ranksum`, `kruskalwallis`, `boxplot`; `betapdf` is optional
  (`Figure_Beta_Para.m` has a manual log-domain fallback).
- Parallel Computing Toolbox — `Main_ABCSMC.m` uses `parfor` / `parpool`;
  `Main_Sobol.m` runs without it but benefits from it.

All ODE/delay/integration helpers are implemented locally in `Model_CRPIT.m`
and `Method_Solve.m`; the only plotting helper, `ColorMatrix.m`, is included
in this repository.

--------------------------------------------------------------------------------
## 7. QUICK START (SUMMARY)
--------------------------------------------------------------------------------

    % 1. one-time setup
    mkdir Data; mkdir Data/Basic; mkdir Data/ABCSMC; mkdir Data/PopDynamics
    mkdir Data/Sobol; mkdir Data/Beta; mkdir Data/TauMechanism; mkdir Figure

    % 2. generate data
    Main_CRPIT        % -> Data/Basic/
    Main_ABCSMC       % -> Data/ABCSMC/  (experimental data are hard-coded)
    Main_Sobol        % -> Data/Sobol/SobolDataOptimized.mat

    % 3. supply the extra .mat files listed in section 4, then plot
    Figure_SimABC
    Figure_VP_AUC
    Figure_SobolBarChart_C
    % ... etc.

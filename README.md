# T-Cell Exhaustion Model: Visualization Code

This folder contains MATLAB scripts for the core model simulation and for visualizing tumor growth, T-cell population dynamics, exhaustion-state transitions, parameter behavior, and sensitivity patterns in a tumor–T-cell exhaustion model.

The core model code is archived on Zenodo (doi:10.5281/zenodo.25565927). That record contains the six basic simulation files (`Main.m`, `Parameter.m`, `Model_CRPIT.m`, `Method_Solve.m`, `Method_R2.m`, `Figure.m`); this repository holds those files together with the extended analysis and figure scripts.

The visualization design follows a consistent principle: use compact multi-panel figures to compare treatment conditions, cell states, time scales, and model characteristics within the same visual context.

## Visualization design

### 1. Basic simulation figures

`Parameter.m` defines the baseline model parameters. `Main.m` sets the simulation settings, initial state, and treatment-specific parameter changes, and sends the simulated results directly to `Figure.m`.

`Figure.m` produces a 2×3 figure layout:

- The upper row compares tumor-volume trajectories under the three treatment conditions.
- The lower row shows the composition of exhausted T-cell states.
- Continuous curves represent model behavior.
- Experimental reference points are overlaid for visual comparison.
- Treatment conditions and exhaustion states use consistent colors throughout the figure.
- The coefficient of determination, R², is shown in each panel to summarize the agreement between curves and reference points.

Tumor volume is converted to the plotting unit before visualization. Exhausted T-cell populations are normalized by the total exhausted T-cell population when their relative composition is displayed.

### 2. Population-dynamics figures

The population-dynamics scripts focus on how the five model states evolve over time:

`C` represents tumor cells, while `R`, `P`, `I`, and `T` represent tumor-reactive, progenitor-exhausted, intermediate-exhausted, and terminally exhausted T cells.

The corresponding plots are designed to show:

- Overall population trajectories.
- The relative composition of immune populations.
- The abundance of each T-cell state relative to tumor cells.
- Comparisons between treatment conditions.
- Mean trends together with distribution intervals.
- Area-under-the-curve summaries for population activity.
- Correlations between tumor burden and T-cell behavior.

These figures use line plots, shaded intervals, scatter plots, boxplots, error bars, and fitted trend lines according to the question addressed by each script.

### 3. Exhaustion timing figures

The characteristic-time plots examine the timing of transitions through the exhaustion states.

- Distribution plots summarize the variation in characteristic times for `R`, `P`, `I`, and `T`.
- Correlation plots compare the timing of neighboring exhaustion stages.
- Fitted curves and correlation annotations highlight temporal relationships between stages.

The design emphasizes both the distribution of individual timing measures and the dependence between successive stages.

### 4. Parameter-distribution figures

The parameter-analysis scripts visualize the spread and evolution of model parameters across treatment conditions or inference stages.

Weighted distributions are used to emphasize the relative importance of parameter samples. The figures are organized to make differences in parameter location, spread, and stability easy to compare across conditions.

### 5. Time-mechanism and Beta-mechanism figures

The time-mechanism figures compare how different delay or transition settings affect:

- Tumor trajectories over the full simulation period.
- The final part of the tumor trajectory using a zoomed view.
- The relative proportions of the four T-cell states.

The Beta-mechanism plots illustrate how different shape parameters change the weighting profile of a transition-time distribution. Heatmap figures provide a compact view of the corresponding index structure, with a shared color scale used to support visual comparison.

### 6. Sobol sensitivity figures

The Sobol scripts use three complementary visual forms:

- Bar charts for first-order effects.
- Bar charts for total-order effects.
- Network diagrams for second-order interactions.

The same design is applied to both state variables and characteristic-time measures. Bar charts highlight the relative importance of individual parameters, while network diagrams emphasize parameter interactions.

## Common plotting conventions

- Treatment conditions use stable colors and labels across figures.
- Exhaustion states use separate colors that remain consistent across population and composition plots.
- Multi-panel layouts are used to compare related quantities without changing the visual scale or context.
- Curves show temporal behavior; points and error bars show comparison values; shaded regions show variation intervals.
- Axes, legends, line styles, and font settings are configured within each plotting script.
- Figures are displayed in MATLAB figure windows. Image export can be added according to the intended publication or presentation format.

## Main execution flow

The basic visualization flow is:

```text
Main
 ├── Parameter       Initialize model parameters
 ├── Method_Solve    Integrate the model through time
 │    └── Model_CRPIT Evaluate state derivatives and transitions
 └── Figure          Create the basic comparison figure
```

The individual `Figure_*.m` scripts provide specialized visual analyses and read precomputed results from `./Data/`:

| Directory | Files | Used by |
|---|---|---|
| `Data/PopDynamics/` | `<state>_VP_<condition>.mat` | population-dynamics, composition, AUC, immune-ratio, and characteristic-time figures |
| `Data/ABCSMC/` | `Matrix_<g>_P1.mat`, `Weight_<g>_P1.mat` | parameter-distribution and posterior-stability figures |
| `Data/Beta/` | `Data1.mat`–`Data9.mat` | Beta-mechanism index heatmap |
| `Data/TauMechanism/` | `1-1_data.mat`, `1-4_data.mat`, `2-6_data.mat`, ... | delay-mechanism figures |
| `Data/Sobol/` | `SobolResults.mat` | first-order, total-order, and second-order Sobol figures |
| `Data/Basic/` | `Control_data.mat`, `AntiPD1_data.mat`, `AntiPD1CTLA4_data.mat` | basic simulation comparison |

Simulation data are not included in this repository, and the scripts that generate these `.mat` files are not provided here. `Main.m` runs the baseline simulation entirely in memory and does not write to `./Data/`.

## Requirements

- MATLAB
- Some statistical plots may require the Statistics and Machine Learning Toolbox, depending on the MATLAB release.

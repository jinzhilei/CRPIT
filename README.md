================================================================================
                  T CELL EXHAUSTION MODEL – MATLAB IMPLEMENTATION
================================================================================

This repository contains a complete MATLAB implementation of a mathematical model 
for T cell exhaustion dynamics in the tumour microenvironment. The model is 
formulated as a system of integro‑differential equations with distributed delays, 
capturing the differentiation of tumour‑reactive T cells through progenitor (P), 
intermediate (I), and terminal (T) exhausted states.

The code includes:
  • Numerical integration of the ODE system with history‑dependent delay integrals (RK4).
  • ABC‑SMC (Approximate Bayesian Computation – Sequential Monte Carlo) inference 
    to estimate model parameters from experimental data.
  • Global sensitivity analysis (Sobol’ method) to quantify the influence of 
    parameters on model outputs.
  • Extensive plotting and visualisation scripts for publication‑ready figures.


================================================================================
REPOSITORY STRUCTURE
================================================================================

.
├── Data/                              # Directory for input/output data files
│   ├── ABCSMC/                        # ABC‑SMC weighted particles (Matrix_*, Weight_*)
│   ├── Basic/                         # Simulation results from Main_CRPIT
│   ├── Beta/                          # Data for Beta‑distribution heatmaps
│   ├── PopDynamics/                   # Population dynamics results from ABC‑SMC
│   ├── Sobol/                         # Sobol sensitivity matrices
│   └── TauMechanism/                  # Data for tau‑mechanism simulations
│
├── Figure/                            # Generated figures (PNG, PDF, JPEG)
│
├── Main_CRPIT.m                       # Main script: simulate treatment conditions
├── Main_ABCSMC.m                      # Main script: ABC‑SMC parameter inference
├── Main_Sobol.m                       # Main script: Sobol’ sensitivity analysis
│
├── Model_CRPIT.m                      # ODE system with distributed delays
├── Parameter.m                        # Default model parameters
├── Method_Solve.m                     # Fixed‑step RK4 solver with history storage
├── Method_R2.m                        # Coefficient of determination (R²)
├── Method_DisWeight.m                 # Weighted kernel density estimation
├── Method_SobolLHSPara.m              # Map LHS vector to model parameters
├── Method_SobolParaSetting.m          # Parameter bounds for Sobol analysis
│
├── Figure_Beta.m                      # Beta distribution visualisation
├── Figure_Beta_Para.m                 # (auxiliary) Beta parameters
├── Figure_Heatmap.m                   # Heatmaps of AUC vs parameters
├── Figure_Heatmap_Beta.m              # Heatmaps for Beta‑parameter sensitivity
├── Figure_SimABC.m                    # Calibration plots (ABC‑SMC vs experiments)
├── Figure_SobolBarChart_*.m           # Bar charts for first‑/total‑order indices
├── Figure_SobolFirst.m                # Convergence of first‑order indices
├── Figure_SobolTotal.m                # Convergence of total‑order indices
├── Figure_SobolTwo.m                  # Second‑order heatmaps (Sij)
├── Figure_VP_AUC.m                    # AUC boxplots with significance tests
├── Figure_VP_CharaCorr.m              # Characteristic‑time scatter & correlation
├── Figure_VP_CharaTime.m              # Ridge plots of characteristic times
├── Figure_VP_KWTest.m                 # Kruskal‑Wallis test plots
├── Figure_VP_ParaDis.m                # Posterior densities from ABC‑SMC
├── Figure_VP_PopRatio.m               # Population proportions (condition‑wise)
└── Figure_VP_PopSubset.m              # Population proportions (state‑wise)


================================================================================
DEPENDENCIES
================================================================================

  • MATLAB (R2019b or later recommended)
  • Statistics and Machine Learning Toolbox – required for:
      ksdensity, lhsdesign, prctile, ranksum, kruskalwallis, betapdf (optional),
      and boxplot.
  • Parallel Computing Toolbox – used in Main_ABCSMC and Main_Sobol for parfor loops
    (can be disabled if not available).

All other functions are implemented natively.


================================================================================
GETTING STARTED
================================================================================

1. Set up the environment
   Ensure all .m files are in the MATLAB search path (or run the scripts from the 
   project root folder).

2. Run a basic simulation
   >> Main_CRPIT
   This simulates the model under the chosen treatment condition (Control, 
   Anti‑PD‑1, or combination). Results are saved in Data/Basic/.
   To change treatment, modify the 'Index' variable inside the script:
      1 = Control, 2 = Anti‑PD‑1, 3 = Combination.

3. Perform ABC‑SMC inference
   >> Main_ABCSMC
   Runs the ABC‑SMC algorithm to infer the 10 model parameters from experimental 
   data (control group). Weighted particles for each generation are saved in 
   Data/ABCSMC/. You can adjust M (number of particles) and H (tolerance sequence) 
   inside the script.

4. Run Sobol’ sensitivity analysis
   >> Main_Sobol
   Performs a full Sobol’ variance‑based sensitivity analysis for all five state 
   variables (C, R, P, I, T) at five time points. Output is stored in 
   Data/Sobol/SobolDataOptimized.mat. This step is computationally intensive and 
   may take several hours.

5. Generate figures
   After running the necessary simulations or loading existing data, execute the 
   desired Figure_*.m scripts, e.g.:
   >> Figure_Beta
   >> Figure_SimABC
   >> Figure_VP_AUC
   All figures are saved in the Figure/ folder in PNG, PDF, and JPEG formats.


================================================================================
INPUT DATA FILES
================================================================================

The code expects certain .mat files to be present in the Data/ subdirectories. 
Some are generated by the main scripts, while others are provided as part of the 
repository (e.g., experimental data).

Essential data files:
  • Data/PopDynamics/C_VP_P*.mat, R_VP_P*.mat, … – matrices (time × simulations) 
    generated by Main_ABCSMC.
  • Data/ABCSMC/Matrix_*_P*.mat, Weight_*_P*.mat – output of Main_ABCSMC.
  • Data/Sobol/STi_*.mat, Si_*.mat, Sij_*.mat – output of Main_Sobol.
  • Data/TauMechanism/1-1_data.mat, … – simulation results for tau‑mechanism studies.
  • Data/Beta/Data*.mat – pre‑computed sensitivity data for Beta‑distribution plots.

If you run the main scripts in the order Main_ABCSMC → Main_Sobol, the necessary 
data will be generated automatically.


================================================================================
OUTPUT FILES
================================================================================

Script               | Output location                   | Description
---------------------|-----------------------------------|-----------------------------------------------
Main_CRPIT           | Data/Basic/*_data.mat            | Time series (t, C, R, P, I, T) for selected treatment.
Main_ABCSMC          | Data/ABCSMC/Matrix_*_P1.mat,     | Weighted particles (10×M) and normalised weights
                     | Weight_*_P1.mat                  | for each generation.
Main_Sobol           | Data/Sobol/SobolDataOptimized.mat| All matrices (A, B, ABi, BAi, Cij) used for
                     |                                  | Sobol index computation.
All Figure_*.m       | Figure/                          | High‑quality figures in PNG, PDF, and JPEG.


================================================================================
CUSTOMISATION
================================================================================

  • Model parameters: Edit Parameter.m to change default values.
  • ABC‑SMC settings: Modify M, H, h (kernel bandwidth) in Main_ABCSMC.
  • Sobol analysis: Adjust N (sample size) and time_points in Main_Sobol.
  • Visualisation: Figure scripts are self‑contained; change colours, fonts, or 
    layout as needed.

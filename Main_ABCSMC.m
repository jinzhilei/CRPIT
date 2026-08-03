% Main_ABCSMC.m
% =========================================================================
% ABC-SMC inference for the T cell exhaustion model parameters.
% 
% This script implements the Approximate Bayesian Computation - Sequential 
% Monte Carlo (ABC-SMC) algorithm to infer 10 unknown parameters of the 
% tumor-immune exhaustion model. The inference is based on synthetic 
% 'observations' generated from the control (no treatment) scenario, 
% comparing model outputs (tumor volume and T cell subset proportions) 
% against experimental data provided in the literature.
%
% The algorithm proceeds in generations: 
%   - Generation 0: draw a large pool of prior particles, keep the best M 
%     (lowest distance) and assign weights.
%   - Subsequent generations: perturb previous weighted particles via 
%     Gaussian kernels, accept only those with distance <= tolerance 
%     epsilon (H), and re-weight accordingly.
%
% Parallel computing (parpool) is utilised to accelerate particle 
% evaluations.
%
% Outputs: Saved weighted particle sets (Matrix, Weight) for each 
% generation under './Data/ABCSMC/'.
% =========================================================================

clear; clc; close all;

%% ===================== 1. HYPER-PARAMETERS =============================
% Tolerance sequence (epsilon) for each ABC-SMC generation.
% The sequence decreases over generations, imposing stricter acceptance 
% criteria.
H = [1, 0.8, 0.6, 0.4, 0.2];

% Number of particles retained per generation.
M = 100;

%% ===================== 2. RUN ABC-SMC ===================================
[Matrix, Weight] = Method_ABCSMC(M, H);

% =========================================================================
% FUNCTION: Method_ABCSMC
%   Main ABC-SMC routine with adaptive perturbation and systematic 
%   resampling.
%
% Inputs:
%   M  - number of particles per generation
%   H  - vector of tolerance thresholds (length = number of generations-1)
%
% Outputs:
%   Matrix - (10 x M) matrix of accepted particles (columns: particles)
%   Weight - (1 x M) vector of normalized importance weights
% =========================================================================
function [Matrix, Weight] = Method_ABCSMC(M, H)

% Start parallel pool if not already running.
if isempty(gcp('nocreate'))
    parpool;
end

% Fix random seed for reproducibility.
rng(2026);

% Kernel bandwidth for weight computation (used in exponential kernel).
h = 0.05;

% Conversion factor: cell count -> tumor volume (mm^3).
conversion = 6.95e-6;   

%% ------------------- 2.1 EXPERIMENTAL DATA (Control) -------------------
% Tumor volume measurements (mm^3) at days 6,9,12,15,18.
x_control = [6 9 12 15 18];
y_control = [32 100 362 592 1078];

% Proportions of exhausted T cell subsets (P, I, T) at days 9,12,15,18,21.
x_t_control = [9 12 15 18 21];
y_p_control = [72 43.44 29.73 25.18 15.34] ./ 100;
y_i_control = [26.38 35.24 31.12 17.03 17.85] ./ 100;
y_t_control = [1.36 21.30 39.17 57.83 66.82] ./ 100;

%% ------------------- 2.2 MODEL FIXED SETTINGS --------------------------
% Simulation time span [days] and temporal resolution.
tspan = [0 25];                  
dt    = 0.01;                    
% Initial conditions: [C, R, P, I, T] (tumor cells, reactive T cells, 
% progenitor, intermediate, terminal exhausted).
y0    = [5e5; 0; 0; 0; 0];       

% Pre-compute indices in the simulation output corresponding to the 
% observation time points (since output is stored at every dt).
idx_tumor = round(x_control / dt) + 1;
idx_Tcell = round(x_t_control / dt) + 1;

%% ------------------- 2.3 DISTANCE COMPONENT WEIGHTS --------------------
% Weights for the four distance components:
%   w1: tumor volume
%   w2: progenitor proportion
%   w3: intermediate proportion
%   w4: terminal proportion
w = [0.55; 0.15; 0.15; 0.15];

%% ------------------- 2.4 PRIOR BOUNDS (for clipping) --------------------
% Lower and upper bounds for the 10 inferred parameters:
%   [alpha_c, K_c, N, K_t, phi_p, K_P, phi_i, K_I, phi_t, K_T]
lb = [0.460, 1.00e9, 1e6, 1e6, 0.7, 1e6, 0.7, 1e6, 0.7, 1e6];
ub = [0.565, 3.00e9, 5e7, 5e7, 1.0, 2e7, 1.0, 3e7, 1.0, 4e7];

%% ===================== 3. GENERATION 0 (Prior) ==========================
% Generate K = 3*M prior candidates in parallel, select the M with the 
% smallest distances.
fprintf('Generation 0');
K = M * 3;
theta_candidates = zeros(10, K);
D_candidates = zeros(1, K);

parfor k = 1:K
    % Draw a random particle from the uniform prior.
    theta = Method_generate_prior_particle();
    % Evaluate its distance to the experimental data.
    D = Method_compute_distance(theta, conversion, idx_tumor, idx_Tcell, ...
                                y_control, y_p_control, y_i_control, y_t_control, w, ...
                                tspan, dt, y0);
    theta_candidates(:,k) = theta;
    D_candidates(k) = D;
end

% Sort by distance and keep the best M particles.
[~, sort_idx] = sort(D_candidates);
accepted_idx = sort_idx(1:M);
Matrix = theta_candidates(:, accepted_idx);

% Assign weights using a Gaussian kernel (prior proposal is uniform, so 
% importance weights are proportional to the kernel).
weights_temp = exp(-D_candidates(accepted_idx).^2 / (2*h^2));
Weight = weights_temp / sum(weights_temp);

% Save generation 0 results.
save('Data/ABCSMC/Weight_0_P1.mat', 'Weight');
save('Data/ABCSMC/Matrix_0_P1.mat', 'Matrix');
fprintf(' done.\n');

%% ===================== 4. SUBSEQUENT GENERATIONS (gen = 1:length(H)) ====
for gen = 1:length(H)
    fprintf('Generation %d (ε = %.3f)', gen, H(gen));

    % Compute perturbation variance as 0.5 * marginal variance of current 
    % particle population (common in ABC-SMC).
    param_var = var(Matrix, 0, 2);        % variance per parameter (row-wise)
    sigma2 = 0.5 * param_var;             % perturbation scale

    % Systematic resampling to obtain M parent indices (with replacement).
    idx_parent = Method_resample_systematic(Weight, M);

    % Pre-allocate new particle matrix and weight vector.
    Matrix_new = zeros(size(Matrix, 1), M);
    weights_new = zeros(1, M);

    % Parallel generation of each new particle.
    parfor j = 1:M
        parent = Matrix(:, idx_parent(j));   % selected parent particle
        while true
            % Propose a perturbed candidate from a Gaussian random walk.
            epsilon = randn(size(parent)) .* sqrt(sigma2);
            theta_candidate = parent + epsilon;
            % Clip to the prior bounds.
            theta_candidate = max(min(theta_candidate, ub'), lb');
            % Evaluate the distance.
            D = Method_compute_distance(theta_candidate, conversion, idx_tumor, idx_Tcell, ...
                                        y_control, y_p_control, y_i_control, y_t_control, w, ...
                                        tspan, dt, y0);
            % Accept only if the distance falls below the current tolerance.
            if D <= H(gen)
                % Weight proportional to the kernel evaluated at this distance.
                weights_new(j) = exp(-D^2 / (2*h^2));
                Matrix_new(:,j) = theta_candidate;
                break;
            end
        end
    end

    % Normalise the new weights (sum to 1).
    weights_new = weights_new / sum(weights_new);
    Matrix = Matrix_new;
    Weight = weights_new;

    % Save generation results.
    save(strcat('Data/ABCSMC/Weight_', num2str(gen), '_P1.mat'), 'Weight');
    save(strcat('Data/ABCSMC/Matrix_', num2str(gen), '_P1.mat'), 'Matrix');
    fprintf(' done.\n');
end

end   % end of Method_ABCSMC


%% ===================== LOCAL FUNCTIONS =================================
% These helper functions are defined at the end of the script and are 
% accessible only within this file (MATLAB script local functions).

% -------------------------------------------------------------------------
% Method_generate_prior_particle
%   Draws one parameter vector from the uniform prior distributions.
%
%   Returns: theta - (10x1) vector [alpha_c, K_c, N, K_t, phi_p, K_P, 
%                                    phi_i, K_I, phi_t, K_T]
% -------------------------------------------------------------------------
function theta = Method_generate_prior_particle()
    theta = [
        0.460  + (0.565 - 0.460)   * rand;    % alpha_c
        1.00e9 + (3.00e9 - 1.00e9) * rand;    % K_c
        1.00e6 + (5.00e7 - 1.00e6) * rand;    % N
        1.00e6 + (5.00e7 - 1.00e6) * rand;    % K_t
        0.7    + (1.0 - 0.7)       * rand;    % phi_p
        1.00e6 + (2.00e7 - 1.00e6) * rand;    % K_P
        0.7    + (1.0 - 0.7)       * rand;    % phi_i
        1.00e6 + (3.00e7 - 1.00e6) * rand;    % K_I
        0.7    + (1.0 - 0.7)       * rand;    % phi_t 
        1.00e6 + (4.00e7 - 1.00e6) * rand;    % K_T
    ];
end

% -------------------------------------------------------------------------
% Method_resample_systematic
%   Performs systematic resampling to obtain M indices according to the 
%   normalised weights w.
%
%   Inputs:
%     w - (1 x N) normalised weight vector
%     M - number of indices to draw (with replacement)
%   Output:
%     idx - (1 x M) vector of indices (each in 1..N)
% -------------------------------------------------------------------------
function idx = Method_resample_systematic(w, M)
    idx = zeros(1, M);
    u = rand / M;               % random starting offset
    cumulative = cumsum(w);
    jj = 1;
    for ii = 1:M
        while cumulative(jj) < u + (ii-1)/M
            jj = jj + 1;
        end
        idx(ii) = jj;
    end
end

% -------------------------------------------------------------------------
% Method_compute_distance
%   Computes the overall distance between a candidate parameter vector and 
%   the experimental data. The distance is a weighted sum of four 
%   components, each defined as (1 - R^2), where R^2 is the coefficient of 
%   determination between model predictions and observations.
%
%   Inputs:
%     theta      - (10x1) candidate parameters
%     conversion - cell-to-volume conversion factor
%     idx_tumor, idx_Tcell - indices in simulation output for observation times
%     y_control, y_p_control, y_i_control, y_t_control - experimental data
%     w          - weights for each component
%     tspan, dt, y0 - model simulation settings
%   Output:
%     D - scalar distance (the lower, the better fit)
% -------------------------------------------------------------------------
function D = Method_compute_distance(theta, conversion, idx_tumor, idx_Tcell, ...
                                     y_control, y_p_control, y_i_control, y_t_control, w, ...
                                     tspan, dt, y0)
    % Access global parameter structure and load default constants.
    global params
    Parameter(); 

    % Overwrite the 10 inferred parameters with the candidate values.
    params.alpha_c = theta(1);
    params.K_c     = theta(2);
    params.N       = theta(3);
    params.K_t     = theta(4);
    params.phi_p   = theta(5);
    params.K_P     = theta(6);
    params.phi_i   = theta(7);
    params.K_I     = theta(8);
    params.phi_t   = theta(9);
    params.K_T     = theta(10);
    
    % Run the forward model.
    Result = Method_Solve(tspan, dt, y0, params);
    
    % Extract simulated quantities at observation times.
    tumor_sim = conversion * Result(idx_tumor, 2);   % tumor volume (mm^3)
    % Proportions of P, I, T among all exhausted cells.
    TP = Result(:,4) ./ (Result(:,4) + Result(:,5) + Result(:,6));
    TI = Result(:,5) ./ (Result(:,4) + Result(:,5) + Result(:,6));
    TT = Result(:,6) ./ (Result(:,4) + Result(:,5) + Result(:,6));
    propP_sim = TP(idx_Tcell);
    propI_sim = TI(idx_Tcell);
    propT_sim = TT(idx_Tcell);
    
    % Compute each component as 1 - R^2 (R² is the coefficient of determination).
    d1 = 1 - Method_R2(y_control', tumor_sim);
    d2 = 1 - Method_R2(y_p_control', propP_sim);
    d3 = 1 - Method_R2(y_i_control', propI_sim);
    d4 = 1 - Method_R2(y_t_control', propT_sim);
    % Weighted sum.
    D = w(1)*d1 + w(2)*d2 + w(3)*d3 + w(4)*d4;
end
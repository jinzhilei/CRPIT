%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Sobol' Global Sensitivity Analysis
%  =========================================================================
%  SCRIPT:  Sobol' Sensitivity Analysis for T Cell Exhaustion Model
%
%  PURPOSE:
%    This script performs a global sensitivity analysis using the Sobol'
%    variance-based method (first-order and total-order indices) for the
%    T cell exhaustion model. It evaluates the influence of model parameters
%    on the model outputs (tumour and T-cell populations) at selected time
%    points.
%
%    The Sobol' method decomposes the variance of the model output into
%    contributions from individual parameters and their interactions. The
%    implementation follows the standard approach using two independent
%    Latin Hypercube Sampling (LHS) matrices A and B, and their derived
%    matrices ABi and BAi for first-order effects, plus C_ij matrices for
%    second-order interactions.
%
%    The analysis is performed for five output variables (C, R, P, I, T)
%    at five time points (5, 10, 15, 20, 25 days). The results are saved
%    in a .mat file for post-processing and computation of Sobol' indices.
%
%  INPUT DATA:
%    - Model parameters and their ranges are defined by Method_SobolParaSetting()
%    - The ODE solver Method_Solve() and parameter mapping
%      Method_SobolLHSPara() are required.
%
%  OUTPUT:
%    - A .mat file 'SobolDataOptimized.mat' saved in './Data/Sobol/'
%      containing the simulated outputs for all matrix combinations.
%
%  DEPENDENCIES:
%    - Method_SobolParaSetting (parameter ranges)
%    - Method_SobolLHSPara (map LHS vector to parameter structure)
%    - Method_Solve (ODE solver)
%    - MATLAB Statistics and Machine Learning Toolbox (for lhsdesign)
%  =========================================================================

clear; clc; close all
warning('off');

%% 1. INITIALISE PARAMETERS AND CONFIGURATION
% Simulation settings (time span, step size, initial conditions).
tspan = [0 25]; dt = 0.01; y0 = [5e5; 0; 0; 0; 0];

% Load default parameters and retrieve parameter bounds.
Parameter();
[Parameter_var, pmin, pmax] = Method_SobolParaSetting();

%% 2. TIME POINTS FOR OUTPUT EVALUATION
% Define the time points at which the sensitivity indices will be computed.
time_points = 5:5:25;
num_time_points = length(time_points);

% Number of parameters and sample size (N = number of rows in A and B).
Np = length(pmin);   % number of model parameters
N = 10;              % sample size (number of runs per matrix)
disp(['Number of simulations are ', num2str(N)])

%% 3. SAMPLING: GENERATE LHS MATRICES A AND B
% We generate two independent LHS matrices A and B, each of size N × Np.
% Then we construct:
%   - ABi matrices: formed by all columns of A except the i-th column,
%     which comes from B (for first-order effects of parameter i)
%   - BAi matrices: formed by all columns of B except the i-th column,
%     which comes from A
%
% The LHS samples are generated uniformly in [0,1] and then scaled to the
% actual parameter ranges [pmin, pmax].

rng(42);   % set seed for reproducibility
A_normalized = lhsdesign(N, Np);  % LHS samples in [0,1]
B_normalized = lhsdesign(N, Np);

A = zeros(N, Np);   % scaled parameter matrix A
B = zeros(N, Np);   % scaled parameter matrix B

for i = 1:Np
    A(:,i) = pmin(i) + A_normalized(:, i) * (pmax(i) - pmin(i));
    B(:,i) = pmin(i) + B_normalized(:, i) * (pmax(i) - pmin(i));
end

% Build the derived matrices ABi and BAi.
BAi = cell(1, Np);
ABi = cell(1, Np);
for k = 1:Np
    BAi{k} = B; BAi{k}(:,k) = A(:,k);   % replace column k of B with column k of A
    ABi{k} = A; ABi{k}(:,k) = B(:,k);   % replace column k of A with column k of B
end

%% 4. RUN SIMULATIONS FOR MATRICES A AND B
disp('Start simulating model for matrix A and B')

% Preallocate cell arrays to store output at each time point for each run.
% YA{run, time_index} = vector of 5 state variables at that time.
YA = cell(N, num_time_points);
YB = cell(N, num_time_points);

for run_num = 1:N
    % Simulate for matrix A (run #run_num)
    xA = A(run_num,:);
    params_A = Method_SobolLHSPara(xA);
    Result_A = Method_Solve(tspan, dt, y0, params_A);
    TA = Result_A(:,1); yA = Result_A(:,2:end);   % yA: [C, R, P, I, T]
    
    % Simulate for matrix B
    xB = B(run_num,:);
    params_B = Method_SobolLHSPara(xB);
    Result_B = Method_Solve(tspan, dt, y0, params_B);
    TB = Result_B(:,1); yB = Result_B(:,2:end);
    
    % Interpolate outputs at the specified time points.
    for i = 1:num_time_points
        yA_interp = interp1(TA, yA, time_points(i), 'linear', 'extrap');
        YA{run_num, i} = [yA_interp(1), yA_interp(2), yA_interp(3), yA_interp(4), yA_interp(5)]';
        yB_interp = interp1(TB, yB, time_points(i), 'linear', 'extrap');
        YB{run_num, i} = [yB_interp(1), yB_interp(2), yB_interp(3), yB_interp(4), yB_interp(5)]';
    end
end

%% 5. RUN SIMULATIONS FOR ABi AND BAi MATRICES (FIRST-ORDER EFFECTS)
disp('Start simulating model for matrix ABi and BAi')

% Preallocate cell arrays for ABi and BAi outputs.
% YABi{run, time_point} = output vector for ABi matrix, parameter k.
YABi = cell(N, num_time_points);
YBAi = cell(N, num_time_points);
YAB = cell(1, Np);   % store for each parameter k: the whole YABi cell
YBA = cell(1, Np);

for k = 1:Np   % loop over parameters
    disp(['Simulate for parameter ', num2str(k), ' out of ', num2str(Np), ' parameters'])
    for run_num = 1:N
        % Get the parameter vectors for ABi{k} and BAi{k} at this run.
        xAB = ABi{k};
        xBA = BAi{k};
        params_AB = Method_SobolLHSPara(xAB(run_num,:));
        params_BA = Method_SobolLHSPara(xBA(run_num,:));
        
        % Solve the model for ABi.
        Result_AB = Method_Solve(tspan, dt, y0, params_AB);
        TAB = Result_AB(:,1); yAB = Result_AB(:,2:end);
        % Solve for BAi.
        Result_BA = Method_Solve(tspan, dt, y0, params_BA);
        TBA = Result_BA(:,1); yBA = Result_BA(:,2:end);
        
        % Interpolate outputs at the defined time points.
        for i = 1:num_time_points
            yAB_interp = interp1(TAB, yAB, time_points(i), 'linear', 'extrap');
            YABi{run_num, i} = [yAB_interp(1), yAB_interp(2), yAB_interp(3), yAB_interp(4), yAB_interp(5)];
            yBA_interp = interp1(TBA, yBA, time_points(i), 'linear', 'extrap');
            YBAi{run_num, i} = [yBA_interp(1), yBA_interp(2), yBA_interp(3), yBA_interp(4), yBA_interp(5)];
        end
    end
    disp(['Compute variance for parameter p', num2str(k)])
    YAB{k} = YABi;
    YBA{k} = YBAi;
end

%% 6. SECOND-ORDER MATRIX C_ij AND SIMULATIONS
% For second-order effects (interactions between parameters i and j),
% we construct C_ij matrices where columns i and j come from B, and
% all other columns from A.
C_ij = cell(Np, Np);   % will store C_ij matrices for each pair (i,j)
for i = 1:Np
    for j = i+1:Np
        C_ij{i,j} = A;
        C_ij{i,j}(:, [i, j]) = B(:, [i, j]);
    end
end

% Preallocate storage for second-order outputs.
YC = cell(N, num_time_points);      % temporary storage for each run
YCij = cell(Np, Np);                % store full output for each pair

for m = 1:Np
    for n = m+1:Np
        disp(['Simulating for pair (', num2str(m), ', ', num2str(n), ')'])
        for run_num = 1:N
            xC = C_ij{m,n}(run_num,:);
            params_C = Method_SobolLHSPara(xC);
            Result_C = Method_Solve(tspan, dt, y0, params_C);
            TC = Result_C(:,1); yC = Result_C(:,2:end);
            
            for i = 1:num_time_points
                yC_interp = interp1(TC, yC, time_points(i), 'linear', 'extrap');
                YC{run_num, i} = [yC_interp(1), yC_interp(2), yC_interp(3), yC_interp(4), yC_interp(5)]';
            end
        end
        YCij{m,n} = YC;
    end
end

%% 7. SAVE ALL RESULTS FOR POST-PROCESSING
% The saved data includes all output matrices needed to compute Sobol'
% first-order, total-order, and second-order indices.
save 'Data/Sobol/SobolDataOptimized.mat'
% Main_CRPIT  Main script to simulate T cell exhaustion dynamics.
%   Implements a system of integro-differential equations with distributed 
%   delays to track the differentiation of progenitor (P) -> intermediate (I) 
%   -> terminal (T) exhausted T cells.
%
%   The model includes tumor-immune interactions, where historical T cell 
%   states influence current differentiation rates via delay kernels.
%
%   Output: Saves simulation results (time series + parameters) into .mat 
%   files under './Data/Basic/' for subsequent plotting and analysis.

%% 1. GLOBAL PARAMETERS & INITIALIZATION
% Share parameter structure globally to avoid passing large structs into 
% nested functions or history callbacks.
global params
Parameter();                % Load physiological constants (birth/death rates, 
                            % carrying capacity, killing efficacy, etc.) 
                            % from the external Parameter.m script.

%% 2. TREATMENT CONDITION SELECTION
% Index selects the therapeutic intervention.
% 1: Control (baseline)
% 2: Anti-PD-1 monotherapy (blocks checkpoint to reduce progenitor differentiation)
% 3: Anti-PD-1 + Anti-CTLA-4 combination therapy (dual checkpoint blockade)
Index = 1;  

switch Index
    case 1
        % Control: Baseline proliferation and exhaustion progression.
        params.lambda_r = 0.1;      % Proliferation rate of tumor-reactive T cells [1/day]
        params.phi_p    = 0.90323;  % Differentiation rate from P to I (progenitor -> intermediate) [1/day]

    case 2
        % Anti-PD-1: Reduces progenitor differentiation (phi_p) to preserve 
        % the progenitor pool, and enhances T-cell mediated tumor killing (eta_c).
        params.lambda_r = 0.1;      
        params.phi_p    = 0.5;      % Decreased differentiation rate due to PD-1 blockade.
        params.eta_c    = 3.3e-7;   % Enhanced tumor killing rate per T cell [1/(cells*day)].

    case 3
        % Combination therapy: Dual blockade further increases T cell 
        % proliferation (lambda_r) while maintaining reduced differentiation.
        params.lambda_r = 0.15;     % Increased proliferation from CTLA-4 inhibition.
        params.phi_p    = 0.5;      
        params.eta_c    = 3.3e-7;   

    otherwise
        error('Invalid Index. Choose 1 (Control), 2 (Anti-PD1), or 3 (Combination).');
end

%% 3. SIMULATION TIME CONFIGURATION
tspan = [0 25];            % Simulation duration [days] (typical endpoint for in-vivo xenograft studies).
dt    = 0.01;              % Temporal resolution for storing solution history. 
                            % Crucial for accurate interpolation of distributed delay integrals 
                            % (must be sufficiently small relative to the delay kernel width).

%% 4. INITIAL CONDITIONS (State vector: [C, R, P, I, T]')
% C : Tumor cells (carrying capacity ~1e6 cells, initial 5e5).
% R : Tumor-reactive T cells (naive/effector, not yet exhausted).
% P : Progenitor exhausted T cells (stem-like, self-renewing).
% I : Intermediate exhausted T cells (transitional, limited function).
% T : Terminal exhausted T cells (dysfunctional, short-lived).
y0 = [5e5; 0; 0; 0; 0]; 

%% 5. NUMERICAL INTEGRATION
% Custom solver 'Method_Solve' handles the integro-differential nature 
% by storing historical states and evaluating convolution kernels via 
% quadrature at each time step.
Result = Method_Solve(tspan, dt, y0, params);

%% 6. SAVE OUTPUT
% Classify the treatment arm for file naming conventions.
switch Index
    case 1
        Name = 'Control';
    case 2
        Name = 'AntiPD1';
    case 3
        Name = 'AntiPD1CTLA4';
end

% Persist the full simulation structure (including time vector, state 
% trajectory, and parameter values) for offline analysis and figure generation.
save(strcat('Data/Basic/', Name, '_data.mat'), 'Result');
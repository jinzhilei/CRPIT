function Parameter()
%PARAMETER Initialize global model parameters for the CRPIT ODE system.
%
%   PARAMETER() assigns all model parameters to the global structure
%   PARAMS. The parameters are grouped by cell type and process:
%   tumor dynamics, tumor-reactive T cells, and the three exhaustion
%   stages (progenitor, intermediate, terminal).
%
%   Inputs:
%       (none)
%
%   Output:
%       (none) - Parameters are written to the global variable PARAMS.
%
%   Notes:
%       - The global variable PARAMS must be declared before use.
%       - Time-related parameters (TAU1, TAU2, TAU3) are in days.
%       - Cell counts are in absolute numbers; rate constants are
%         in units of 1/day unless otherwise noted.
%       - Beta distribution shape parameters (A1, B1, etc.) define
%         the delay kernels used in the Integral_* functions.
%
%   Example:
%       Parameter();
%       global params
%       Result = Method_Solve([0, 100], 0.1, y0, params);

    % Parameters initialization
    global params

    % ------------------------------------------------------------------
    % Tumor parameters
    % ------------------------------------------------------------------

    params.alpha_c = 0.514;     % Tumor growth rate
    params.K_c = 2e9;           % Tumor carrying capacity
    params.d_c = 0.170;         % Tumor death rate
    params.eta_c = 1.1e-7;      % Baseline tumor kill rate by T cells
    params.epsilon_p = 0.5;     % Progenitor exhaustion T cell function coefficient
    params.epsilon_i = 0.1;     % Intermediate exhaustion T cell function coefficient
    params.epsilon_t = 0.01;    % Terminal exhaustion T cell function coefficient

    % ------------------------------------------------------------------
    % Tumor-reactive T cell parameters
    % ------------------------------------------------------------------

    params.lambda_r = 0.1;      % Activation rate
    params.K = 5e8;             % Half-saturation constant for tumor
    params.N = 1e7;             % Naive CD8+ T cell baseline
    params.alpha_r = 0.5;       % Proliferation rate
    params.K_t = 1e7;           % Carrying capacity
    params.d_r = 0.1;           % Death rate

    % ------------------------------------------------------------------
    % Progenitor exhaustion T cell parameters
    % ------------------------------------------------------------------

    params.alpha_p = 0.2;       % Proliferation rate
    params.d_p = 0.1;           % Death rate
    params.phi_p = 0.90323;     % Progenitor exhaustion rate
    params.tau1 = 2;            % Max duration for progenitor exhaustion
    params.K_P = 4e6;           % Half-saturation constant for progenitor exhaustion
    params.n1 = 1;              % Hill coefficient for progenitor exhaustion
    params.a1 = 1;              % Beta distribution shape parameter
    params.b1 = 1;              % Beta distribution shape parameter

    % ------------------------------------------------------------------
    % Intermediate exhaustion T cell parameters
    % ------------------------------------------------------------------

    params.alpha_i = 0.15;      % Proliferation rate
    params.d_i = 0.1;           % Death rate
    params.phi_i = 0.89504;     % Intermediate exhaustion rate
    params.tau2 = 2;            % Max duration for intermediate exhaustion
    params.K_I = 6e6;           % Half-saturation constant for intermediate exhaustion
    params.n2 = 1;              % Hill coefficient for intermediate exhaustion
    params.a2 = 1;              % Beta distribution shape parameter
    params.b2 = 1;              % Beta distribution shape parameter

    % ------------------------------------------------------------------
    % Terminal exhaustion T cell parameters
    % ------------------------------------------------------------------

    params.alpha_t = 0.1;       % Proliferation rate
    params.d_t = 0.1;           % Death rate
    params.phi_t = 0.86703;     % Terminal exhaustion rate
    params.K_T = 8e6;           % Half-saturation constant for terminal exhaustion
    params.tau3 = 2;            % Max duration for terminal exhaustion
    params.n3 = 1;              % Hill coefficient for terminal exhaustion
    params.a3 = 1;              % Beta distribution shape parameter
    params.b3 = 1;              % Beta distribution shape parameter

end
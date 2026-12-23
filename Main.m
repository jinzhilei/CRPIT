% MAIN_CRPIT  Simulate and plot all three treatment conditions.
% Solves the delay integro-differential system and passes results
% directly to Figure() in memory.

function Main()

%% Initialize global parameters
global params
Parameter();                % load all parameters from Parameter.m

base_params = params;

%% Simulation time settings
tspan = [0 25];            % simulation time range [days]
dt    = 0.01;              % time step [days]

%% Initial conditions
% State vector [C, R, P, I, T]^T:
%   C = tumor cells
%   R = tumor-reactive T cells
%   P = progenitor exhausted T cells
%   I = intermediate exhausted T cells
%   T = terminal exhausted T cells
y0 = [5e5; 0; 0; 0; 0];

%% Solve all treatment conditions
names = {'Control', 'AntiPD1', 'AntiPD1CTLA4'};
model_data = struct();
for Index = 1:numel(names)
    params = base_params;  % start from the same baseline for each condition
    switch Index
        case 1  % Control
            params.lambda_r = 0.1;
            params.phi_p    = 0.90323;
        case 2  % Anti-PD1
            params.lambda_r = 0.1;
            params.phi_p    = 0.5;
            params.eta_c    = 3.3e-7;
        case 3  % Anti-PD1+CTLA-4
            params.lambda_r = 0.15;
            params.phi_p    = 0.5;
            params.eta_c    = 3.3e-7;
    end
    model_data.(names{Index}) = Method_Solve(tspan, dt, y0, params);
end

%% Plot directly from memory
Figure(model_data, dt);
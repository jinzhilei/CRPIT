function Parameter()
% PARAMETER  Initializes all model parameters for the T cell exhaustion model.
%   This function loads default values into the global structure 'params',
%   which is then used by the ODE solver and ABC-SMC inference routines.
%   Parameters are grouped by cell population: tumor cells, tumor-reactive
%   T cells, and the three exhaustion stages (progenitor, intermediate,
%   terminal). Each group includes proliferation, death, differentiation,
%   and saturation/half-saturation constants.
%
%   The global variable 'params' must be declared in the calling workspace
%   before invoking this function. All rates are in units of [1/day] unless
%   stated otherwise, and all cell counts are in number of cells.
%
%   See also: Method_Solve, Main_CRPIT, Main_ABCSMC

% Global parameter structure shared across all functions.
global params

% =========================================================================
% 1. TUMOR CELL PARAMETERS
% =========================================================================
% alpha_c : intrinsic growth rate of tumor cells [1/day]
% K_c     : carrying capacity of the tumor microenvironment [cells]
% d_c     : natural death rate of tumor cells [1/day]
% eta_c   : baseline tumor killing rate per T cell [1/(cells*day)]
%            (modulated by therapy in treatment scenarios)
% epsilon_p, epsilon_i, epsilon_t : functional coefficients for 
%            exhausted T cell subsets (progenitor, intermediate, terminal),
%            representing their relative killing efficacy compared to
%            fully functional T cells (dimensionless, 0..1)
params.alpha_c = 0.514;     
params.K_c = 2e9;           
params.d_c = 0.170;         
params.eta_c = 1.1e-7;      
params.epsilon_p = 0.5;     
params.epsilon_i = 0.1;    
params.epsilon_t = 0.01;   

% =========================================================================
% 2. TUMOR-REACTIVE (NON-EXHAUSTED) T CELL PARAMETERS
% =========================================================================
% lambda_r : activation rate of naive T cells in response to tumor [1/day]
% K        : half-saturation constant for tumor-dependent activation [cells]
% N        : baseline naive CD8+ T cell input (source) [cells/day] 
%            (or constant pool size, see model formulation)
% alpha_r  : proliferation rate of activated T cells [1/day]
% K_t      : carrying capacity for tumor-reactive T cells [cells]
% d_r      : death rate of tumor-reactive T cells [1/day]
params.lambda_r = 0.1;      
params.K = 5e8;             
params.N = 1e7;                        
params.alpha_r = 0.5;       
params.K_t = 1e7;           
params.d_r = 0.1;           

% =========================================================================
% 3. PROGENITOR EXHAUSTED T CELL PARAMETERS
% =========================================================================
% alpha_p : proliferation rate of progenitor exhausted cells [1/day]
% d_p     : death rate of progenitor exhausted cells [1/day]
% phi_p   : differentiation rate from progenitor to intermediate [1/day]
% tau1    : maximum duration (delay) for the progenitor stage [days]
% K_P     : half-saturation constant for differentiation regulation [cells]
% n1      : Hill coefficient for differentiation (cooperativity)
% a1, b1  : shape parameters of the Beta distribution for the delay kernel
%            (determine the distribution of the time spent in the stage)
params.alpha_p = 0.2;       
params.d_p = 0.1;           
params.phi_p = 0.90323;     
params.tau1 = 2;            
params.K_P = 4e6;           
params.n1 = 1;              
params.a1 = 1;              
params.b1 = 1;              

% =========================================================================
% 4. INTERMEDIATE EXHAUSTED T CELL PARAMETERS
% =========================================================================
% alpha_i : proliferation rate of intermediate exhausted cells [1/day]
% d_i     : death rate of intermediate exhausted cells [1/day]
% phi_i   : differentiation rate from intermediate to terminal [1/day]
% tau2    : maximum duration (delay) for the intermediate stage [days]
% K_I     : half-saturation constant for differentiation regulation [cells]
% n2      : Hill coefficient for differentiation
% a2, b2  : shape parameters of the Beta distribution for the delay kernel
params.alpha_i = 0.15;      
params.d_i = 0.1;           
params.phi_i = 0.89504;     
params.tau2 = 2;            
params.K_I = 6e6;           
params.n2 = 1;              
params.a2 = 1;              
params.b2 = 1;              

% =========================================================================
% 5. TERMINAL EXHAUSTED T CELL PARAMETERS
% =========================================================================
% alpha_t : proliferation rate of terminal exhausted cells [1/day]
% d_t     : death rate of terminal exhausted cells [1/day]
% phi_t   : differentiation (or progression) rate out of terminal stage 
%            (though in the model, terminal cells do not further 
%             differentiate; this parameter may be used for loss 
%             or conversion, see model equations) [1/day]
% tau3    : maximum duration (delay) for the terminal stage [days]
% K_T     : half-saturation constant for regulation [cells]
% n3      : Hill coefficient for differentiation/progression
% a3, b3  : shape parameters of the Beta distribution for the delay kernel
params.alpha_t = 0.1;       
params.d_t = 0.1;           
params.phi_t = 0.86703;     
params.K_T = 8e6;           
params.tau3 = 2;            
params.n3 = 1;              
params.a3 = 1;              
params.b3 = 1;              

end 
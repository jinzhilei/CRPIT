%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Method_SobolParaSetting
%  =========================================================================
%  FUNCTION:  Define parameter boundaries for Sobol' sensitivity analysis
%
%  PURPOSE:
%    This function provides the parameter names and their lower and upper
%    bounds for the Sobol' global sensitivity analysis. The bounds define
%    the plausible range of variation for each model parameter during the
%    Latin Hypercube Sampling (LHS) step in the Sobol' method.
%
%    The function returns three outputs:
%      - Parameter_var : cell array of parameter names (for reference)
%      - pmin          : lower bounds for each parameter
%      - pmax          : upper bounds for each parameter
%
%    These bounds are used to scale the LHS samples (uniform in [0,1]) to
%    the actual physical ranges of the parameters.
%
%  INPUT:
%    (none)
%
%  OUTPUT:
%    Parameter_var - (1×10) cell array of parameter identifiers:
%                    {'alpha_c','K_c','N','K_t','phi_p','K_P','phi_i',
%                     'K_I','phi_t','K_T'}
%
%    pmin - (1×10) vector of lower bounds, ordered as:
%           [0.460, 1.00e9, 1e6, 1e6, 0.7, 1e6, 0.7, 1e6, 0.7, 1e6]
%
%    pmax - (1×10) vector of upper bounds, ordered as:
%           [0.565, 3.00e9, 5e7, 5e7, 1.0, 2e7, 1.0, 3e7, 1.0, 4e7]
%
%  PARAMETER DESCRIPTIONS:
%    alpha_c : tumour growth rate [1/day]                    (0.460 - 0.565)
%    K_c     : tumour carrying capacity [cells]              (1e9  - 3e9)
%    N       : naive CD8+ T cell baseline [cells/day]        (1e6  - 5e7)
%    K_t     : carrying capacity for T cells [cells]         (1e6  - 5e7)
%    phi_p   : progenitor exhaustion rate [1/day]            (0.7  - 1.0)
%    K_P     : half-saturation for progenitor differentiation [cells] (1e6 - 2e7)
%    phi_i   : intermediate exhaustion rate [1/day]          (0.7  - 1.0)
%    K_I     : half-saturation for intermediate different. [cells] (1e6 - 3e7)
%    phi_t   : terminal exhaustion rate [1/day]              (0.7  - 1.0)
%    K_T     : half-saturation for terminal regulation [cells]   (1e6 - 4e7)
%
%  DEPENDENCIES:
%    This function is called by the Sobol' sensitivity analysis script
%    and is used together with Method_SobolLHSPara to map LHS samples to
%    the model parameter structure.
%  =========================================================================

function [Parameter_var, pmin, pmax] = Method_SobolParaSetting()

% Parameter names (for reference and output labelling).
Parameter_var = {'alpha_c','K_c','N','K_t','phi_p','K_P','phi_i','K_I', 'phi_t', 'K_T'};

% Lower bounds (minimum allowable values) for each parameter.
pmin = [0.460, 1.00e9, 1e6, 1e6, 0.7, 1e6, 0.7, 1e6, 0.7, 1e6];

% Upper bounds (maximum allowable values) for each parameter.
pmax = [0.565, 3.00e9, 5e7, 5e7, 1.0, 2e7, 1.0, 3e7, 1.0, 4e7];

end   % end of Method_SobolParaSetting
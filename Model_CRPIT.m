function dydt = Model_CRPIT(t, y, params, y0, y_history, dt)
% MODEL_CRPIT  Right-hand side of the ODE system for T cell exhaustion.
%   Computes the derivatives of the five state variables:
%       C  - tumor cells
%       R  - tumor-reactive (non-exhausted) T cells
%       P  - progenitor exhausted T cells
%       I  - intermediate exhausted T cells
%       T  - terminal exhausted T cells
%
%   The model incorporates three distributed delay integrals representing
%   the differentiation fluxes:
%       R -> P (progenitor differentiation)
%       P -> I (intermediate differentiation)
%       I -> T (terminal differentiation)
%
%   These delayed transitions depend on the historical tumor cell load
%   (C_hist) and the historical population of the donor subset, integrated
%   over a delay interval [0, tau] with a Beta-distributed kernel.
%
%   Inputs:
%       t          - current simulation time [days]
%       y          - current state vector (5x1) [C, R, P, I, T]
%       params     - parameter structure (global)
%       y0         - initial condition vector (for extrapolation before t=0)
%       y_history  - (5 x N) matrix storing all previous states at each time
%                    step; columns correspond to times 0, dt, 2*dt, ...
%       dt         - fixed time step [days] (used for indexing history)
%
%   Output:
%       dydt       - time derivatives (5x1) as a column vector
%
%   The delay integrals are evaluated using the trapezoidal rule over the
%   interval [0, tau], with the kernel being a scaled Beta density.
%   Special care is taken at the boundaries s=0 and s=tau to avoid
%   singularities when the shape parameters (a or b) are less than 1.

% Ensure the state vector is a column vector.
y = y(:);

% Extract current state variables for readability.
C = y(1);   % Tumor cells
R = y(2);   % Tumor-reactive T cells
P = y(3);   % Progenitor exhausted T cells
I = y(4);   % Intermediate exhausted T cells
T = y(5);   % Terminal exhausted T cells

% -------------------------------------------------------------------------
% Compute the three delayed differentiation fluxes.
% Each flux is the product of a maximum rate (phi_*) and the integral of
% the history-weighted kernel.
% -------------------------------------------------------------------------
phi_RP = Integral_RP(t, params, y0, y_history, dt);   % R -> P flux
phi_PI = Integral_PI(t, params, y0, y_history, dt);   % P -> I flux
phi_IT = Integral_IT(t, params, y0, y_history, dt);   % I -> T flux

%% --------------------- DIFFERENTIAL EQUATIONS ---------------------------

% 1. Tumor dynamics:
%    Logistic growth (alpha_c, K_c) minus killing by functional T cells
%    (R, plus exhausted subsets with reduced efficacy epsilon_*) and
%    natural death (d_c).
dCdt = params.alpha_c * (1 - C/params.K_c) * C ...
    - params.eta_c * (R + params.epsilon_p*P + params.epsilon_i*I + params.epsilon_t*T) * C ...
    - params.d_c * C;

% 2. Tumor-reactive T cells:
%    Activation from naive pool (lambda_r * C/(K+C) * N) + proliferation
%    (alpha_r, logistic with total T cell carrying capacity K_t) 
%    - differentiation into progenitor (phi_RP) - death (d_r).
dRdt = params.lambda_r * (C / (params.K + C)) * params.N ...
    + params.alpha_r * (1 - (R + P + I + T)/params.K_t) * R ...
    - phi_RP - params.d_r * R;

% 3. Progenitor exhausted T cells:
%    Proliferation (alpha_p, same carrying capacity) 
%    + influx from R (phi_RP) - outflow to intermediate (phi_PI) - death.
dPdt = params.alpha_p * (1 - (R + P + I + T)/params.K_t) * P ...
    + phi_RP - phi_PI - params.d_p * P;

% 4. Intermediate exhausted T cells:
%    Proliferation + influx from P - outflow to terminal - death.
dIdt = params.alpha_i * (1 - (R + P + I + T)/params.K_t) * I ...
    + phi_PI - phi_IT - params.d_i * I;

% 5. Terminal exhausted T cells:
%    Proliferation + influx from I - death (no further differentiation).
dTdt = params.alpha_t * (1 - (R + P + I + T)/params.K_t) * T ...
    + phi_IT - params.d_t * T;

% Assemble the derivative vector (column).
dydt = [dCdt; dRdt; dPdt; dIdt; dTdt];

end   % end of Model_CRPIT


% =========================================================================
% Sub-function: Integral_RP
%   Computes the distributed delay integral for the R -> P transition.
%   The integrand is: gamma_p(s) * hill(C(t-s)) * R(t-s),
%   where gamma_p is the Beta distribution density over [0, tau1],
%   and hill(C) = C^n1 / (K_P^n1 + C^n1).
%
%   The integral is approximated by the trapezoidal rule with n_points
%   quadrature nodes uniformly spaced over [0, tau1].
%   For s=0 or s=tau1, if the corresponding shape parameter (a1 or b1)
%   is less than 1, the density is set to 0 to avoid infinity.
% =========================================================================
function phi_RP = Integral_RP(t, params, y0, y_history, dt)

integral_value = 0;
n_points = ceil(params.tau1/dt);   % Number of quadrature points

for i = 1:n_points
    s = (i-1)*params.tau1/(n_points-1);   % current lag time
    % Trapezoidal weight: 0.5 at endpoints, 1 elsewhere
    weight = 1;
    if i == 1 || i == n_points
        weight = 0.5;
    end

    % Retrieve historical states at time t-s.
    if t-s >= 0
        idx = round((t-s)/dt);
        idx = max(1, min(idx, size(y_history,2)));
        history = y_history(:,idx);
        C_hist = history(1);
        R_hist = history(2);
    else
        % For times before t=0, use the initial condition.
        C_hist = y0(1);
        R_hist = y0(2);
    end

    % Evaluate the Beta density kernel (with boundary safety).
    if s == 0 && params.a1 < 1
        gamma_p = 0;
    elseif s == params.tau1 && params.b1 < 1
        gamma_p = 0;
    else
        gamma_p = (1/params.tau1) * ...
            ((s/params.tau1)^(params.a1-1) * (1-s/params.tau1)^(params.b1-1)) / ...
            beta(params.a1, params.b1);
    end

    % Hill function for tumor dependence.
    hill = (C_hist^params.n1) / (params.K_P^params.n1 + C_hist^params.n1);

    % Accumulate integral (multiply by step size later).
    integral_value = integral_value + weight * gamma_p * hill * R_hist * (params.tau1/(n_points-1));
end

% Multiply by the maximum differentiation rate.
phi_RP = params.phi_p * integral_value;

end


% =========================================================================
% Sub-function: Integral_PI
%   Computes the distributed delay integral for the P -> I transition.
%   Similar to Integral_RP, but uses parameters for the P->I stage
%   (tau2, a2, b2, K_I, n2) and the historical P population.
% =========================================================================
function phi_PI = Integral_PI(t, params, y0, y_history, dt)

integral_value = 0;
n_points = ceil(params.tau2/dt);

for i = 1:n_points
    s = (i-1)*params.tau2/(n_points-1);
    weight = 1;
    if i == 1 || i == n_points
        weight = 0.5;
    end

    if t-s >= 0
        idx = round((t-s)/dt);
        idx = max(1, min(idx, size(y_history,2)));
        history = y_history(:,idx);
        C_hist = history(1);
        P_hist = history(3);
    else
        C_hist = y0(1);
        P_hist = y0(3);
    end

    if s == 0 && params.a2 < 1
        gamma_i = 0;
    elseif s == params.tau2 && params.b2 < 1
        gamma_i = 0;
    else
        gamma_i = (1/params.tau2) * ...
            ((s/params.tau2)^(params.a2-1) * (1-s/params.tau2)^(params.b2-1)) / ...
            beta(params.a2, params.b2);
    end

    hill = (C_hist^params.n2) / (params.K_I^params.n2 + C_hist^params.n2);
    integral_value = integral_value + weight * gamma_i * hill * P_hist * (params.tau2/(n_points-1));
end

phi_PI = params.phi_i * integral_value;

end


% =========================================================================
% Sub-function: Integral_IT
%   Computes the distributed delay integral for the I -> T transition.
%   Uses parameters for the I->T stage (tau3, a3, b3, K_T, n3) and the
%   historical I population.
% =========================================================================
function phi_IT = Integral_IT(t, params, y0, y_history, dt)

integral_value = 0;
n_points = ceil(params.tau3/dt);

for i = 1:n_points
    s = (i-1)*params.tau3/(n_points-1);
    weight = 1;
    if i == 1 || i == n_points
        weight = 0.5;
    end

    if t-s >= 0
        idx = round((t-s)/dt);
        idx = max(1, min(idx, size(y_history,2)));
        history = y_history(:,idx);
        C_hist = history(1);
        I_hist = history(4);
    else
        C_hist = y0(1);
        I_hist = y0(4);
    end

    if s == 0 && params.a3 < 1
        gamma_t = 0;
    elseif s == params.tau3 && params.b3 < 1
        gamma_t = 0;
    else
        gamma_t = (1/params.tau3) * ...
            ((s/params.tau3)^(params.a3-1) * (1-s/params.tau3)^(params.b3-1)) / ...
            beta(params.a3, params.b3);
    end

    hill = (C_hist^params.n3) / (params.K_T^params.n3 + C_hist^params.n3);
    integral_value = integral_value + weight * gamma_t * hill * I_hist * (params.tau3/(n_points-1));
end

phi_IT = params.phi_t * integral_value;

end
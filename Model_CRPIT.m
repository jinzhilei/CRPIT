function dydt = Model_CRPIT(t, y, params, y0, y_history, dt)
%MODEL_CRPIT Right-hand side of the CRPIT ODE system with distributed delays.
%
%   DYDT = MODEL_CRPIT(T, Y, PARAMS, Y0, Y_HISTORY, DT) returns the
%   time derivative of the state vector Y at time T for the CRPIT
%   model, which describes tumor-immune interaction with T-cell
%   exhaustion progression.
%
%   State vector Y (5-by-1):
%       C - Tumor cells
%       R - Tumor-reactive T cells
%       P - Progenitor exhausted T cells
%       I - Intermediate exhausted T cells
%       T - Terminal exhausted T cells
%
%   Inputs:
%       t          - Current time.
%       y          - Current state vector (5-by-1).
%       params     - Structure of model parameters.
%       y0         - Initial state vector, used before t = 0.
%       y_history  - Matrix of past states, one column per time step.
%       dt         - Time step used to index Y_HISTORY.
%
%   Output:
%       dydt       - Column vector of time derivatives (5-by-1).
%
%   Notes:
%       - Three distributed-delay terms (PHI_RP, PHI_PI, PHI_IT)
%         are computed by auxiliary functions below.
%       - Each delay term uses a Beta-distributed kernel over a
%         transition window of length TAU1, TAU2, or TAU3.
%
%   Example:
%       dydt = Model_CRPIT(t, y, params, y0, y_history, dt);

    % Ensure column vector
    y = y(:);

    % Extract variables
    C = y(1); % Tumor cells
    R = y(2); % Tumor-reactive T cells
    P = y(3); % Progenitor exhausted T cells
    I = y(4); % Intermediate exhausted T cells
    T = y(5); % Terminal exhausted T cells

    % Calculate delay terms (with accurate history tracking)
    phi_RP = Integral_RP(t, params, y0, y_history, dt);
    phi_PI = Integral_PI(t, params, y0, y_history, dt);
    phi_IT = Integral_IT(t, params, y0, y_history, dt);

    %% Differential Equations

    % Tumor dynamics:
    % logistic growth - immune killing - natural death
    dCdt = params.alpha_c * (1 - C/params.K_c) * C ...
        - params.eta_c * (R + params.epsilon_p*P + params.epsilon_i*I + params.epsilon_t*T) * C ...
        - params.d_c * C;

    % Tumor-reactive T cells:
    % antigen-driven recruitment + logistic proliferation
    % - R->P transition - natural death
    dRdt = params.lambda_r * (C / (params.K + C)) * params.N ...
        + params.alpha_r * (1 - (R + P + I + T)/params.K_t) * R ...
        - phi_RP - params.d_r * R;

    % Progenitor exhausted T cells:
    % logistic proliferation + R->P transition
    % - P->I transition - natural death
    dPdt = params.alpha_p * (1 - (R + P + I + T)/params.K_t) * P ...
        + phi_RP - phi_PI - params.d_p * P;

    % Intermediate exhausted T cells:
    % logistic proliferation + P->I transition
    % - I->T transition - natural death
    dIdt = params.alpha_i * (1 - (R + P + I + T)/params.K_t) * I ...
        + phi_PI - phi_IT - params.d_i * I;

    % Terminal exhausted T cells:
    % logistic proliferation + I->T transition - natural death
    dTdt = params.alpha_t * (1 - (R + P + I + T)/params.K_t) * T ...
        + phi_IT - params.d_t * T;

    % Return column vector
    dydt = [dCdt; dRdt; dPdt; dIdt; dTdt];

end


function phi_RP = Integral_RP(t, params, y0, y_history, dt)
%INTEGRAL_RP Compute the distributed-delay integral for the R->P transition.
%
%   PHI_RP = INTEGRAL_RP(T, PARAMS, Y0, Y_HISTORY, DT) evaluates the
%   convolution integral that governs the R->P transition rate, using
%   a Beta-distributed kernel over the window [0, TAU1].
%
%   Inputs:
%       t          - Current time.
%       params     - Structure of model parameters.
%       y0         - Initial state vector, used before t = 0.
%       y_history  - Matrix of past states, one column per time step.
%       dt         - Time step used to index Y_HISTORY.
%
%   Output:
%       phi_RP     - Scalar transition rate contribution.
%
%   Notes:
%       - The integral is approximated by the trapezoidal rule.
%       - The kernel is a Beta distribution with shape A1, B1 and
%         support [0, TAU1].
%       - The Hill function of C_hist modulates the transition rate.

    integral_value = 0;
    n_points = ceil(params.tau1/dt); % Number of integration points

    for i = 1:n_points
        % Delay variable S goes from 0 to TAU1
        s = (i-1)*params.tau1/(n_points-1);

        % Trapezoidal weights: half weight at both endpoints
        weight = 1;
        if i == 1 || i == n_points
            weight = 0.5;
        end

        % Retrieve the state at time t - s
        if t-s >= 0
            idx = round((t-s)/dt);
            idx = max(1, min(idx, size(y_history,2)));
            history = y_history(:,idx);
            C_hist = history(1);
            R_hist = history(2);
        else
            C_hist = y0(1);
            R_hist = y0(2);
        end

        % Evaluate the Beta-distribution kernel GAMMA_P(S)
        if s == 0 && params.a1 < 1
            gamma_p = 0;
        elseif s == params.tau1 && params.b1 < 1
            gamma_p = 0;
        else
            gamma_p = (1/params.tau1) * ...
                ((s/params.tau1)^(params.a1-1) * (1-s/params.tau1)^(params.b1-1)) / ...
                beta(params.a1, params.b1);
        end

        % Hill function of tumor burden and integrand
        hill = (C_hist^params.n1) / (params.K_P^params.n1 + C_hist^params.n1);
        integral_value = integral_value + weight * gamma_p * hill * R_hist * (params.tau1/(n_points-1));
    end

    % Scale by the maximum transition rate PHI_P
    phi_RP = params.phi_p * integral_value;

end


function phi_PI = Integral_PI(t, params, y0, y_history, dt)
%INTEGRAL_PI Compute the distributed-delay integral for the P->I transition.
%
%   PHI_PI = INTEGRAL_PI(T, PARAMS, Y0, Y_HISTORY, DT) evaluates the
%   convolution integral that governs the P->I transition rate, using
%   a Beta-distributed kernel over the window [0, TAU2].
%
%   Inputs:
%       t          - Current time.
%       params     - Structure of model parameters.
%       y0         - Initial state vector, used before t = 0.
%       y_history  - Matrix of past states, one column per time step.
%       dt         - Time step used to index Y_HISTORY.
%
%   Output:
%       phi_PI     - Scalar transition rate contribution.
%
%   Notes:
%       - The integral is approximated by the trapezoidal rule.
%       - The kernel is a Beta distribution with shape A2, B2 and
%         support [0, TAU2].
%       - The Hill function of C_hist modulates the transition rate.

    integral_value = 0;
    n_points = ceil(params.tau2/dt);

    for i = 1:n_points
        % Delay variable S goes from 0 to TAU2
        s = (i-1)*params.tau2/(n_points-1);

        % Trapezoidal weights: half weight at both endpoints
        weight = 1;
        if i == 1 || i == n_points
            weight = 0.5;
        end

        % Retrieve the state at time t - s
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

        % Evaluate the Beta-distribution kernel GAMMA_I(S)
        if s == 0 && params.a2 < 1
            gamma_i = 0;
        elseif s == params.tau2 && params.b2 < 1
            gamma_i = 0;
        else
            gamma_i = (1/params.tau2) * ...
                ((s/params.tau2)^(params.a2-1) * (1-s/params.tau2)^(params.b2-1)) / ...
                beta(params.a2, params.b2);
        end

        % Hill function of tumor burden and integrand
        hill = (C_hist^params.n2) / (params.K_I^params.n2 + C_hist^params.n2);
        integral_value = integral_value + weight * gamma_i * hill * P_hist * (params.tau2/(n_points-1));
    end

    % Scale by the maximum transition rate PHI_I
    phi_PI = params.phi_i * integral_value;

end


function phi_IT = Integral_IT(t, params, y0, y_history, dt)
%INTEGRAL_IT Compute the distributed-delay integral for the I->T transition.
%
%   PHI_IT = INTEGRAL_IT(T, PARAMS, Y0, Y_HISTORY, DT) evaluates the
%   convolution integral that governs the I->T transition rate, using
%   a Beta-distributed kernel over the window [0, TAU3].
%
%   Inputs:
%       t          - Current time.
%       params     - Structure of model parameters.
%       y0         - Initial state vector, used before t = 0.
%       y_history  - Matrix of past states, one column per time step.
%       dt         - Time step used to index Y_HISTORY.
%
%   Output:
%       phi_IT     - Scalar transition rate contribution.
%
%   Notes:
%       - The integral is approximated by the trapezoidal rule.
%       - The kernel is a Beta distribution with shape A3, B3 and
%         support [0, TAU3].
%       - The Hill function of C_hist modulates the transition rate.

    integral_value = 0;
    n_points = ceil(params.tau3/dt);

    for i = 1:n_points
        % Delay variable S goes from 0 to TAU3
        s = (i-1)*params.tau3/(n_points-1);

        % Trapezoidal weights: half weight at both endpoints
        weight = 1;
        if i == 1 || i == n_points
            weight = 0.5;
        end

        % Retrieve the state at time t - s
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

        % Evaluate the Beta-distribution kernel GAMMA_T(S)
        if s == 0 && params.a3 < 1
            gamma_t = 0;
        elseif s == params.tau3 && params.b3 < 1
            gamma_t = 0;
        else
            gamma_t = (1/params.tau3) * ...
                ((s/params.tau3)^(params.a3-1) * (1-s/params.tau3)^(params.b3-1)) / ...
                beta(params.a3, params.b3);
        end

        % Hill function of tumor burden and integrand
        hill = (C_hist^params.n3) / (params.K_T^params.n3 + C_hist^params.n3);
        integral_value = integral_value + weight * gamma_t * hill * I_hist * (params.tau3/(n_points-1));
    end

    % Scale by the maximum transition rate PHI_T
    phi_IT = params.phi_t * integral_value;

end
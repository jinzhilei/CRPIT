function Result = Method_Solve(tspan, dt, y0, params)
%METHOD_SOLVE Solve the CRPIT ODE system using the 4th-order Runge-Kutta method.
%
%   RESULT = METHOD_SOLVE(TSPAN, DT, Y0, PARAMS) integrates the
%   CRPIT ODE system over the time range TSPAN with fixed step size
%   DT, using the classical 4th-order Runge-Kutta (RK4) scheme.
%
%   Inputs:
%       tspan  - [t_start, t_end] simulation time range [days].
%       dt     - Time step size [days].
%       y0     - Initial state vector (5-by-1 column).
%       params - Structure of model parameters.
%
%   Output:
%       Result - (nt)-by-(1+ny) matrix, where the first column is
%                time and the remaining columns are the state values.
%                Each row corresponds to one time point.
%
%   Notes:
%       - The state history matrix Y_HISTORY stores past states so
%         that distributed-delay terms can be evaluated.
%       - State values are clamped to be non-negative after each step.
%       - The state at time t(i) is stored in Y_HISTORY before the
%         RK4 step, so the delay integrals see the history up to t(i).
%
%   Example:
%       Result = Method_Solve([0, 100], 0.1, y0, params);

    %% Setup time vector
    t = tspan(1):dt:tspan(2);
    nt = length(t);

    %% Preallocate storage
    y_history = zeros(length(y0), nt);  % Each column stores state at a time point
    y_history(:,1) = y0;                % Store initial condition
    result = zeros(nt, length(y0));     % Solution matrix
    result(1,:) = y0';

    %% RK4 integration loop
    for i = 1:nt-1
        current_t = t(i);
        current_y = result(i,:)';

        % Store current state in history (before updating)
        y_history(:,i) = current_y;

        % RK4 integration step
        y_next = RK4_step(current_t, current_y, dt, params, y0, y_history);

        % Ensure non-negative values
        result(i+1,:) = max(y_next', 0);
    end

    %% Combine time and solution
    Result = [t', result];

end


function y_next = RK4_step(t, y, dt, params, y0, y_history)
%RK4_STEP Perform one classical 4th-order Runge-Kutta step.
%
%   Y_NEXT = RK4_STEP(T, Y, DT, PARAMS, Y0, Y_HISTORY) advances the
%   state Y from time T to T + DT using a single RK4 step, where the
%   right-hand side is provided by MODEL_CRPIT.
%
%   Inputs:
%       t          - Current time.
%       y          - Current state vector (5-by-1 column).
%       dt         - Time step size [days].
%       params     - Structure of model parameters.
%       y0         - Initial state vector, used before t = 0.
%       y_history  - Matrix of past states, one column per time point.
%
%   Output:
%       y_next     - State vector after advancing by DT (5-by-1 column).
%
%   Notes:
%       - The four stages K1, K2, K3, K4 follow the standard RK4
%         combination: y + (dt/6) * (k1 + 2*k2 + 2*k3 + k4).
%       - All stages share the same Y_HISTORY, since the delay terms
%         only depend on past states up to the current time.

    % Stage 1: slope at the start of the step
    k1 = Model_CRPIT(t, y, params, y0, y_history, dt);

    % Stage 2: slope at the midpoint, using k1 for the state estimate
    k2 = Model_CRPIT(t + dt/2, y + k1 * (dt/2), params, y0, y_history, dt);

    % Stage 3: slope at the midpoint, using k2 for the state estimate
    k3 = Model_CRPIT(t + dt/2, y + k2 * (dt/2), params, y0, y_history, dt);

    % Stage 4: slope at the end of the step, using k3 for the state estimate
    k4 = Model_CRPIT(t + dt, y + k3 * dt, params, y0, y_history, dt);

    % Weighted combination of the four stages
    y_next = y + (dt/6) * (k1 + 2*k2 + 2*k3 + k4);
end
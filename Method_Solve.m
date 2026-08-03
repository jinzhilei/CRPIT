function Result = Method_Solve(tspan, dt, y0, params)
% METHOD_SOLVE  Solves the ODE system with distributed delays using RK4.
%   This function integrates the model equations defined in Model_CRPIT
%   using a fixed-step 4th-order Runge-Kutta (RK4) method. The integration
%   stores a complete history of the state vector at each time step to
%   enable evaluation of the distributed delay integrals, which depend on
%   historical states.
%
%   The history is stored in the matrix y_history, where each column
%   corresponds to the state at a specific time point (starting from t=0
%   with step dt). The delay integrals in Model_CRPIT access this history
%   via interpolation (nearest-neighbor indexing using round).
%
%   Inputs:
%       tspan  - [t_start, t_end] simulation time range [days]
%       dt     - fixed time step size [days] (must be small enough for
%                accurate delay integration and stability)
%       y0     - initial state vector (5x1) [C, R, P, I, T]
%       params - parameter structure (global model parameters)
%
%   Output:
%       Result - (nt x 6) matrix, where first column is time and columns
%                2-6 are the state variables [C, R, P, I, T] at each time.
%
%   Note: A simple non-negativity clamp is applied after each step to
%   prevent biologically unrealistic negative values.

%% ------------------- 1. TIME VECTOR SETUP --------------------------------
% Generate the discrete time grid from t_start to t_end with step dt.
t = tspan(1):dt:tspan(2);
nt = length(t);   % total number of time points

%% ------------------- 2. MEMORY ALLOCATION --------------------------------
% y_history stores all past states for the delay integrals.
% Each column is the state vector at time t(i), i.e., y_history(:,i).
y_history = zeros(length(y0), nt);
y_history(:,1) = y0;   % initial condition

% result matrix stores the solution for output.
result = zeros(nt, length(y0));
result(1,:) = y0';

%% ------------------- 3. RK4 INTEGRATION LOOP ----------------------------
for i = 1:nt-1
    current_t = t(i);
    current_y = result(i,:)';

    % Store the current state into history before advancing.
    % This ensures that when evaluating the derivative at t+dt/2 or t+dt,
    % the history up to current_t is available.
    y_history(:,i) = current_y;

    % Perform one RK4 step to compute the next state.
    y_next = RK4_step(current_t, current_y, dt, params, y0, y_history);

    % Clamp negative values to zero (biological feasibility).
    result(i+1,:) = max(y_next', 0);
end

%% ------------------- 4. COMBINE TIME AND SOLUTION -----------------------
% Return a matrix where the first column is time, followed by states.
Result = [t', result];

end   % end of Method_Solve


% =========================================================================
% SUB-FUNCTION: RK4_step
%   Performs a single 4th-order Runge-Kutta integration step.
%
%   The derivative function Model_CRPIT is evaluated at four intermediate
%   points: t, t+dt/2 (twice), and t+dt. The historical data (y_history)
%   is passed unchanged; the derivative function will access it to compute
%   the delay integrals. Note that for evaluations at t+dt/2 and t+dt,
%   the current 'y' extrapolations are used as the state, but the history
%   remains fixed (since those times are in the future and have not yet
%   been stored). This is a standard approach when using a fixed history
%   within an RK step (i.e., a "frozen" history approximation).
%
%   Inputs:
%       t         - current time [days]
%       y         - current state vector (column)
%       dt        - step size [days]
%       params    - parameter structure
%       y0        - initial condition (for extrapolation before t=0)
%       y_history - full history matrix (columns = states at past times)
%
%   Output:
%       y_next    - state at t+dt (column vector)
% =========================================================================
function y_next = RK4_step(t, y, dt, params, y0, y_history)

% Evaluate the derivative at the beginning of the interval.
k1 = Model_CRPIT(t, y, params, y0, y_history, dt);

% Evaluate at the midpoint using k1.
k2 = Model_CRPIT(t + dt/2, y + k1 * (dt/2), params, y0, y_history, dt);

% Evaluate at the midpoint again using k2.
k3 = Model_CRPIT(t + dt/2, y + k2 * (dt/2), params, y0, y_history, dt);

% Evaluate at the end of the interval using k3.
k4 = Model_CRPIT(t + dt, y + k3 * dt, params, y0, y_history, dt);

% Compute the weighted average of the slopes to obtain the next state.
y_next = y + (dt/6) * (k1 + 2*k2 + 2*k3 + k4);

end
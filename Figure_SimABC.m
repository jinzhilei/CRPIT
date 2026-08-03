%% Model Calibration and Validation: Comparing ABC-SMC Results with Experimental Data
% =========================================================================
% SCRIPT:  Model Calibration and Validation
%
% PURPOSE:
%   This script loads simulation results from three treatment conditions
%   (Control = P1, Anti‑PD‑1 = P2, Anti‑PD‑1+Anti‑CTLA‑4 = P3) generated
%   by the ABC‑SMC inference. It computes summary statistics (mean and
%   5th–95th percentile intervals) for tumour volume and T‑cell subset
%   proportions, then plots these against experimental data with error bars.
%   The coefficient of determination (R²) is calculated for each fit.
%
% INPUT DATA:
%   - Population dynamics files: 
%       ./Data/PopDynamics/C_VP_P*.mat (tumour volume)
%       ./Data/PopDynamics/P_VP_P1.mat, I_VP_P1.mat, T_VP_P1.mat 
%         (proportions for the Control condition only)
%   - Each file contains a matrix with rows = time points (t = 0:0.01:25)
%     and columns = independent simulation runs (100 runs).
%
% EXPERIMENTAL DATA (from literature):
%   - Tumour volume: Control, Anti‑PD‑1, Combination (6 time points each)
%   - T cell subset proportions (P, I, T) for Control (5 time points)
%   - Error bars represent standard deviations or confidence intervals.
%
% OUTPUT:
%   - A 2×3 figure (6 subplots):
%       Row 1: tumour volume over time for the three conditions.
%       Row 2: proportions of P, I, T exhausted subsets (Control only).
%   - Each subplot includes the ABC‑SMC ensemble mean, 90% central interval
%     (5th–95th percentiles), experimental data with error bars, and R² value.
%
% DEPENDENCIES:
%   - Method_R2.m (custom function for R² calculation)
%   - Statistics and Machine Learning Toolbox (for prctile)
% =========================================================================

%% 1. LOAD SIMULATION DATA FOR ALL CONDITIONS
% Load tumour volume time series for conditions P1 (Control), P2 (Anti‑PD‑1),
% and P3 (Combination therapy). Each variable is a matrix (2501 × 100).
C_VP_P1 = cell2mat(struct2cell(load('./Data/PopDynamics/C_VP_P1.mat')));
C_VP_P2 = cell2mat(struct2cell(load('./Data/PopDynamics/C_VP_P2.mat')));
C_VP_P3 = cell2mat(struct2cell(load('./Data/PopDynamics/C_VP_P3.mat')));

% Load T‑cell subset proportions for the Control condition (P, I, T).
% These are absolute cell counts; we will convert them to proportions later.
P_VP_P1 = cell2mat(struct2cell(load('./Data/PopDynamics/P_VP_P1.mat')));
I_VP_P1 = cell2mat(struct2cell(load('./Data/PopDynamics/I_VP_P1.mat')));
T_VP_P1 = cell2mat(struct2cell(load('./Data/PopDynamics/T_VP_P1.mat')));

%% 2. COMPUTE PROPORTIONS OF EXHAUSTED SUBSETS (Control only)
% Total exhausted population = P + I + T.
All_VP = P_VP_P1 + I_VP_P1 + T_VP_P1;

% Normalise to obtain proportions (each column sums to 1).
P_VP_P1 = P_VP_P1 ./ All_VP;
I_VP_P1 = I_VP_P1 ./ All_VP;
T_VP_P1 = T_VP_P1 ./ All_VP;

% Remove initial transient artefacts by replacing the first few time points
% with the values at a slightly later time (to avoid division‑by‑zero effects
% or unrealistic early spikes). The specific indices (3,4,5) are chosen based
% on the data characteristics.
P_VP_P1(1:2, :) = repmat(P_VP_P1(3, :), 2, 1);
I_VP_P1(1:3, :) = repmat(I_VP_P1(4, :), 3, 1);
T_VP_P1(1:4, :) = repmat(T_VP_P1(5, :), 4, 1);

%% 3. DEFINE EXPERIMENTAL DATA (with error bars)
% Time points for tumour volume measurements (6, 9, 12, 15, 18 days).
C_time = [6 9 12 15 18];

% --- Tumour volume (mm³) ---
% Control group
y_control = [32 100 362 592 1078];
yneg_control = [26 40 120 162 260];   % lower error
ypos_control = [26 40 120 162 260];   % upper error

% Anti‑PD‑1 group
y_antipd1 = [41.5 89.6 137.8 172 353];
yneg_antipd1 = [0 0 37.5 77 206];
ypos_antipd1 = [0 0 37.5 77 206];

% Anti‑PD‑1 + Anti‑CTLA‑4 group
y_antipd1ctla4 = [41.5 89.6 112 112 231];
yneg_antipd1ctla4 = [0 0 0 0 104];
ypos_antipd1ctla4 = [0 0 0 0 104];

% --- T cell subset proportions (Control group) ---
% Time points: 9, 12, 15, 18, 21 days.
T_time = [9 12 15 18 21];

% Progenitor (P)
y_p_control = [72 43.44 29.73 25.18 15.34] ./ 100;
yneg_p_control = [3.26 7.36 3.73 8.92 2.71] ./ 100;
ypos_p_control = [3.26 7.36 3.73 8.92 2.71] ./ 100;

% Intermediate (I)
y_i_control = [26.38 35.24 31.12 17.03 17.85] ./ 100;
yneg_i_control = [1.36 4.21 2.66 1.84 1.62] ./ 100;
ypos_i_control = [1.36 4.21 2.66 1.84 1.62] ./ 100;

% Terminal (T)
y_t_control = [1.36 21.30 39.17 57.83 66.82] ./ 100;
yneg_t_control = [0.27 9.73 5.33 11.08 3.79] ./ 100;
ypos_t_control = [0.27 9.73 5.33 11.08 3.79] ./ 100;

%% 4. PLOTTING PARAMETERS AND PRELIMINARY SETUP
LineWidth = 1.5;          % line width for curves
FontSize = 10;            % font size for axes and labels
MarkerSize = 4.5;         % size of errorbar markers

% Time vector (matching simulation output, 0:0.01:25 days)
t = 0:0.01:25;
n = size(C_VP_P1, 2);     % number of simulations (100)
conversion = 6.95e-6;     % convert cell count to mm³ (1 cell ≈ 6.95e-6 mm³)

% Indices in the simulation time series corresponding to experimental time points.
% Since dt = 0.01, index = time*100 + 1 (MATLAB 1‑based indexing).
idx_C = C_time * 100 + 1;
idx_T = T_time * 100 + 1;

% Position for R² text annotation (normalised coordinates within each subplot).
x_state = 0.05;
y_state = 0.4;

%% 5. COMPUTE SUMMARY STATISTICS FOR EACH CONDITION
% For tumour volume: convert to mm³, then compute mean and 5th/95th percentiles.
C_mean_P1 = conversion * mean(C_VP_P1, 2)';
C_low_P1  = conversion * prctile(C_VP_P1, 5, 2)';
C_high_P1 = conversion * prctile(C_VP_P1, 95, 2)';

C_mean_P2 = conversion * mean(C_VP_P2, 2)';
C_low_P2  = conversion * prctile(C_VP_P2, 5, 2)';
C_high_P2 = conversion * prctile(C_VP_P2, 95, 2)';

C_mean_P3 = conversion * mean(C_VP_P3, 2)';
C_low_P3  = conversion * prctile(C_VP_P3, 5, 2)';
C_high_P3 = conversion * prctile(C_VP_P3, 95, 2)';

% For T‑cell subset proportions (Control only): mean and percentiles.
P_mean = mean(P_VP_P1, 2)';
P_low  = prctile(P_VP_P1, 5, 2)';
P_high = prctile(P_VP_P1, 95, 2)';

I_mean = mean(I_VP_P1, 2)';
I_low  = prctile(I_VP_P1, 5, 2)';
I_high = prctile(I_VP_P1, 95, 2)';

T_mean = mean(T_VP_P1, 2)';
T_low  = prctile(T_VP_P1, 5, 2)';
T_high = prctile(T_VP_P1, 95, 2)';

%% 6. GENERATE FIGURE (2 rows × 3 columns)
figure()

% ---- Subplot 1: Tumour volume – Control (P1) ----
subplot(2,3,1)
hold on; grid on; box on;
% 90% central interval (shaded area)
p1 = fill([t flip(t)], [C_low_P1 flip(C_high_P1)], [0 87 202]./255, ...
    'EdgeColor', '#0057ca', 'FaceAlpha', 0.3);
% Ensemble mean curve
p2 = plot(t, C_mean_P1, '-', 'Color', '#0057ca', 'LineWidth', LineWidth);
% Experimental data with error bars
p3 = errorbar(C_time, y_control, yneg_control, ypos_control, 'o', ...
    'linewidth', LineWidth, 'Color', '#0057ca', ...
    'MarkerSize', MarkerSize, 'MarkerEdgeColor', '#0057ca', ...
    'MarkerFaceColor', '#0057ca');
% Compute and display R²
R2 = Method_R2(y_control, C_mean_P1(idx_C));
text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', '#0057ca', 'FontSize', FontSize, 'FontWeight', 'bold');
set(gca, 'XLim', [0,20], 'YLim', [0,2000], 'title', text('String', 'Control'), ...
    'XLabel', text('String', 'Time (days)'), 'YLabel', text('String', 'Tumor volume (mm^3)'), ...
    'FontSize', FontSize, 'FontName', 'Arial');
legend([p1, p2, p3], {'90% central interval', 'ABC-SMC average', 'Experimental data'}, ...
        'FontSize', FontSize-1, 'Location', 'northwest', 'Box', 'off');

% ---- Subplot 2: Tumour volume – Anti‑PD‑1 (P2) ----
subplot(2,3,2)
hold on; grid on; box on;
p1 = fill([t flip(t)], [C_low_P2 flip(C_high_P2)], [8 134 233]./255, ...
    'EdgeColor', '#0886e9', 'FaceAlpha', 0.3);
p2 = plot(t, C_mean_P2, '-', 'Color', '#0886e9', 'LineWidth', LineWidth);
p3 = errorbar(C_time, y_antipd1, yneg_antipd1, ypos_antipd1, 'o', ...
    'linewidth', LineWidth, 'Color', '#0886e9', ...
    'MarkerSize', MarkerSize, 'MarkerEdgeColor', '#0886e9', ...
    'MarkerFaceColor', '#0886e9');
R2 = Method_R2(y_antipd1, C_mean_P2(idx_C));
text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', '#0886e9', 'FontSize', FontSize, 'FontWeight', 'bold');
set(gca, 'XLim', [0,20], 'YLim', [0,2000], 'title', text('String', 'Anti-PD-1'), ...
    'XLabel', text('String', 'Time (days)'), 'YLabel', text('String', 'Tumor volume (mm^3)'), ...
    'FontSize', FontSize, 'FontName', 'Arial');
legend([p1, p2, p3], {'90% central interval', 'ABC-SMC average', 'Experimental data'}, ...
        'FontSize', FontSize-1, 'Location', 'northwest', 'Box', 'off');

% ---- Subplot 3: Tumour volume – Combination (P3) ----
subplot(2,3,3)
hold on; grid on; box on;
p1 = fill([t flip(t)], [C_low_P3 flip(C_high_P3)], [113 203 255]./255, ...
    'EdgeColor', '#71cbff', 'FaceAlpha', 0.3);
p2 = plot(t, C_mean_P3, '-', 'Color', '#71cbff', 'LineWidth', LineWidth);
p3 = errorbar(C_time, y_antipd1ctla4, yneg_antipd1ctla4, ypos_antipd1ctla4, 'o', ...
    'linewidth', LineWidth, 'Color', '#71cbff', ...
    'MarkerSize', MarkerSize, 'MarkerEdgeColor', '#71cbff', ...
    'MarkerFaceColor', '#71cbff');
R2 = Method_R2(y_antipd1ctla4, C_mean_P3(idx_C));
text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', '#71cbff', 'FontSize', FontSize, 'FontWeight', 'bold');
set(gca, 'XLim', [0,20], 'YLim', [0,2000], 'title', text('String', 'Anti-PD-1+Anti-CTLA-4'), ...
    'XLabel', text('String', 'Time (days)'), 'YLabel', text('String', 'Tumor volume (mm^3)'), ...
    'FontSize', FontSize, 'FontName', 'Arial');
legend([p1, p2, p3], {'90% central interval', 'ABC-SMC average', 'Experimental data'}, ...
        'FontSize', FontSize-1, 'Location', 'northwest', 'Box', 'off');

% ---- Subplot 4: Progenitor (P) proportion – Control ----
subplot(2,3,4)
hold on; grid on; box on;
p1 = fill([t flip(t)], [P_low flip(P_high)], [253 179 56]./255, ...
    'EdgeColor', '#fdb338', 'FaceAlpha', 0.3);
p2 = plot(t, P_mean, '-', 'Color', '#fdb338', 'LineWidth', LineWidth);
p3 = errorbar(T_time, y_p_control, yneg_p_control, ypos_p_control, 'o', ...
    'linewidth', LineWidth, 'Color', '#fdb338', ...
    'MarkerSize', MarkerSize, 'MarkerEdgeColor', '#fdb338', ...
    'MarkerFaceColor', '#fdb338');
R2 = Method_R2(y_p_control, P_mean(idx_T));
text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', '#fdb338', 'FontSize', FontSize, 'FontWeight', 'bold');
set(gca, 'XLim', [0,25], 'YLim', [0,1], ...
    'XLabel', text('String', 'Time (days)'), ...
    'YLabel', text('String', {strcat('Progenitor exhaustion T cells'),'ratio in exhausted T cells'}), ...
    'FontSize', FontSize, 'FontName', 'Arial');
legend([p1, p2, p3], {'90% central interval', 'ABC-SMC average', 'Experimental data'}, ...
        'FontSize', FontSize-3, 'Location', 'northeast', 'Box', 'off');

% ---- Subplot 5: Intermediate (I) proportion – Control ----
subplot(2,3,5)
hold on; grid on; box on;
p1 = fill([t flip(t)], [I_low flip(I_high)], [242 104 73]./255, ...
    'EdgeColor', '#f26849', 'FaceAlpha', 0.3);
p2 = plot(t, I_mean, '-', 'Color', '#f26849', 'LineWidth', LineWidth);
p3 = errorbar(T_time, y_i_control, yneg_i_control, ypos_i_control, 'o', ...
    'linewidth', LineWidth, 'Color', '#f26849', ...
    'MarkerSize', MarkerSize, 'MarkerEdgeColor', '#f26849', ...
    'MarkerFaceColor', '#f26849');
R2 = Method_R2(y_i_control, I_mean(idx_T));
text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', '#f26849', 'FontSize', FontSize, 'FontWeight', 'bold');
set(gca, 'XLim', [0,25], 'YLim', [0,1], ...
    'XLabel', text('String', 'Time (days)'), ...
    'YLabel', text('String', {strcat('Intermediate exhaustion T cells'), 'ratio in exhausted T cells'}), ...
    'FontSize', FontSize, 'FontName', 'Arial');
legend([p1, p2, p3], {'90% central interval', 'ABC-SMC average', 'Experimental data'}, ...
        'FontSize', FontSize-3, 'Location', 'northwest', 'Box', 'off');

% ---- Subplot 6: Terminal (T) proportion – Control ----
subplot(2,3,6)
hold on; grid on; box on;
p1 = fill([t flip(t)], [T_low flip(T_high)], [206 3 0]./255, ...
    'EdgeColor', '#ce0300', 'FaceAlpha', 0.3);
p2 = plot(t, T_mean, '-', 'Color', '#ce0300', 'LineWidth', LineWidth);
p3 = errorbar(T_time, y_t_control, yneg_t_control, ypos_t_control, 'o', ...
    'linewidth', LineWidth, 'Color', '#ce0300', ...
    'MarkerSize', MarkerSize, 'MarkerEdgeColor', '#ce0300', ...
    'MarkerFaceColor', '#ce0300');
R2 = Method_R2(y_t_control, T_mean(idx_T));
text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', '#ce0300', 'FontSize', FontSize, 'FontWeight', 'bold');
set(gca, 'XLim', [0,25], 'YLim', [0,1], ...
    'XLabel', text('String', 'Time (days)'), ...
    'YLabel', text('String', {strcat('Terminal exhaustion T cells'), 'ratio in exhausted T cells'}), ...
    'FontSize', FontSize, 'FontName', 'Arial');
legend([p1, p2, p3], {'90% central interval', 'ABC-SMC average', 'Experimental data'}, ...
        'FontSize', FontSize-3, 'Location', 'northwest', 'Box', 'off');
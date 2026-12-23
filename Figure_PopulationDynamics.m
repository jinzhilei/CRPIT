%% Population Dynamics: Model vs Experimental Data
% Load ABC-SMC simulation results and experimental data, then plot a
% 2x3 grid comparing model predictions with measurements.
%
% Top row    : tumor volume (control, anti-PD-1, anti-PD-1+anti-CTLA-4)
% Bottom row : proportions of exhausted T cells (P, I, T)
%
% Data files : ./Data/PopDynamics/*.mat
%              Rows = time points, columns = posterior samples.

%% 1. Load ABC-SMC simulation data
% Each .mat file -> struct -> numeric matrix via struct2cell + cell2mat.
% Rows = time points, columns = posterior samples.
C_VP_P1 = cell2mat(struct2cell(load('./Data/PopDynamics/C_VP_P1.mat')));
C_VP_P2 = cell2mat(struct2cell(load('./Data/PopDynamics/C_VP_P2.mat')));
C_VP_P3 = cell2mat(struct2cell(load('./Data/PopDynamics/C_VP_P3.mat')));
P_VP_P1 = cell2mat(struct2cell(load('./Data/PopDynamics/P_VP_P1.mat')));
I_VP_P1 = cell2mat(struct2cell(load('./Data/PopDynamics/I_VP_P1.mat')));
T_VP_P1 = cell2mat(struct2cell(load('./Data/PopDynamics/T_VP_P1.mat')));

%% 2. Normalize T-cell proportions and fix early-time artifacts
% (a) Total exhausted T cells per time point and sample.
All_VP = P_VP_P1 + I_VP_P1 + T_VP_P1;

% (b) Convert counts to proportions (each row sums to 1).
P_VP_P1 = P_VP_P1 ./ All_VP;
I_VP_P1 = I_VP_P1 ./ All_VP;
T_VP_P1 = T_VP_P1 ./ All_VP;

% (c) Replace unstable early-time rows with a later stable row.
%     P: rows 1-2 <- row 3;  I: rows 1-3 <- row 4;  T: rows 1-4 <- row 5
P_VP_P1(1:2, :) = repmat(P_VP_P1(3, :), 2, 1);
I_VP_P1(1:3, :) = repmat(I_VP_P1(4, :), 3, 1);
T_VP_P1(1:4, :) = repmat(T_VP_P1(5, :), 4, 1);

%% 3. Experimental data
% --- Tumor volume (mm^3) ---
C_time           = [6 9 12 15 18];          % Time points (days)
y_control        = [32 100 362 592 1078];   % Mean tumor volume (mm^3)
yneg_control     = [26 40 120 162 260];     % Lower error bar
ypos_control     = [26 40 120 162 260];     % Upper error bar

y_antipd1        = [41.5 89.6 137.8 172 353];
yneg_antipd1     = [0 0 37.5 77 206];
ypos_antipd1     = [0 0 37.5 77 206];

y_antipd1ctla4      = [41.5 89.6 112 112 231];
yneg_antipd1ctla4   = [0 0 0 0 104];
ypos_antipd1ctla4   = [0 0 0 0 104];

% --- T-cell subset proportions (control group, days 9-21) ---
T_time = [9 12 15 18 21];

% Progenitor (P)
y_p_control     = [72 43.44 29.73 25.18 15.34] ./ 100;
yneg_p_control  = [3.26 7.36 3.73 8.92 2.71] ./ 100;
ypos_p_control  = [3.26 7.36 3.73 8.92 2.71] ./ 100;

% Intermediate (I)
y_i_control     = [26.38 35.24 31.12 17.03 17.85] ./ 100;
yneg_i_control  = [1.36 4.21 2.66 1.84 1.62] ./ 100;
ypos_i_control  = [1.36 4.21 2.66 1.84 1.62] ./ 100;

% Terminal (T)
y_t_control     = [1.36 21.30 39.17 57.83 66.82] ./ 100;
yneg_t_control  = [0.27 9.73 5.33 11.08 3.79] ./ 100;
ypos_t_control  = [0.27 9.73 5.33 11.08 3.79] ./ 100;

%% 4. Plotting style
LineWidth  = 1.5;                  % Line width for curves and error bars
FontSize   = 10;                   % Font size for axes labels and ticks
MarkerSize = 4.5;                  % Marker size for experimental points

%% 5. Summary statistics
% Time vector and index mapping (t has step 0.01 day).
t = 0:0.01:25;
n = size(C_VP_P1, 2);              % Number of posterior samples
conversion = 6.95e-6;              % cells -> mm^3

% Index of experimental time points inside the dense time vector t.
idx_C = C_time * 100 + 1;
idx_T = T_time * 100 + 1;

% Position of the R^2 text (normalized axes coordinates).
x_state = 0.05;
y_state = 0.4;

% Tumor volume: mean and 5%-95% percentile band (in mm^3).
C_mean_P1 = conversion * mean(C_VP_P1, 2)';
C_low_P1  = conversion * prctile(C_VP_P1, 5, 2)';
C_high_P1 = conversion * prctile(C_VP_P1, 95, 2)';

C_mean_P2 = conversion * mean(C_VP_P2, 2)';
C_low_P2  = conversion * prctile(C_VP_P2, 5, 2)';
C_high_P2 = conversion * prctile(C_VP_P2, 95, 2)';

C_mean_P3 = conversion * mean(C_VP_P3, 2)';
C_low_P3  = conversion * prctile(C_VP_P3, 5, 2)';
C_high_P3 = conversion * prctile(C_VP_P3, 95, 2)';

% T-cell proportions: mean and 5%-95% percentile band (already in [0, 1]).
P_mean = mean(P_VP_P1, 2)';
P_low  = prctile(P_VP_P1, 5, 2)';
P_high = prctile(P_VP_P1, 95, 2)';

I_mean = mean(I_VP_P1, 2)';
I_low  = prctile(I_VP_P1, 5, 2)';
I_high = prctile(I_VP_P1, 95, 2)';

T_mean = mean(T_VP_P1, 2)';
T_low  = prctile(T_VP_P1, 5, 2)';
T_high = prctile(T_VP_P1, 95, 2)';

%% 6. Plot 2x3 grid
% Each subplot: credible band (p1), model mean (p2), experimental (p3).
% R^2 is printed inside each subplot.
figure('unit', 'centimeters', 'position', [2 2 28 14])

% --- 6.1 Tumor volume: Control (#0057ca) ---
subplot(2,3,1)
hold on; grid on; box on;

% credible band
p1 = fill([t flip(t)], [C_low_P1 flip(C_high_P1)], [0 87 202]./255, ...
    'EdgeColor', '#0057ca', 'FaceAlpha', 0.3);

% model mean
p2 = plot(t, C_mean_P1, '-', 'Color', '#0057ca', 'LineWidth', LineWidth);

% experimental data
p3 = errorbar(C_time, y_control, yneg_control, ypos_control, 'o', ...
    'linewidth', LineWidth, 'Color', '#0057ca', ...
    'MarkerSize', MarkerSize, 'MarkerEdgeColor', '#0057ca', ...
    'MarkerFaceColor', '#0057ca');

% R^2
R2 = Method_R2(y_control, C_mean_P1(idx_C));
text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', '#0057ca', 'FontSize', FontSize, 'FontWeight', 'bold');

% axes settings
set(gca, 'XLim', [0,20], 'YLim', [0,2000], 'title', text('String', 'Control'), ...
    'XLabel', text('String', 'Time (days)'), 'YLabel', text('String', 'Tumor volume (mm^3)'), ...
    'FontSize', FontSize, 'FontName', 'Arial');

% legend
legend([p1, p2, p3], {'90% central interval', 'ABC-SMC average', 'Experimental data'}, ...
        'FontSize', FontSize-1, 'Location', 'northwest', 'Box', 'off');

% --- 6.2 Tumor volume: Anti-PD-1 (#0886e9) ---
subplot(2,3,2)
hold on; grid on; box on;

% credible band
p1 = fill([t flip(t)], [C_low_P2 flip(C_high_P2)], [8 134 233]./255, ...
    'EdgeColor', '#0886e9', 'FaceAlpha', 0.3);

% model mean
p2 = plot(t, C_mean_P2, '-', 'Color', '#0886e9', 'LineWidth', LineWidth);

% experimental data
p3 = errorbar(C_time, y_antipd1, yneg_antipd1, ypos_antipd1, 'o', ...
    'linewidth', LineWidth, 'Color', '#0886e9', ...
    'MarkerSize', MarkerSize, 'MarkerEdgeColor', '#0886e9', ...
    'MarkerFaceColor', '#0886e9');

% R^2
R2 = Method_R2(y_antipd1, C_mean_P2(idx_C));
text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', '#0886e9', 'FontSize', FontSize, 'FontWeight', 'bold');

% axes settings
set(gca, 'XLim', [0,20], 'YLim', [0,2000], 'title', text('String', 'Anti-PD-1'), ...
    'XLabel', text('String', 'Time (days)'), 'YLabel', text('String', 'Tumor volume (mm^3)'), ...
    'FontSize', FontSize, 'FontName', 'Arial');

% legend
legend([p1, p2, p3], {'90% central interval', 'ABC-SMC average', 'Experimental data'}, ...
        'FontSize', FontSize-1, 'Location', 'northwest', 'Box', 'off');

% --- 6.3 Tumor volume: Anti-PD-1 + Anti-CTLA-4 (#71cbff) ---
subplot(2,3,3)
hold on; grid on; box on;

% credible band
p1 = fill([t flip(t)], [C_low_P3 flip(C_high_P3)], [113 203 255]./255, ...
    'EdgeColor', '#71cbff', 'FaceAlpha', 0.3);

% model mean
p2 = plot(t, C_mean_P3, '-', 'Color', '#71cbff', 'LineWidth', LineWidth);

% experimental data
p3 = errorbar(C_time, y_antipd1ctla4, yneg_antipd1ctla4, ypos_antipd1ctla4, 'o', ...
    'linewidth', LineWidth, 'Color', '#71cbff', ...
    'MarkerSize', MarkerSize, 'MarkerEdgeColor', '#71cbff', ...
    'MarkerFaceColor', '#71cbff');

% R^2
R2 = Method_R2(y_antipd1ctla4, C_mean_P3(idx_C));
text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', '#71cbff', 'FontSize', FontSize, 'FontWeight', 'bold');

% axes settings
set(gca, 'XLim', [0,20], 'YLim', [0,2000], 'title', text('String', 'Anti-PD-1+Anti-CTLA-4'), ...
    'XLabel', text('String', 'Time (days)'), 'YLabel', text('String', 'Tumor volume (mm^3)'), ...
    'FontSize', FontSize, 'FontName', 'Arial');

% legend
legend([p1, p2, p3], {'90% central interval', 'ABC-SMC average', 'Experimental data'}, ...
        'FontSize', FontSize-1, 'Location', 'northwest', 'Box', 'off');

% --- 6.4 Progenitor exhausted T-cell proportion (#fdb338) ---
subplot(2,3,4)
hold on; grid on; box on;

% credible band
p1 = fill([t flip(t)], [P_low flip(P_high)], [253 179 56]./255, ...
    'EdgeColor', '#fdb338', 'FaceAlpha', 0.3);

% model mean
p2 = plot(t, P_mean, '-', 'Color', '#fdb338', 'LineWidth', LineWidth);

% experimental data
p3 = errorbar(T_time, y_p_control, yneg_p_control, ypos_p_control, 'o', ...
    'linewidth', LineWidth, 'Color', '#fdb338', ...
    'MarkerSize', MarkerSize, 'MarkerEdgeColor', '#fdb338', ...
    'MarkerFaceColor', '#fdb338');

% R^2
R2 = Method_R2(y_p_control, P_mean(idx_T));
text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', '#fdb338', 'FontSize', FontSize, 'FontWeight', 'bold');

% axes settings (two-line Y label)
set(gca, 'XLim', [0,25], 'YLim', [0,1], ...
    'XLabel', text('String', 'Time (days)'), ...
    'YLabel', text('String', {strcat('Progenitor exhaustion T cells'),'ratio in exhausted T cells'}), ...
    'FontSize', FontSize, 'FontName', 'Arial');

% legend
legend([p1, p2, p3], {'90% central interval', 'ABC-SMC average', 'Experimental data'}, ...
        'FontSize', FontSize-3, 'Location', 'northeast', 'Box', 'off');

% --- 6.5 Intermediate exhausted T-cell proportion (#f26849) ---
subplot(2,3,5)
hold on; grid on; box on;

% credible band
p1 = fill([t flip(t)], [I_low flip(I_high)], [242 104 73]./255, ...
    'EdgeColor', '#f26849', 'FaceAlpha', 0.3);

% model mean
p2 = plot(t, I_mean, '-', 'Color', '#f26849', 'LineWidth', LineWidth);

% experimental data
p3 = errorbar(T_time, y_i_control, yneg_i_control, ypos_i_control, 'o', ...
    'linewidth', LineWidth, 'Color', '#f26849', ...
    'MarkerSize', MarkerSize, 'MarkerEdgeColor', '#f26849', ...
    'MarkerFaceColor', '#f26849');

% R^2
R2 = Method_R2(y_i_control, I_mean(idx_T));
text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', '#f26849', 'FontSize', FontSize, 'FontWeight', 'bold');

% axes settings (two-line Y label)
set(gca, 'XLim', [0,25], 'YLim', [0,1], ...
    'XLabel', text('String', 'Time (days)'), ...
    'YLabel', text('String', {strcat('Intermediate exhaustion T cells'), 'ratio in exhausted T cells'}), ...
    'FontSize', FontSize, 'FontName', 'Arial');

% legend
legend([p1, p2, p3], {'90% central interval', 'ABC-SMC average', 'Experimental data'}, ...
        'FontSize', FontSize-3, 'Location', 'northwest', 'Box', 'off');

% --- 6.6 Terminal exhausted T-cell proportion (#ce0300) ---
subplot(2,3,6)
hold on; grid on; box on;

% credible band
p1 = fill([t flip(t)], [T_low flip(T_high)], [206 3 0]./255, ...
    'EdgeColor', '#ce0300', 'FaceAlpha', 0.3);

% model mean
p2 = plot(t, T_mean, '-', 'Color', '#ce0300', 'LineWidth', LineWidth);

% experimental data
p3 = errorbar(T_time, y_t_control, yneg_t_control, ypos_t_control, 'o', ...
    'linewidth', LineWidth, 'Color', '#ce0300', ...
    'MarkerSize', MarkerSize, 'MarkerEdgeColor', '#ce0300', ...
    'MarkerFaceColor', '#ce0300');

% R^2
R2 = Method_R2(y_t_control, T_mean(idx_T));
text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', '#ce0300', 'FontSize', FontSize, 'FontWeight', 'bold');

% axes settings (two-line Y label)
set(gca, 'XLim', [0,25], 'YLim', [0,1], ...
    'XLabel', text('String', 'Time (days)'), ...
    'YLabel', text('String', {strcat('Terminal exhaustion T cells'), 'ratio in exhausted T cells'}), ...
    'FontSize', FontSize, 'FontName', 'Arial');

% legend
legend([p1, p2, p3], {'90% central interval', 'ABC-SMC average', 'Experimental data'}, ...
        'FontSize', FontSize-3, 'Location', 'northwest', 'Box', 'off');
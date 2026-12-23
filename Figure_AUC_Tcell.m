%% Data Processing and Visualization
% Load population dynamics data, compute AUC for each cell state under
% three conditions (P1, P2, P3), and plot boxplots + jittered scatter
% for the four T-cell exhaustion states.

%% 1. Parameters
t = 0:0.01:25;                         % time vector (days)
Time = 25;                             % total time for AUC normalization
boxColors = [0 87 202; 8 134 233; 113 203 255] / 255;   % box colors (P1, P2, P3)
scatterColors = {'#0057ca', '#0886e9', '#71cbff'};      % scatter colors
jitterWidth = 0.5;                     % total jitter width
jitterOffset = 0.5;                    % half jitter width
conversion = 6.95e-6;                  % cells -> mm^3

states = {'R', 'P', 'I', 'T'};         % cell state names
stateYlables = {'AIL', 'AIL', 'AIL', 'AIL'};
stateTitles = {'Tumor-reactive', 'Progenitor exhaustion', ...
    'Intermediate exhaustion', 'Terminal exhaustion'};
conditions = {'P1', 'P2', 'P3'};       % experimental conditions

%% 2. Load data and compute AUC
% auc.<state> has shape (3 conditions, 100 simulations)
auc = struct();
for s = 1:length(states)
    auc.(states{s}) = zeros(length(conditions), 100);
end

for c = 1:length(conditions)
    cond = conditions{c};

    % Load the 5 population matrices (rows = time, cols = simulations)
    C = cell2mat(struct2cell(load(['./Data/PopDynamics/C_VP_' cond '.mat'])));
    R = cell2mat(struct2cell(load(['./Data/PopDynamics/R_VP_' cond '.mat'])));
    P = cell2mat(struct2cell(load(['./Data/PopDynamics/P_VP_' cond '.mat'])));
    I = cell2mat(struct2cell(load(['./Data/PopDynamics/I_VP_' cond '.mat'])));
    T = cell2mat(struct2cell(load(['./Data/PopDynamics/T_VP_' cond '.mat'])));

    % Proportions within the exhausted pool
    All = R + P + I + T;
    R_prop = R ./ All;
    P_prop = P ./ All;
    I_prop = I ./ All;
    T_prop = T ./ All;

    % Replace first time point with second to remove initial transient
    R_prop(1,:) = R_prop(2,:);
    P_prop(1,:) = P_prop(2,:);
    I_prop(1,:) = I_prop(2,:);
    T_prop(1,:) = T_prop(2,:);

    % AUC for each simulation (trapezoidal rule, normalized by Time)
    for sim = 1:100
        auc.C(c, sim) = trapz(t, conversion * C(:,sim)) ./ Time;
        auc.R(c, sim) = trapz(t, R_prop(:,sim)) ./ Time;
        auc.P(c, sim) = trapz(t, P_prop(:,sim)) ./ Time;
        auc.I(c, sim) = trapz(t, I_prop(:,sim)) ./ Time;
        auc.T(c, sim) = trapz(t, T_prop(:,sim)) ./ Time;
    end
end

%% 3. Plot 4 subplots
figure();
set(gcf, 'Units', 'centimeters', 'Position', [2 2 28 5]);

% Manual subplot layout (normalized units)
leftMargin = 0.10;      % left edge of first subplot
rightMargin = 0.10;     % right edge of last subplot
bottomMargin = 0.10;    % bottom margin (space for xlabel)
topMargin = 0.10;       % top margin (space for title)
gap = 0.05;             % gap between subplots

totalWidth = 1 - leftMargin - rightMargin;
subplotWidth = (totalWidth - 3*gap) / 4;   % 4 subplots, 3 gaps
FontSize = 9;

for s = 1:4
    % Subplot position
    left = leftMargin + (s-1)*(subplotWidth + gap);
    bottom = bottomMargin;
    width = subplotWidth;
    height = 1 - bottomMargin - topMargin;
    subplot('Position', [left, bottom, width, height]);
    hold on; grid on; box on;

    currentData = auc.(states{s})';   % 100 x 3 (simulations x conditions)

    % Boxplot per condition
    boxplot(currentData, 'Labels', {'A', 'B', 'C'}, ...
        'Symbol', '', 'Widths', 0.7, 'Colors', boxColors);

    % Jittered scatter points per condition
    for i = 1:3
        data = currentData(:, i);
        x = i + (rand(size(data)) - 0.5) * jitterWidth;
        scatter(x, data, FontSize, 'filled', ...
            'MarkerFaceColor', scatterColors{i}, ...
            'MarkerEdgeColor', scatterColors{i}, ...
            'MarkerFaceAlpha', 0.6);
    end

    % Red line connecting group medians
    groupMedians = median(currentData, 1);
    plot(1:3, groupMedians, '-o', 'Color', 'r', 'LineWidth', 1.5, ...
        'MarkerSize', 5, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'r');

    % Y-label
    ylabel(stateYlables{s});

    % Y-limits per subplot
    switch s
        case 1, ylim([0.34 0.75]), xlim([0.5 3.5]);
        case 2, ylim([0.08 0.28]), xlim([0.5 3.5]);
        case 3, ylim([0.07 0.18]), xlim([0.5 3.5]);
        case 4, ylim([0.10 0.30]), xlim([0.5 3.5]);
    end

    set(gca, 'FontSize', 10, 'FontName', 'Arial');
    title(stateTitles{s});
end

%% Data Processing and Visualization
% Load population dynamics data, compute AUC for each cell state under
% 3 conditions (P1, P2, P3), and compare mean tumor burden with mean
% exhaustion-state proportions.

%% 1. Parameters
t = 0:0.01:25;                         % time vector (days)
Time = 25;                             % total time for AUC normalization
scatterColors = {'#0057ca', '#0886e9', '#71cbff'};  % scatter colors

% States: C (tumor), R (reactive), P (progenitor), I (intermediate), T (terminal)
states = {'C', 'R', 'P', 'I', 'T'};

stateTitles = {'Tumor-reactive', 'Progenitor exhaustion', ...
    'Intermediate exhaustion', 'Terminal exhaustion'};

% Exhaustion states to compare with tumor volume (C):
% {state_name, x_label, x_range_for_fit}
correlationStates = {
    'R', 'AIL', [4e-1, 5.3e-1];
    'P', 'AIL', [1.5e-1, 2.3e-1];
    'I', 'AIL', [1.18e-1, 1.35e-1];
    'T', 'AIL', [1.9e-1, 2.6e-1]
};

conditions = {'P1', 'P2', 'P3'};
nSimulations = 100;
conversion = 6.95e-6; 
FontSize = 10;
MarkerSize = 8;

%% 2. Load data and compute AUC
% auc.<state> has shape (3 conditions, 100 simulations)
auc = struct();
for s = 1:length(states)
    auc.(states{s}) = zeros(length(conditions), nSimulations);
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

    % AUC per simulation (trapezoidal rule, normalized by Time)
    for sim = 1:nSimulations
        auc.C(c, sim) = trapz(t, conversion * C(:,sim)) ./ Time;
        auc.R(c, sim) = trapz(t, R_prop(:,sim)) ./ Time;
        auc.P(c, sim) = trapz(t, P_prop(:,sim)) ./ Time;
        auc.I(c, sim) = trapz(t, I_prop(:,sim)) ./ Time;
        auc.T(c, sim) = trapz(t, T_prop(:,sim)) ./ Time;
    end
end

%% 3. Extract AUC data per state
stateData = struct();
stateData.C = auc.C;
stateData.R = auc.R;
stateData.P = auc.P;
stateData.I = auc.I;
stateData.T = auc.T;

%% 4. Plot mean comparison (tumor vs exhaustion states)
figure();
set(gcf, 'Units', 'centimeters', 'Position', [2, 2, 28, 5.5]);

% Manual subplot layout (normalized units)
leftMargin = 0.10;
rightMargin = 0.10;
bottomMargin = 0.20;
topMargin = 0.10;
gap = 0.05;
y_low = [0 0 0 0];
y_high = [1e3 1e3 1e3 1e3];

totalWidth = 1 - leftMargin - rightMargin;
nSubplots = length(correlationStates);
subplotWidth = (totalWidth - (nSubplots-1)*gap) / nSubplots;

for i = 1:length(correlationStates)
    stateName = correlationStates{i, 1};         % state name
    xLabel = correlationStates{i, 1};            % x-axis label
    xRange = correlationStates{i, 3};            % x-range for the fit line

    % Subplot position
    left = leftMargin + (i-1)*(subplotWidth + gap);
    bottom = bottomMargin;
    width = subplotWidth;
    height = 1 - bottomMargin - topMargin;

    subplot('Position', [left, bottom, width, height]);
    hold on; grid on; box on;

    % AUC matrices (3 x 100)
    state_AUC = stateData.(stateName);
    tumor_AUC = stateData.C;

    % Mean and standard deviation across simulations
    mean_state = mean(state_AUC, 2);
    mean_tumor = mean(tumor_AUC, 2);
    std_state = std(state_AUC, 0, 2);
    std_tumor = std(tumor_AUC, 0, 2);

    % Error bars per condition
    for c = 1:length(conditions)
        errorbar(mean_state(c), mean_tumor(c), ...
            std_tumor(c), std_tumor(c), std_state(c), std_state(c), ...
            'o', 'Color', scatterColors{c}, 'LineWidth', 2, ...
            'MarkerSize', MarkerSize, 'MarkerFaceColor', scatterColors{c});
    end

    % Linear fit of the 3 condition means (visual guide only)
    p = polyfit(mean_state, mean_tumor, 1);
    xx = linspace(xRange(1), xRange(2), 100);
    plot(xx, polyval(p, xx), '-r', 'LineWidth', 2);

    % Axis labels and title
    ylim([y_low(i), y_high(i)]);
    xlabel(xLabel, 'FontSize', FontSize);
    ylabel('Average tumor burden', 'FontSize', FontSize);
    title(stateTitles{i});

    % Axis properties
    ax = gca;
    ax.FontSize = FontSize-1;
    ax.Box = 'on';
end

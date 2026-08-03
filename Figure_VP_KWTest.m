%% Data Processing and Visualization: Correlation Plots
% =========================================================================
% SCRIPT:  Correlation Analysis Between Tumor Burden and Exhaustion States
%
% PURPOSE:
%   This script processes population dynamics data from three treatment
%   conditions (P1 = Control, P2 = Anti‑PD‑1, P3 = Anti‑PD‑1+Anti‑CTLA‑4)
%   and computes the Area Under the Curve (AUC) for tumour volume (C) and
%   for the proportions of four T‑cell subsets (R, P, I, T). The AUC values
%   (normalised by total time) serve as summary statistics representing the
%   average behaviour over the simulation period.
%
%   The script then generates correlation plots showing the relationship
%   between tumour burden (average AUC) and each exhaustion state (R, P, I, T).
%   For each state, a scatter plot with error bars (mean ± SD for each
%   condition) is created, and a linear regression line is fitted through
%   the three condition means. Additionally, a Kruskal‑Wallis test is
%   performed to compare the AUC values of the four exhaustion states
%   across the three conditions.
%
% INPUT DATA:
%   Population dynamics files (C_VP_P*.mat, R_VP_P*.mat, P_VP_P*.mat,
%   I_VP_P*.mat, T_VP_P*.mat) located in './Data/PopDynamics/'. Each file
%   contains a matrix with rows = time points (0:0.01:25 days) and
%   columns = 100 simulation runs per condition.
%
% OUTPUT:
%   A single figure (28 cm wide × 5.5 cm high) with four subplots (one per
%   exhaustion state). Each subplot shows the correlation between the
%   average tumour volume AUC and the average state AUC for the three
%   conditions, with error bars and a linear regression line.
%
% DEPENDENCIES:
%   - MATLAB Statistics and Machine Learning Toolbox (for kruskalwallis)
% =========================================================================

%% 1. DEFINITION OF PARAMETERS AND SETTINGS
% Time vector (matches simulation output: 0:0.01:25 days).
t = 0:0.01:25;                         
Time = 25;                             % total simulation time for AUC normalisation

% Scatter point colours for the three conditions (hex → RGB conversion occurs later).
scatterColors = {'#0057ca', '#0886e9', '#71cbff'};

% State definitions: 'C' = tumour volume, 'R' = tumour‑reactive,
% 'P' = progenitor exhaustion, 'I' = intermediate exhaustion,
% 'T' = terminal exhaustion.
states = {'C', 'R', 'P', 'I', 'T'};

% Display titles for each exhaustion state (used as subplot titles).
stateTitles = {'Tumor-reactive', 'Progenitor exhaustion', ...
    'Intermediate exhaustion', 'Terminal exhaustion'};

% Configuration for each correlation subplot:
%   {state_name, x_label, x_range_for_fit}
% x_range_for_fit defines the x‑axis interval over which the linear
% regression line is plotted (helps to visualise the fit).
correlationStates = {
    'R', 'AIL', [4e-1, 5.3e-1];
    'P', 'AIL', [1.5e-1, 2.3e-1];
    'I', 'AIL', [1.18e-1, 1.35e-1];
    'T', 'AIL', [1.9e-1, 2.6e-1]
};

% Condition labels and number of simulation runs per condition.
conditions = {'P1', 'P2', 'P3'};
nSimulations = 100;

% Conversion factor: cell count → mm³ (for tumour volume).
conversion = 6.95e-6;

% Plotting parameters.
FontSize = 10;
MarkerSize = 8;

%% 2. DATA LOADING AND AUC CALCULATION
% Preallocate storage for AUC values: auc.<state>(condition, simulation)
auc = struct();
for s = 1:length(states)
    auc.(states{s}) = zeros(length(conditions), nSimulations);
end

% Loop over the three conditions.
for c = 1:length(conditions)
    cond = conditions{c};

    % Load the five state variables (C = tumour, R, P, I, T).
    % Each file loads a struct; convert to matrix with cell2mat(struct2cell(...)).
    C = cell2mat(struct2cell(load(['./Data/PopDynamics/C_VP_' cond '.mat'])));
    R = cell2mat(struct2cell(load(['./Data/PopDynamics/R_VP_' cond '.mat'])));
    P = cell2mat(struct2cell(load(['./Data/PopDynamics/P_VP_' cond '.mat'])));
    I = cell2mat(struct2cell(load(['./Data/PopDynamics/I_VP_' cond '.mat'])));
    T = cell2mat(struct2cell(load(['./Data/PopDynamics/T_VP_' cond '.mat'])));

    % Total T‑cell population = R + P + I + T.
    All = R + P + I + T;

    % Compute proportions of each subset (R, P, I, T) relative to All.
    % All is strictly positive in these data, so division is safe.
    R_prop = R ./ All;
    P_prop = P ./ All;
    I_prop = I ./ All;
    T_prop = T ./ All;

    % Remove initial transient artefacts by setting the first time point
    % equal to the second time point (avoids unrealistic early spikes).
    R_prop(1,:) = R_prop(2,:);
    P_prop(1,:) = P_prop(2,:);
    I_prop(1,:) = I_prop(2,:);
    T_prop(1,:) = T_prop(2,:);

    % Compute AUC for each simulation using trapezoidal integration.
    % For tumour volume (C), convert to mm³; for proportions, no conversion needed.
    % All AUC values are normalised by total time to obtain time‑averaged values.
    for sim = 1:nSimulations
        auc.C(c, sim) = trapz(t, conversion * C(:,sim)) ./ Time;
        auc.R(c, sim) = trapz(t, R_prop(:,sim)) ./ Time;
        auc.P(c, sim) = trapz(t, P_prop(:,sim)) ./ Time;
        auc.I(c, sim) = trapz(t, I_prop(:,sim)) ./ Time;
        auc.T(c, sim) = trapz(t, T_prop(:,sim)) ./ Time;
    end
end

%% 3. EXTRACT DATA FOR EACH STATE
% Retrieve the pre‑computed AUC matrices for easier access.
C_data = auc.C;     % tumour volume AUC (3 × 100)
R_data = auc.R;     % R proportion AUC
P_data = auc.P;     % P proportion AUC
I_data = auc.I;     % I proportion AUC
T_data = auc.T;     % T proportion AUC

% Structure to store all state data.
stateData = struct();
stateData.C = C_data;
stateData.R = R_data;
stateData.P = P_data;
stateData.I = I_data;
stateData.T = T_data;

%% 4. CREATE CORRELATION PLOTS (Tumor Burden vs. Exhaustion States)
% Create figure with four subplots (one per exhaustion state).
figure();
set(gcf, 'Units', 'centimeters', 'Position', [2, 2, 28, 5.5]);

% Define subplot layout: 1 row, 4 columns with manual positioning.
leftMargin = 0.10;      % left edge of first subplot (normalised)
rightMargin = 0.10;     % right edge of last subplot
bottomMargin = 0.20;    % bottom margin (for x‑axis label)
topMargin = 0.10;       % top margin (for title)
gap = 0.05;             % horizontal gap between subplots
totalWidth = 1 - leftMargin - rightMargin;
nSubplots = length(correlationStates);
subplotWidth = (totalWidth - (nSubplots-1)*gap) / nSubplots;

% Pre‑defined y‑axis limits for each subplot (ensures consistent scaling).
y_low = [0 0 0 0];
y_high = [1e3 1.2e3 1.2e3 1e3];

% Loop over each exhaustion state to create a subplot.
for i = 1:length(correlationStates)
    stateName = correlationStates{i, 1};        % e.g., 'R'
    xLabel = correlationStates{i, 2};           % e.g., 'AIL'
    xRange = correlationStates{i, 3};           % x‑axis range for regression line
    
    % Compute subplot position.
    left = leftMargin + (i-1)*(subplotWidth + gap);
    bottom = bottomMargin;
    width = subplotWidth;
    height = 1 - bottomMargin - topMargin;
    
    subplot('Position', [left, bottom, width, height]);
    hold on; grid on; box on;
    
    % Extract data for the current state and for tumour volume.
    state_AUC = stateData.(stateName);     % 3 × 100
    tumor_AUC = stateData.C;               % 3 × 100
    
    % Calculate means and standard deviations across simulations for each condition.
    mean_state = mean(state_AUC, 2);
    mean_tumor = mean(tumor_AUC, 2);
    std_state = std(state_AUC, 0, 2);
    std_tumor = std(tumor_AUC, 0, 2);
    
    % Plot error bars for each condition (mean ± SD for both axes).
    for c = 1:length(conditions)
        errorbar(mean_state(c), mean_tumor(c), ...
            std_tumor(c), std_tumor(c), std_state(c), std_state(c), ...
            'o', 'Color', scatterColors{c}, 'LineWidth', 2, ...
            'MarkerSize', MarkerSize, 'MarkerFaceColor', scatterColors{c});
    end
    
    % Perform linear regression on the three condition means.
    x = mean_state';
    y = mean_tumor';
    p = polyfit(x, y, 1);   % p(1) = slope, p(2) = intercept
    
    % Generate fitted line over the specified x‑range.
    xx = linspace(xRange(1), xRange(2), 100);
    y_fit = polyval(p, xx);
    plot(xx, y_fit, '-r', 'LineWidth', 2);
    
    % Perform Kruskal‑Wallis test to compare the AUC values of this state
    % across the three conditions.
    data_kw = [state_AUC(1,:)'; state_AUC(2,:)'; state_AUC(3,:)'];
    group = [ones(nSimulations, 1); 2*ones(nSimulations, 1); 3*ones(nSimulations, 1)];
    [p_kw, ~, ~] = kruskalwallis(data_kw, group, 'off');
    
    % Annotate the p‑value on the plot.
    text(0.125, 0.9, ['Kruskal-Wallis ', sprintf('p = %.2e', p_kw)], ...
        'Units', 'normalized', 'FontSize', FontSize-2);
    
    % Set axis limits and labels.
    ylim([y_low(i), y_high(i)]);
    xlabel(xLabel, 'FontSize', FontSize);
    ylabel('Average tumor burden', 'FontSize', FontSize);
    title(stateTitles{i});
    
    % Set axis properties.
    ax = gca;
    ax.FontSize = FontSize-1;
    ax.Box = 'on';
end

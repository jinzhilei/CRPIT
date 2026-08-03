%% Data Processing and Visualization: AUC Analysis and Boxplots
% =========================================================================
% SCRIPT:  AUC Analysis and Boxplots for T Cell Exhaustion Dynamics
%
% PURPOSE:
%   This script processes population dynamics data from three treatment 
%   conditions (P1 = Control, P2 = Anti‑PD‑1, P3 = Anti‑PD‑1+Anti‑CTLA‑4)
%   and computes the Area Under the Curve (AUC) for tumour volume and for 
%   the proportions of four T‑cell states: R (tumor‑reactive), P (progenitor),
%   I (intermediate), and T (terminal). 
%
%   The AUC values are calculated for each of the 100 simulation runs per 
%   condition, normalised by the total simulation time. Then, boxplots with 
%   jittered scatter points are generated for each state, comparing the three 
%   conditions. Pairwise Mann‑Whitney U tests are performed, and significance 
%   levels (***, **, *, or p‑values) are annotated on the plots.
%
% INPUT DATA:
%   - Population dynamics files: 
%       ./Data/PopDynamics/C_VP_P*.mat, R_VP_P*.mat, P_VP_P*.mat,
%       I_VP_P*.mat, T_VP_P*.mat
%   - Each file contains a matrix (rows = time points 0:0.01:25, 
%     columns = 100 simulation runs).
%
% OUTPUT:
%   - A single figure (28 cm × 5 cm) with four subplots (one per cell state),
%     each showing boxplots and jittered scatter points for the three conditions.
%   - The figure can be saved manually or with print commands.
%
% DEPENDENCIES:
%   - Statistics and Machine Learning Toolbox (for ranksum and boxplot)
% =========================================================================

%% 1. DEFINITION OF PARAMETERS AND SETTINGS
% Time vector (matches simulation output: 0:0.01:25 days).
t = 0:0.01:25;                         
Time = 25;                             % total simulation time for AUC normalisation

% Boxplot colors: [Control, Anti‑PD‑1, Combination] (RGB, 0‑1).
boxColors = [0 87 202; 8 134 233; 113 203 255] / 255;

% Scatter point colors (hex) for each condition.
scatterColors = {'#0057ca', '#0886e9', '#71cbff'};

% Jitter parameters: total horizontal scatter width and half‑width offset.
jitterWidth = 0.5;                     
jitterOffset = 0.5;                    

% Conversion factor: cell count → mm³ (for tumour volume AUC).
conversion = 6.95e-6;                  

% State names and corresponding display labels.
states = {'R', 'P', 'I', 'T'};          % variable names in the code
stateYlables = {'AIL', 'AIL', 'AIL', 'AIL'};   % y‑axis label (same for all)
stateTitles = {'Tumor-reactive', 'Progenitor exhaustion', ...
    'Intermediate exhaustion', 'Terminal exhaustion'};

% Condition labels (for file loading and plotting).
conditions = {'P1', 'P2', 'P3'};        % P1 = Control, P2 = Anti‑PD‑1, P3 = Combination

%% 2. DATA LOADING AND AUC COMPUTATION
% Preallocate AUC storage: auc.<state>(condition, simulation)
% Each condition has 100 simulations, so dimensions: 3 × 100.
auc = struct();
for s = 1:length(states)
    auc.(states{s}) = zeros(length(conditions), 100);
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

    % Total T‑cell population = R + P + I + T (all non‑tumour cells).
    All = R + P + I + T;

    % Compute proportions of each subset (R, P, I, T) relative to All.
    % Note: All is strictly positive in these data, so division is safe.
    R_prop = R ./ All;
    P_prop = P ./ All;
    I_prop = I ./ All;
    T_prop = T ./ All;

    % Remove initial transient artefacts by setting the first time point
    % equal to the second time point. This avoids unrealistic early spikes.
    R_prop(1,:) = R_prop(2,:);
    P_prop(1,:) = P_prop(2,:);
    I_prop(1,:) = I_prop(2,:);
    T_prop(1,:) = T_prop(2,:);

    % Compute AUC for each simulation using trapezoidal integration.
    % For tumour volume (C), convert to mm³; for proportions, no conversion needed.
    % All AUC values are normalised by total time to obtain time‑averaged values.
    for sim = 1:100
        auc.C(c, sim) = trapz(t, conversion * C(:,sim)) ./ Time;
        auc.R(c, sim) = trapz(t, R_prop(:,sim)) ./ Time;
        auc.P(c, sim) = trapz(t, P_prop(:,sim)) ./ Time;
        auc.I(c, sim) = trapz(t, I_prop(:,sim)) ./ Time;
        auc.T(c, sim) = trapz(t, T_prop(:,sim)) ./ Time;
    end
end

%% 3. STATISTICAL SIGNIFICANCE TESTING (Mann‑Whitney U test)
% For each cell state, we compare AUCs between the three conditions using
% the two‑sample Mann‑Whitney U test (ranksum). The three pairwise comparisons:
%   C_vs_P : Control vs Anti‑PD‑1
%   C_vs_A : Control vs Combination
%   P_vs_A : Anti‑PD‑1 vs Combination

p_values = struct();   % will store p‑values for each state and each pair

for s = 1:4
    stateName = states{s};
    % Extract data for the three conditions.
    group1 = auc.(stateName)(1, :);   % Condition P1 (Control)
    group2 = auc.(stateName)(2, :);   % Condition P2 (Anti‑PD‑1)
    group3 = auc.(stateName)(3, :);   % Condition P3 (Combination)

    % Perform two‑sample Mann‑Whitney U test (ranksum).
    p12 = ranksum(group1, group2);
    p13 = ranksum(group1, group3);
    p23 = ranksum(group2, group3);

    % Store results in a structured manner.
    p_values.(stateName).C_vs_P = p12;
    p_values.(stateName).C_vs_A = p13;
    p_values.(stateName).P_vs_A = p23;
end

%% 4. CREATE FIGURE WITH FOUR SUBPLOTS (one per cell state)
figure();
set(gcf, 'Units', 'centimeters', 'Position', [2 2 28 5]);   % width 28 cm, height 5 cm

% Define subplot layout: 1 row, 4 columns with manual positioning.
leftMargin = 0.10;      % left edge of first subplot (normalised)
rightMargin = 0.10;     % right edge of last subplot
bottomMargin = 0.10;    % bottom margin (for x‑axis label)
topMargin = 0.10;       % top margin (for title)
gap = 0.05;             % horizontal gap between subplots

totalWidth = 1 - leftMargin - rightMargin;
subplotWidth = (totalWidth - 3*gap) / 4;   % 4 subplots, 3 gaps

% Define the three pairwise comparisons for significance annotation.
pairs = {[1,2], [1,3], [2,3]};
pairFields = {'C_vs_P', 'C_vs_A', 'P_vs_A'};

% Parameters for positioning the significance lines.
% We use normalised y‑positions (fraction of the y‑axis height).
normYpos = [0.7, 0.8, 0.9];   % relative heights (1 = top of axis)

% Y‑axis limits for each state (pre‑defined for consistent appearance).
% These are set based on the range of the data.
ylimits = {[0.35 0.85], [0.08 0.40], [0.07 0.25], [0.10 0.40]};

FontSize = 9;   % base font size for annotations

%% 5. LOOP OVER THE FOUR CELL STATES TO CREATE EACH SUBPLOT
for s = 1:4
    % Compute subplot position.
    left = leftMargin + (s-1)*(subplotWidth + gap);
    bottom = bottomMargin;
    width = subplotWidth;
    height = 1 - bottomMargin - topMargin;
    subplot('Position', [left, bottom, width, height]);
    hold on; grid on; box on;

    % Current data: 100 rows (simulations) × 3 columns (conditions).
    currentData = auc.(states{s})';   % transpose to 100×3

    % --- Boxplot (without outliers, as we add scatter points) ---
    boxplot(currentData, 'Labels', {'A', 'B', 'C'}, ...
        'Symbol', '', 'Widths', 0.7, 'Colors', boxColors);

    % --- Jittered scatter points (with transparency) ---
    for i = 1:3
        data = currentData(:, i);
        x = i + (rand(size(data)) - 0.5) * jitterWidth;   % jittered x positions
        scatter(x, data, FontSize, 'filled', ...
            'MarkerFaceColor', scatterColors{i}, ...
            'MarkerEdgeColor', scatterColors{i}, ...
            'MarkerFaceAlpha', 0.6);
    end

    % --- Determine y‑coordinates for significance lines ---
    % Use pre‑defined y‑limits for this state.
    ylim_final = ylimits{s};
    yRange = ylim_final(2) - ylim_final(1);
    % Convert normalised positions to actual y‑values.
    yPos = ylim_final(1) + normYpos * yRange;

    % --- Draw significance annotations ---
    for k = 1:3
        pair = pairs{k};
        p_val = p_values.(states{s}).(pairFields{k});

        % Draw horizontal line connecting the two compared groups.
        plot(pair, [yPos(k), yPos(k)], 'k-', 'LineWidth', 1);

        % Determine significance text.
        if p_val < 0.001
            sigText = '***';
        elseif p_val < 0.01
            sigText = '**';
        elseif p_val < 0.05
            sigText = '*';
        else
            sigText = sprintf('p = %.3f', p_val);
        end

        % Place text slightly above the line; adjust offset based on significance.
        if p_val < 0.05
            a = 0.05; b = 2;   % larger offset and slightly larger font for stars
        else
            a = 0.1; b = -2;   % smaller offset and slightly smaller font for p‑values
        end
        text(mean(pair), yPos(k) + a * yRange, sigText, ...
            'HorizontalAlignment', 'center', 'FontSize', FontSize + b);
    end

    % --- Axis labels and titles ---
    ylabel(stateYlables{s});
    xlabel('Condition');   % though not explicitly shown, we can add if needed

    % Apply y‑limits and x‑limits.
    ylim(ylim_final);
    xlim([0.5 3.5]);

    set(gca, 'FontSize', 10, 'FontName', 'Arial');
    title(stateTitles{s});
end

%% Data Processing and Visualization (State-wise Subplots, No Shaded Bands)
% =========================================================================
% SCRIPT:  Time Series of T Cell Subset Proportions (State-wise Layout)
%
% PURPOSE:
%   This script loads population dynamics data for three treatment
%   conditions (P1 = Control, P2 = Anti‑PD‑1, P3 = Anti‑PD‑1+Anti‑CTLA‑4)
%   and computes the time‑course of proportions for four T‑cell subsets:
%     - R : Tumor‑reactive (non‑exhausted) T cells
%     - P : Progenitor exhausted T cells
%     - I : Intermediate exhausted T cells
%     - T : Terminal exhausted T cells
%
%   Unlike the previous script (which showed all states in one panel per
%   condition with shaded confidence bands), this version arranges the
%   figure with one subplot per state. Each subplot shows the mean
%   proportion over time for the three conditions overlaid, using
%   different line styles (solid, dashed, dash‑dot) for distinction.
%   No uncertainty bands are plotted.
%
% INPUT DATA:
%   Population dynamics files (R_VP_P*.mat, P_VP_P*.mat, I_VP_P*.mat,
%   T_VP_P*.mat) located in './Data/PopDynamics/'. Each file contains a
%   matrix with rows = time points (0:0.01:25 days) and columns = 100
%   simulation runs per condition.
%
% OUTPUT:
%   A single figure (28 cm wide × 5.5 cm high) with four subplots arranged
%   horizontally. Each subplot shows the time evolution of one subset for
%   the three conditions, with lines distinguished by style.
%
% DEPENDENCIES:
%   - MATLAB base functions (no toolbox required).
% =========================================================================

%% 1. DEFINITION OF PARAMETERS AND SETTINGS
% Time vector (matches simulation output: 0:0.01:25 days).
t = 0:0.01:25;                      % time vector [days]

% Plotting parameters.
LineWidth = 1.5;                    % line thickness for mean curves
FontSize = 10;                      % font size for axes

% Cell state identifiers and corresponding display colours (RGB, 0‑1).
states = {'R', 'P', 'I', 'T'};      % variable names used in the code
stateColors = {[154 205 50]/255, ...    % R: #9acd32 (yellow‑green)
               [253 179 56]/255, ...   % P: #fdb338 (orange)
               [242 104 73]/255, ...   % I: #f26849 (salmon)
               [206 3 0]/255};         % T: #ce0300 (dark red)
stateTitles = {'Tumor-reactive', 'Progenitor exhaustion', ...
               'Intermediate exhaustion', 'Terminal exhaustion'};

% Treatment conditions and their display labels.
conditions = {'P1', 'P2', 'P3'};    % file name suffixes
condTitles = {'A', 'B', 'C'};       % short labels for legend
% Line styles to distinguish the three conditions (solid, dashed, dash‑dot).
condLineStyles = {'-', '--', '-.'};

%% 2. DATA LOADING AND STATISTICAL SUMMARY (ONLY MEAN REQUIRED)
% Preallocate a structure to store the mean proportion for each state
% and condition. meanData.(state).(condition) will be a row vector.
meanData = struct();

for s = 1:length(states)
    state = states{s};
    meanData.(state) = struct();
    
    for c = 1:length(conditions)
        cond = conditions{c};
        
        % Load raw absolute counts for this state and condition.
        raw = cell2mat(struct2cell(load(['./Data/PopDynamics/', state, '_VP_', cond, '.mat'])));
        
        % To compute the proportion, we need the total T‑cell population:
        % total = R + P + I + T. We sum the raw counts of all four states.
        otherStates = setdiff(states, state);   % the other three states
        total = raw;   % start with the current state's data
        for os = 1:length(otherStates)
            otherRaw = cell2mat(struct2cell(load(['./Data/PopDynamics/', otherStates{os}, '_VP_', cond, '.mat'])));
            total = total + otherRaw;
        end
        
        % Proportion of this state relative to total.
        prop = raw ./ total;
        
        % Remove initial transient artefact by setting the first time point
        % equal to the second time point (avoids unrealistic early spikes).
        prop(1,:) = prop(2,:);
        
        % Compute mean across simulations (columns).
        meanVec = mean(prop, 2)';
        
        % Ensure the first time point is consistent with the second.
        meanVec(1) = meanVec(2);
        
        % Store the result.
        meanData.(state).(cond) = meanVec;
    end
end

%% 3. PLOTTING: ONE SUBPLOT PER STATE, CONDITIONS OVERLAID (NO SHADING)
% Create a figure with a tiled layout (1 row, 4 columns) for compact
% arrangement of the four states.
figure();
set(gcf, 'Units', 'centimeters', 'Position', [2 2 28 5.5]);   % figure size: 28 cm × 5.5 cm
tiledlayout(1, 4, 'Padding', 'compact', 'TileSpacing', 'compact');

% Define custom y‑axis limits for each state to optimise visualisation.
yLimits = {[0 1], [0 0.4], [0 0.3], [0 0.7]};

% Loop over the four cell states.
for s = 1:4
    state = states{s};
    nexttile;   % create the next tile in the layout
    hold on; grid on; box on;
    
    % For this state, plot the mean proportion for each condition.
    for c = 1:3
        cond = conditions{c};
        meanVec = meanData.(state).(cond);
        
        % Plot the mean line with the corresponding line style and colour.
        plot(t, meanVec, condLineStyles{c}, 'Color', stateColors{s}, ...
            'LineWidth', LineWidth, 'DisplayName', condTitles{c});
    end
    
    % Set axis limits and labels.
    xlim([0 25]); 
    ylim(yLimits{s});   % apply pre‑defined y‑axis range for this state
    xlabel('Time (days)'); ylabel('Cell proportion');
    title(stateTitles{s});
    
    % Apply font settings.
    set(gca, 'FontSize', FontSize, 'FontName', 'Arial');
    
    % Add a legend (shown only once, but here we add to every subplot
    % for clarity; alternatively, it could be placed outside the tiles).
    legend('Location', 'best', 'FontSize', FontSize-2, 'Box', 'off');
end

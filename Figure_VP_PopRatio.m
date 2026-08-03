%% Data Processing and Visualization: Time Series of T Cell Subset Proportions
% =========================================================================
% SCRIPT:  Time Series Visualization of T Cell Subset Proportions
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
%   For each state and condition, the script calculates the mean and the
%   5th–95th percentile interval (90% central range) across the 100
%   simulation runs. It then generates a figure with three subplots
%   (one per condition) showing the mean proportion as a solid line and
%   the percentile interval as a shaded confidence band.
%
% INPUT DATA:
%   Population dynamics files (R_VP_P*.mat, P_VP_P*.mat, I_VP_P*.mat,
%   T_VP_P*.mat) located in './Data/PopDynamics/'. Each file contains a
%   matrix with rows = time points (0:0.01:25 days) and columns = 100
%   simulation runs per condition.
%
% OUTPUT:
%   A single figure (28 cm wide × 5.5 cm high) with three subplots arranged
%   horizontally. Each subplot shows the time evolution of the four subset
%   proportions for one condition, with shaded uncertainty bands.
%
% DEPENDENCIES:
%   - MATLAB Statistics and Machine Learning Toolbox (for prctile)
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

% Treatment conditions and their display titles.
conditions = {'P1', 'P2', 'P3'};    % file name suffixes
condTitles = {'Control (A)', 'Anti-PD-1 (B)', 'Anti-PD-1+Anti-CTLA-4 (C)'};

%% 2. DATA LOADING AND STATISTICAL SUMMARY
% Preallocate structures to store mean, 5th percentile, and 95th percentile
% for each state and condition.
meanData = struct();   % mean values: meanData.(state).(condition) = row vector
lowData  = struct();   % 5th percentile
highData = struct();   % 95th percentile

% Loop over states and conditions.
for s = 1:length(states)
    state = states{s};
    meanData.(state) = struct();
    lowData.(state)  = struct();
    highData.(state) = struct();
    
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
        
        % Compute mean, 5th percentile, and 95th percentile across simulations.
        meanVec = mean(prop, 2)';
        lowVec  = prctile(prop, 5, 2)';
        highVec = prctile(prop, 95, 2)';
        
        % Ensure the first time point is consistent with the second.
        meanVec(1) = meanVec(2);
        lowVec(1)  = lowVec(2);
        highVec(1) = highVec(2);
        
        % Store the results.
        meanData.(state).(cond) = meanVec;
        lowData.(state).(cond)  = lowVec;
        highData.(state).(cond) = highVec;
    end
end

%% 3. PLOTTING TIME SERIES WITH MEAN LINES AND CONFIDENCE BANDS
% Create a figure with a tiled layout (1 row, 3 columns) for compact
% arrangement of the three conditions.
figure();
set(gcf, 'Units', 'centimeters', 'Position', [2 2 28 5.5]);   % figure size: 28 cm × 5.5 cm
tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');

% Loop over the three conditions.
for c = 1:3
    cond = conditions{c};
    nexttile;   % create the next tile in the layout
    hold on; grid on; box on;
    
    % For each state, plot the mean and the shaded percentile interval.
    for s = 1:4
        state = states{s};
        meanVec = meanData.(state).(cond);
        lowVec  = lowData.(state).(cond);
        highVec = highData.(state).(cond);
        
        % Fill the 90% central interval (5th–95th percentile) with transparency.
        fill([t, fliplr(t)], [lowVec, fliplr(highVec)], stateColors{s}, ...
            'EdgeColor', 'none', 'FaceAlpha', 0.3);
        % Plot the mean line.
        plot(t, meanVec, '-', 'Color', stateColors{s}, ...
            'LineWidth', LineWidth, 'DisplayName', stateTitles{s});
    end
    
    % Set axis limits and labels.
    xlim([0 25]); ylim([0 1]);
    xlabel('Time (days)'); ylabel('Cell proportion');
    title(condTitles{c});
    
    % Apply font settings.
    set(gca, 'FontSize', FontSize, 'FontName', 'Arial');
end

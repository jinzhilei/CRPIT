%% ========================================================================
%  SCRIPT: Data Processing and Visualization of Characteristic Times
%
%  PURPOSE:
%    This script loads population dynamics data for three experimental
%    conditions (P1 = Control, P2 = Anti‑PD‑1, P3 = Anti‑PD‑1+Anti‑CTLA‑4)
%    and computes four characteristic times for each of the four T‑cell
%    subsets:
%      - t_R : time when the R (tumor‑reactive) proportion drops below 0.5
%      - t_P : time of peak P (progenitor exhausted) proportion
%      - t_I : time of peak I (intermediate exhausted) proportion
%      - t_T : time when the T (terminal exhausted) proportion rises above 0.25
%
%    For each characteristic time, the script generates a ridge plot showing
%    the probability density distributions of the three conditions. Each
%    ridge includes a shaded area under the density curve and a vertical
%    offset for clarity. The mean value for each condition is annotated on
%    the plot, and a Kruskal‑Wallis test is performed to compare the three
%    groups.
%
%  INPUT DATA:
%    Population dynamics files (R_VP_P*.mat, P_VP_P*.mat, I_VP_P*.mat,
%    T_VP_P*.mat) located in './Data/PopDynamics/'. Each file contains a
%    matrix with rows = time points (0:0.01:25 days) and columns = 100
%    simulation runs per condition.
%
%  OUTPUT:
%    A single figure (28 cm wide × 6 cm high) with four subplots (one per
%    characteristic time). 
%
%  DEPENDENCIES:
%    - MATLAB Statistics and Machine Learning Toolbox (for kruskalwallis)
% ========================================================================

%% 1. LOAD AND PREPROCESS DATA FOR ALL CONDITIONS (OPTIMISED WITH LOOPS)
% Define condition labels and state names.
conditions = {'P1', 'P2', 'P3'};
states = {'R', 'P', 'I', 'T'};
nCond = length(conditions);
nStates = length(states);
nSim = 100;                     % number of simulation runs (columns per file)
t = 0:0.01:25;                  % time vector (days)

% Preallocate a cell array to store proportions for each condition and state.
% proportions{condIdx, stateIdx} will be a matrix (time × nSim).
proportions = cell(nCond, nStates);

for i = 1:nCond
    cond = conditions{i};
    
    % Load raw absolute counts for the four cell states.
    R_raw = cell2mat(struct2cell(load(['./Data/PopDynamics/R_VP_' cond '.mat'])));
    P_raw = cell2mat(struct2cell(load(['./Data/PopDynamics/P_VP_' cond '.mat'])));
    I_raw = cell2mat(struct2cell(load(['./Data/PopDynamics/I_VP_' cond '.mat'])));
    T_raw = cell2mat(struct2cell(load(['./Data/PopDynamics/T_VP_' cond '.mat'])));
    
    % Total T‑cell population = R + P + I + T (tumour cells not included).
    All = R_raw + P_raw + I_raw + T_raw;
    
    % Compute proportions of each subset relative to the total.
    R_prop = R_raw ./ All;
    P_prop = P_raw ./ All;
    I_prop = I_raw ./ All;
    T_prop = T_raw ./ All;
    
    % Remove initial transient artefacts by setting the first time point
    % equal to the second time point (avoids unrealistic early spikes).
    R_prop(1,:) = R_prop(2,:);
    P_prop(1,:) = P_prop(2,:);
    I_prop(1,:) = I_prop(2,:);
    T_prop(1,:) = T_prop(2,:);
    
    % Store in the cell array.
    proportions{i,1} = R_prop;
    proportions{i,2} = P_prop;
    proportions{i,3} = I_prop;
    proportions{i,4} = T_prop;
end

%% 2. COMPUTE CHARACTERISTIC TIMES FOR EACH STATE AND CONDITION
% Preallocate matrices (conditions × simulations) for the four times.
tau_R = zeros(nCond, nSim);
tau_P = zeros(nCond, nSim);
tau_I = zeros(nCond, nSim);
tau_T = zeros(nCond, nSim);

% Threshold definitions.
threshold_R = 0.5;   % R proportion falls below this value.
threshold_T = 0.25;  % T proportion rises above this value.

% Loop over conditions.
for i = 1:nCond
    R_prop = proportions{i,1};
    P_prop = proportions{i,2};
    I_prop = proportions{i,3};
    T_prop = proportions{i,4};
    
    for k = 1:nSim
        % t_R: first time when R_prop drops below threshold_R.
        idx = find(R_prop(:,k) <= threshold_R, 1, 'first');
        tau_R(i,k) = t(idx);
        
        % t_P: time of maximum P_prop.
        [~, idx] = max(P_prop(:,k));
        tau_P(i,k) = t(idx);
        
        % t_I: time of maximum I_prop.
        [~, idx] = max(I_prop(:,k));
        tau_I(i,k) = t(idx);
        
        % t_T: first time when T_prop rises above threshold_T.
        idx = find(T_prop(:,k) >= threshold_T, 1, 'first');
        tau_T(i,k) = t(idx);
    end
end

%% 3. PLOT RIDGE PLOTS (PROBABILITY DENSITY) FOR THE FOUR CHARACTERISTIC TIMES
% Parameters for ridge plots.
bin_width = 0.2;              % histogram bin width for density estimation
y_offset = [0.1, 0.8, 1.5];   % vertical offsets for the three condition curves
ylablelist = 0.15:0.25:0.65;  % normalised y‑positions for mean value annotations
colors = [0 87 202; 8 134 233; 113 203 255] / 255;  % RGB (Control, Anti‑PD‑1, Combination)
alpha = 0.8;                  % transparency of the filled density areas
linewidth = 1;                % edge line width
beta = 1.5;                   % extra Y margin above the highest curve
FontSize = 10;                % axes font size
TitleFontSize = 11;           % subplot title font size

% Create figure with a fixed size (28 cm wide × 6 cm high).
figure('Units', 'centimeters', 'Position', [2, 2, 28, 6]);

% Define subplot layout: 1 row, 4 columns with manual positioning.
leftMargin = 0.08;
rightMargin = 0.05;
bottomMargin = 0.20;
topMargin = 0.12;
gap = 0.04;
nSubplots = 4;
subplotWidth = (1 - leftMargin - rightMargin - (nSubplots-1)*gap) / nSubplots;

% Configuration for each subplot: {data_cell, xlabel, state_name}
% data_cell = {condition1, condition2, condition3} each being a 1×nSim vector.
subplotData = {
    {tau_R(1,:), tau_R(2,:), tau_R(3,:)}, 't_R (days)', 'R';
    {tau_P(1,:), tau_P(2,:), tau_P(3,:)}, 't_P (days)', 'P';
    {tau_I(1,:), tau_I(2,:), tau_I(3,:)}, 't_I (days)', 'I';
    {tau_T(1,:), tau_T(2,:), tau_T(3,:)}, 't_T (days)', 'T'
};

% Loop over the four characteristic times.
for i = 1:nSubplots
    % Compute subplot position.
    left = leftMargin + (i-1) * (subplotWidth + gap);
    bottom = bottomMargin;
    width = subplotWidth;
    height = 1 - bottomMargin - topMargin;
    
    ax = subplot('Position', [left, bottom, width, height]);
    hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');
    
    data_cell = subplotData{i, 1};
    xlabel_str = subplotData{i, 2};
    state_name = subplotData{i, 3};
    
    % Determine the common x‑range across the three conditions.
    all_data = [data_cell{1}(:); data_cell{2}(:); data_cell{3}(:)];
    xmin = min(all_data); xmax = max(all_data);
    x_range = [xmin, xmax] + 0.1 * (xmax - xmin) * [-1, 1];
    
    % Draw density curves for each condition.
    for j = 1:3
        vec = data_cell{j}(:);
        % Compute density via histogram (helper function below).
        [x, dens] = compute_density(vec, bin_width, x_range);
        % Shift the density vertically.
        y_shifted = dens + y_offset(j);
        % Create a filled polygon (density area) from baseline to density.
        x_poly = [x, fliplr(x)];
        y_poly = [y_shifted, repmat(y_offset(j), size(x))];
        fill(ax, x_poly, y_poly, colors(j,:), ...
            'FaceAlpha', alpha, 'EdgeColor', colors(j,:), 'LineWidth', linewidth);
        
        % Annotate the mean value for this condition.
        mean_val = mean(vec);
        text(0.51, ylablelist(j), ['Average: ', sprintf('%.2f', mean_val), ' day'], ...
            'Interpreter', 'tex', 'Units', 'normalized', 'FontSize', FontSize-2);
    end
    
    % Perform Kruskal‑Wallis test to compare the three groups.
    data_kw = [data_cell{1}(:); data_cell{2}(:); data_cell{3}(:)];
    group = [ones(nSim,1); 2*ones(nSim,1); 3*ones(nSim,1)];
    [p_kw, ~, ~] = kruskalwallis(data_kw, group, 'off');
    % Display the p‑value in the top‑left corner.
    text(0.15, 0.9, ['Kruskal-Wallis ', sprintf('p = %.2e', p_kw)], ...
        'Units', 'normalized', 'FontSize', FontSize-2);
    
    % Axis settings.
    xlim(ax, x_range);
    ylim(ax, [0, max(y_offset) + beta]);
    xlabel(ax, xlabel_str, 'Interpreter', 'tex', 'FontSize', FontSize);
    title(ax, 'Probability density', 'Interpreter', 'tex', 'FontSize', TitleFontSize);
    % Set y‑axis ticks to the offset values and label them as conditions.
    set(ax, 'YTick', y_offset, 'YTickLabel', {'A', 'B', 'C'}, 'FontSize', FontSize-1);
end

%% 4. HELPER FUNCTION: COMPUTE PROBABILITY DENSITY
function [x_centers, density] = compute_density(data, bin_width, x_range)
% COMPUTE_DENSITY  Estimate probability density via histogram.
%
%   [x_centers, density] = compute_density(data, bin_width, x_range)
%   computes the normalised density (integral = 1) for a given data vector
%   using fixed‑width bins. The bin edges are determined by x_range and
%   bin_width; the output density values correspond to the bin centres.
%
%   Inputs:
%       data      - vector of observed values
%       bin_width - width of each histogram bin
%       x_range   - [min, max] defining the plotting range (edges extended)
%
%   Outputs:
%       x_centers - vector of bin centre positions
%       density   - vector of density values (sum(density)*bin_width ≈ 1)

edges = x_range(1) : bin_width : x_range(2);
x_centers = edges(1:end-1) + bin_width/2;
counts = histcounts(data, edges);
density = counts / (length(data) * bin_width);
end
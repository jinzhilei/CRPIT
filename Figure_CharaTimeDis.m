%% Characteristic Times: Ridge Plots
% Load population dynamics data for 3 conditions (P1, P2, P3), compute
% characteristic times for the 4 T-cell states (R, P, I, T), and plot
% their kernel density distributions (ridge plots) with mean markers.

%% 1. Load and preprocess data
conditions = {'P1', 'P2', 'P3'};
states = {'R', 'P', 'I', 'T'};
nCond = length(conditions);
nStates = length(states);
nSim = 100;                % simulations per condition (matrix columns)
t = 0:0.01:25;             % time vector (days)

% proportions{condIdx, stateIdx}: matrix of size (time x nSim)
proportions = cell(nCond, nStates);

for i = 1:nCond
    cond = conditions{i};

    % Load raw counts
    R_raw = cell2mat(struct2cell(load(['./Data/PopDynamics/R_VP_' cond '.mat'])));
    P_raw = cell2mat(struct2cell(load(['./Data/PopDynamics/P_VP_' cond '.mat'])));
    I_raw = cell2mat(struct2cell(load(['./Data/PopDynamics/I_VP_' cond '.mat'])));
    T_raw = cell2mat(struct2cell(load(['./Data/PopDynamics/T_VP_' cond '.mat'])));

    % Proportions within the exhausted pool (R + P + I + T)
    All = R_raw + P_raw + I_raw + T_raw;
    R_prop = R_raw ./ All;
    P_prop = P_raw ./ All;
    I_prop = I_raw ./ All;
    T_prop = T_raw ./ All;

    % Replace first time point with second to remove initial transient
    R_prop(1,:) = R_prop(2,:);
    P_prop(1,:) = P_prop(2,:);
    I_prop(1,:) = I_prop(2,:);
    T_prop(1,:) = T_prop(2,:);

    % Store into cell array
    proportions{i,1} = R_prop;
    proportions{i,2} = P_prop;
    proportions{i,3} = I_prop;
    proportions{i,4} = T_prop;
end

%% 2. Compute characteristic times
% tau_R = time when R first drops below 0.5
% tau_T = time when T first rises above 0.25
% tau_P = time of P peak
% tau_I = time of I peak
tau_R = zeros(nCond, nSim);
tau_P = zeros(nCond, nSim);
tau_I = zeros(nCond, nSim);
tau_T = zeros(nCond, nSim);

threshold_R = 0.5;
threshold_T = 0.25;

for i = 1:nCond
    R_prop = proportions{i,1};
    P_prop = proportions{i,2};
    I_prop = proportions{i,3};
    T_prop = proportions{i,4};

    for k = 1:nSim
        % tau_R
        idx = find(R_prop(:,k) <= threshold_R, 1, 'first');
        tau_R(i,k) = t(idx);

        % tau_P
        [~, idx] = max(P_prop(:,k));
        tau_P(i,k) = t(idx);

        % tau_I
        [~, idx] = max(I_prop(:,k));
        tau_I(i,k) = t(idx);

        % tau_T
        idx = find(T_prop(:,k) >= threshold_T, 1, 'first');
        tau_T(i,k) = t(idx);
    end
end

%% 3. Plot ridge plots for the four characteristic times
% Ridge plot parameters
numDensityPoints = 100;         % common KDE evaluation grid size
y_offset = [0.1, 0.8, 1.5];     % vertical offsets for the 3 conditions
ylablelist = 0.15:0.35:0.85;    % normalized y-positions for the mean text
colors = [0 87 202; 8 134 233; 113 203 255] / 255;
alpha = 0.8;
linewidth = 1;
beta = 0.5;                     % extra Y margin above the highest curve
FontSize = 10;
TitleFontSize = 11;

% Figure size in centimeters
figure('Units', 'centimeters', 'Position', [2, 2, 28, 6]);

% Manual subplot layout (normalized units)
leftMargin = 0.08;
rightMargin = 0.05;
bottomMargin = 0.20;
topMargin = 0.12;
gap = 0.04;
nSubplots = 4;
subplotWidth = (1 - leftMargin - rightMargin - (nSubplots-1)*gap) / nSubplots;

% {data for cond1/2/3}, xlabel, state name
subplotData = {
    {tau_R(1,:), tau_R(2,:), tau_R(3,:)}, 't_R (days)', 'R';
    {tau_P(1,:), tau_P(2,:), tau_P(3,:)}, 't_P (days)', 'P';
    {tau_I(1,:), tau_I(2,:), tau_I(3,:)}, 't_I (days)', 'I';
    {tau_T(1,:), tau_T(2,:), tau_T(3,:)}, 't_T (days)', 'T'
};

for i = 1:nSubplots
    % Subplot position
    left = leftMargin + (i-1) * (subplotWidth + gap);
    bottom = bottomMargin;
    width = subplotWidth;
    height = 1 - bottomMargin - topMargin;

    ax = subplot('Position', [left, bottom, width, height]);
    hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');

    data_cell  = subplotData{i, 1};
    xlabel_str = subplotData{i, 2};

    % Common x-range across all 3 conditions (with 10% padding)
    all_data = [data_cell{1}(:); data_cell{2}(:); data_cell{3}(:)];
    xmin = min(all_data); xmax = max(all_data);
    x_range = [xmin, xmax] + 0.1 * (xmax - xmin) * [-1, 1];

    % Draw one density curve per condition
    mean_values = zeros(1, 3);
    mean_y_positions = zeros(1, 3);
    for j = 1:3
        vec = data_cell{j}(:);
        [x, dens] = compute_kde_density(vec, numDensityPoints, x_range);
        y_shifted = dens + y_offset(j);

        % Filled density curve
        x_poly = [x, fliplr(x)];
        y_poly = [y_shifted, repmat(y_offset(j), size(x))];
        fill(ax, x_poly, y_poly, colors(j,:), ...
            'FaceAlpha', alpha, 'EdgeColor', colors(j,:), 'LineWidth', linewidth);

        % Mean marker position and label
        mean_val = mean(vec);
        mean_density = interp1(x, dens, mean_val, 'linear', 'extrap');
        mean_values(j) = mean_val;
        mean_y_positions(j) = y_offset(j) + mean_density;
        text(0.58, ylablelist(j), ['Mean: ', sprintf('%.2f', mean_val), ' day'], ...
            'Interpreter', 'tex', 'Units', 'normalized', 'FontSize', FontSize-2);
    end

    % Grey dotted line joining the 3 means, plus black markers
    plot(ax, mean_values, mean_y_positions, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
    plot(ax, mean_values, mean_y_positions, 'ko', ...
        'MarkerFaceColor', 'k', 'MarkerSize', 4);

    % Axis settings
    xlim(ax, x_range);
    ylim(ax, [0, max(y_offset) + beta]);
    xlabel(ax, xlabel_str, 'Interpreter', 'tex', 'FontSize', FontSize);
    title(ax, 'Probability density', 'Interpreter', 'tex', 'FontSize', TitleFontSize);
    set(ax, 'YTick', y_offset, 'YTickLabel', {'A', 'B', 'C'}, 'FontSize', FontSize-1);
end

%% 4. Helper function: kernel density estimate
function [x_grid, density] = compute_kde_density(data, numPoints, x_range)
% Estimate a smooth probability density on a shared grid.
x_grid = linspace(x_range(1), x_range(2), numPoints);
density = ksdensity(data, x_grid);
end
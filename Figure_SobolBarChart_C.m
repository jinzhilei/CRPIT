% Sensitivity Analysis Bar Plots for Tumor Cell Model
% =========================================================================
% SCRIPT:  Sensitivity Analysis Bar Plots
%
% PURPOSE:
%   This script visualises the results of a Sobol' global sensitivity
%   analysis for the tumour cell population (state C) in the T cell
%   exhaustion model. It loads pre‑computed total‑order (STi) and
%   first‑order (Si) sensitivity indices from the Sobol' analysis and
%   creates two bar charts:
%     - Figure 1: Total‑order sensitivity indices (STi) for tumour cells
%     - Figure 2: First‑order sensitivity indices (Si) for tumour cells
%
%   Each figure displays the sensitivity indices for three time points
%   (days 5, 15, and 25) side‑by‑side for each parameter. Bars are
%   colour‑coded by parameter, and transparency levels distinguish
%   the different time points (lighter → earlier, more opaque → later).
%
% INPUT DATA:
%   - Sensitivity index matrices:
%       ./Data/Sobol/STi_C.mat  (total‑order indices for tumour cells)
%       ./Data/Sobol/Si_C.mat   (first‑order indices for tumour cells)
%     Each file contains a matrix where column (2*i‑1) corresponds to the
%     i‑th time point (i = 1,2,3 for days 5, 15, 25).
%   - ColorMatrix.m (function that returns RGB colours for parameters)
%
% OUTPUT:
%   Two figures saved in the './Figure/' directory:
%     - Figure_SobolToTal_C.{png, pdf}
%     - Figure_SobolFirst_C.{png, pdf}
%
% DEPENDENCIES:
%   - ColorMatrix.m (user‑defined function)
% =========================================================================

clear; clc; close all;

%% 1. LOAD SENSITIVITY DATA FOR TUMOUR CELLS (C)
% Preallocate matrices: 3 rows (time points) × 10 columns (parameters)
data_STi = zeros(3, 10);   % Total‑order indices
data_Si  = zeros(3, 10);   % First‑order indices

for i = 1:3   % Loop over the three time points (days 5, 15, 25)
    % Load total‑order indices for tumour cells (C)
    % The file contains a matrix where column (2*i‑1) corresponds to the
    % i‑th time point.
    STi_data = load('Data/Sobol/STi_C.mat').STi_C;
    data_STi(i, :) = max(STi_data(:, 2*i-1)', 0);
    
    % Load first‑order indices for tumour cells (C)
    Si_data = load('Data/Sobol/Si_C.mat').Si_C;
    data_Si(i, :)  = max(Si_data(:, 2*i-1)', 0);
end

% Replace any negative indices (due to numerical errors) with zero.
data_STi(data_STi < 0) = 0;
data_Si(data_Si < 0)   = 0;

%% 2. COLOUR SETUP FOR THE 10 MODEL PARAMETERS
% The function ColorMatrix() returns a cell array of RGB colour values.
% We extract colours for the parameters in the order they appear in
% Parameter_var (see below).
Color = ColorMatrix();

% Extract colours for the 10 parameters (indices correspond to the order:
% alpha_c, K_c, N, K_t, phi_p, K_P, phi_i, K_I, phi_t, K_T).
% Note: The original code uses specific cell indices; these must match the
% structure returned by ColorMatrix().
Colors_params = [cell2mat(Color(1,1)); cell2mat(Color(1,3)); cell2mat(Color(1,4)); 
            cell2mat(Color(1,6)); cell2mat(Color(1,7)); cell2mat(Color(1,9)); 
            cell2mat(Color(1,10)); cell2mat(Color(1,11)); cell2mat(Color(1,13)); cell2mat(Color(1,14))];

% Parameter names in LaTeX format for axis labels.
Parameter_var = {'$\alpha_C$', '$K_C$', '$N$', '$K_Q$', '$\varphi_P$', ...
    '$K_P$', '$\varphi_I$', '$K_I$', '$\varphi_T$', '$K_T$'};

%% 3. COMMON PLOTTING SETTINGS
% Transparency levels for the three time points: earlier days are more
% transparent, later days are more opaque.
alpha_vals = [0.4, 0.7, 1.0];
time_labels = {'Day 5', 'Day 15', 'Day 25'};
x_positions = 1:10;              % x‑axis positions for each parameter
bar_width = 0.25;                % width of each bar
x_offset = [-bar_width, 0, bar_width];   % offsets to place three bars per parameter
FontSize = 7;

%% 4. FIGURE 1: TOTAL‑ORDER SENSITIVITY INDICES (STi)
% This figure displays the total‑order indices for tumour cells at the
% three time points, with bars grouped by parameter and distinguished by
% transparency.
figure('Name', 'Total-order sensitivity indices');
hold on; box on; grid on;

for t = 1:3   % Loop over time points
    y = data_STi(t, :);
    x_centers = x_positions + x_offset(t);
    for p = 1:10
        % Draw each bar individually to allow per‑bar colour and alpha.
        bar(x_centers(p), y(p), bar_width, ...
            'FaceColor', Colors_params(p, :), ...
            'FaceAlpha', alpha_vals(t), ...
            'EdgeColor', 'none');
    end
end

% Axes formatting.
xticks(x_positions);
xticklabels(Parameter_var);
title('Total-order sensitivity index (C)');
xlim([0.5, 9.5]); ylim([0, 1]);
set(gca, 'TickLabelInterpreter', 'latex'); 

% Create a custom legend using invisible patches that match the transparency
% levels of the three time points.
legend_handles = gobjects(1, 3);
for t = 1:3
    legend_handles(t) = patch(NaN, NaN, 'k', 'FaceAlpha', alpha_vals(t), 'EdgeColor', 'none');
end
legend(legend_handles, time_labels, 'Location', 'best', 'FontSize', FontSize-3);

% Apply font size.
set(gca, 'FontSize', FontSize);

% Export Figure 1.
set(gcf, 'unit', 'centimeters', 'position', [1, 18, 7, 2.25]);
print('Figure/Figure_SobolToTal_C', '-dpng', '-r80');
orient landscape; print('Figure/Figure_SobolToTal_C', '-dpdf', '-r80');

%% 5. FIGURE 2: FIRST‑ORDER SENSITIVITY INDICES (Si)
% This figure displays the first‑order indices for tumour cells, using the
% same layout and colour scheme as Figure 1.
figure('Name', 'First-order sensitivity indices');
hold on; box on; grid on;

for t = 1:3
    y = data_Si(t, :);
    x_centers = x_positions + x_offset(t);
    for p = 1:10
        bar(x_centers(p), y(p), bar_width, ...
            'FaceColor', Colors_params(p, :), ...
            'FaceAlpha', alpha_vals(t), ...
            'EdgeColor', 'none');
    end
end

xticks(x_positions);
xticklabels(Parameter_var);
title('First-order sensitivity index (C)');
xlim([0.5, 9.5]); ylim([0, 1]);
set(gca, 'TickLabelInterpreter', 'latex'); 
set(gca, 'FontSize', FontSize);

% Export Figure 2.
set(gcf, 'unit', 'centimeters', 'position', [1, 18, 7, 2.25]);
print('Figure/Figure_SobolFirst_C', '-dpng', '-r80');
orient landscape; print('Figure/Figure_SobolFirst_C', '-dpdf', '-r80');
%% Total-order Sobol timing sensitivities
% Load SobolResults.mat and draw four grouped bars per parameter for
% the four characteristic times t_R^(1/2), t_P^*, t_I^*, t_T^(1/4).

clear; clc; close all;

% Paths
thisDir  = fileparts(mfilename('fullpath'));
dataFile = fullfile(thisDir, 'Data', 'Sobol', 'SobolResults.mat');
outDir   = fullfile(thisDir, 'Figure', 'Sobol');

% Load results
S = load(dataFile, 'SobolResults');
results = S.SobolResults;

% Plot settings
timingNames  = {'tR_half', 'tP_peak', 'tI_peak', 'tT_quarter'};
timingLabels = {'$t_R^{1/2}$', '$t_P^*$', '$t_I^*$', '$t_T^{1/4}$'};
labels = {'$\alpha_c$', '$K_c$', '$N$', '$K_Q$', ...
          '$\varphi_p$', '$K_P$', '$\varphi_i$', '$K_I$', ...
          '$\varphi_t$', '$K_T$'};
colors = timing_colors();

% One column per characteristic time
Y = zeros(numel(labels), numel(timingNames));
for ti = 1:numel(timingNames)
    col = timing_column(results, timingNames{ti}, ti);
    v = results.indices.total(:, col);
    Y(:, ti) = max(v(:), 0);
end

% One figure with four bars per parameter
draw_bar_chart(Y, labels, timingLabels, colors, ...
    'Total-order sensitivity indices of characteristic times');


function draw_bar_chart(Y, labels, timingLabels, colors, ttl)
% Grouped bars: one group per parameter, bars = 4 characteristic times.
fs = 8;

figure('Units', 'centimeters', 'Position', [1, 16, 12, 3]);
ax = axes('Position', [0.075, 0.19, 0.91, 0.68]);
h = bar(ax, Y, 'grouped', 'BarWidth', 0.84);

% One color per characteristic time
for ti = 1:numel(h)
    h(ti).FaceColor = colors(ti, :);
    h(ti).EdgeColor = 'none';
end

% Axes styling
box(ax, 'on'); grid(ax, 'on');
set(ax, 'XTick', 1:numel(labels), 'XTickLabel', labels, ...
    'TickLabelInterpreter', 'latex', 'FontSize', fs, ...
    'Layer', 'top', 'GridAlpha', 0.18);
xlim(ax, [0.5, numel(labels) + 0.5]);
ylim(ax, [0, 1]);
ylabel(ax, '$S_{T,i}$', 'Interpreter', 'latex', 'FontSize', fs);
title(ax, ttl, 'FontSize', fs + 1, 'FontWeight', 'normal');

% Legend: 4 columns, horizontal, northwest
legend(ax, h, timingLabels, 'Interpreter', 'latex', ...
    'Location', 'northwest', 'Orientation', 'horizontal', ...
    'NumColumns', 4, 'FontSize', fs - 1, 'Box', 'off');
set(gca, 'FontName', 'Arial');
end


function colors = timing_colors()
% R, P, I and T colors selected from row 1 of ColorMatrix.m.
colors = [255,   0,   0; ...
          255, 165,   0; ...
            0, 175, 240; ...
            0, 127, 255] ./ 255;
end


function col = timing_column(results, name, ti)
% Locate the output column for a given characteristic time.
cand = find(strcmp(results.outputTypes, 'timing'));
if isfield(results, 'outputNames')
    k = find(strcmpi(results.outputNames, name), 1);
    if ~isempty(k) && ismember(k, cand)
        col = k;
        return;
    end
end
col = cand(ti);
end

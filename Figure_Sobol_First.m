%% First-order Sobol indices for C, R, P, I, T
% Load saved results and draw one grouped bar chart per state.
% Alpha values distinguish days 5, 15, and 25.

clear; clc; close all;

% Paths
thisDir  = fileparts(mfilename('fullpath'));
dataFile = fullfile(thisDir, 'Data', 'Sobol', 'SobolResults.mat');
outDir   = fullfile(thisDir, 'Figure', 'Sobol');

% Load results
S = load(dataFile, 'SobolResults');
results = S.SobolResults;

% Plot settings
days   = [5, 15, 25];                 % days to compare
states = {'C', 'R', 'P', 'I', 'T'};   % state variables
labels = {'$\alpha_c$', '$K_c$', '$N$', '$K_Q$', ...
          '$\varphi_p$', '$K_P$', '$\varphi_i$', '$K_I$', ...
          '$\varphi_t$', '$K_T$'};     % parameter labels (LaTeX)
colors = parameter_colors();          % one color per parameter

% One figure per state: 3 bars (days) per parameter
for si = 1:numel(states)
    Y = zeros(numel(days), numel(labels));
    for di = 1:numel(days)
        col = state_column(results, states{si}, days(di), si);
        v = results.indices.first(:, col);   
        Y(di, :) = max(v(:), 0).';              
    end

    draw_bar_chart(Y, labels, colors, days, ...
        sprintf('First-order sensitivity index (%s)', states{si}));
end


function draw_bar_chart(Y, labels, colors, days, ttl)
% Draw grouped bars: one group per parameter, bars = days (by alpha).

alpha = [0.40, 0.70, 1.00];   % transparency for day 5 / 15 / 25
w = 0.25;                     % bar width
x = 1:numel(labels);          % parameter x-positions
offsets = [-w, 0, w];         % offsets within each group
fs = 7;

figure('Units', 'centimeters', 'Position', [1, 18, 10, 3.5]);
ax = axes;
hold on; box on; grid on;

% Bars: loop over days, then parameters
for di = 1:numel(days)
    for pi = 1:numel(labels)
        bar(x(pi) + offsets(di), Y(di, pi), w, ...
            'FaceColor', colors(pi, :), ...
            'FaceAlpha', alpha(di), 'EdgeColor', 'none');
    end
end

% Axes styling
set(ax, 'XTick', x, 'XTickLabel', labels, ...
    'TickLabelInterpreter', 'latex', 'FontSize', fs, ...
    'Layer', 'top', 'GridAlpha', 0.18);
xlim([0.5, numel(labels) + 0.5]);
ylim([0, 1]);
ylabel('$S_i$', 'Interpreter', 'latex', 'FontSize', fs);
title(ttl, 'FontSize', fs, 'FontWeight', 'normal');

% Legend: dummy patches with matching alpha for each day
h = gobjects(1, numel(days));
for di = 1:numel(days)
    h(di) = patch(NaN, NaN, [0.2 0.2 0.2], ...
        'FaceAlpha', alpha(di), 'EdgeColor', 'none');
end
legend(h, arrayfun(@(d) sprintf('Day %g', d), days, 'Uni', false), ...
    'Location', 'northeast', 'FontSize', 4, 'Box', 'off');
set(gca, 'FontName', 'Arial');
end


function colors = parameter_colors()
% Row 1 and columns [1 3 4 6 7 9 10 11 13 14] of ColorMatrix.m.
colors = [221,   0,   0; ...
          221,  88,   0; ...
          221, 133,   0; ...
          177, 221,   0; ...
           44, 221,   0; ...
            0, 221, 221; ...
            0, 177, 221; ...
            0,  88, 221; ...
          133,   0, 221; ...
          221,   0, 133] ./ 255;
end


function col = state_column(results, name, day, si)
% Locate the output column for a given state and day.
cand = find(strcmp(results.outputTypes, 'state') & results.outputDays == day);
if isfield(results, 'outputNames')
    names = string(results.outputNames(cand));
    k = find(strcmpi(names, string(sprintf('%s_day_%g', name, day))), 1);
    if ~isempty(k)
        col = cand(k);
        return;
    end
end
col = cand(si);
end

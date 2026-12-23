%% Second-order Sobol interaction networks for C, R, P, I, T
% Load results and draw one 1x3 network figure per state (days 5, 15, 25).
% Encoding: node size = first-order, outline width = total-order,
%           edge width = second-order.

clear; clc; close all;

% Paths
thisDir  = fileparts(mfilename('fullpath'));
dataFile = fullfile(thisDir, 'Data', 'Sobol', 'SobolResults.mat');
outDir   = fullfile(thisDir, 'Figure', 'Sobol');

% Load results
S = load(dataFile, 'SobolResults');
results = S.SobolResults;

% Plot settings
days   = [5, 15, 25];
states = {'C', 'R', 'P', 'I', 'T'};
labels = {'$\alpha_c$', '$K_c$', '$N$', '$K_Q$', ...
          '$\varphi_p$', '$K_P$', '$\varphi_i$', '$K_I$', ...
          '$\varphi_t$', '$K_T$'};
[edgeColors, faceColors] = parameter_colors();

% Node layout on unit circle
nP = numel(labels);
theta = linspace(0, 2*pi, nP + 1);
theta = theta(1:end-1) + pi/2;
nodeX = cos(theta);
nodeY = sin(theta);

% One 1x3 figure per state (days 5, 15, 25)
for si = 1:numel(states)
    first  = zeros(nP, numel(days));
    total  = zeros(nP, numel(days));
    second = zeros(nP, nP, numel(days));

    for di = 1:numel(days)
        col = state_column(results, states{si}, days(di), si);
        f = results.indices.first(:, col);
        t = results.indices.total(:, col);
        s = results.indices.second(:, :, col);

        % Clip negatives for visual encoding
        first(:, di)  = max(f, 0);
        total(:, di)  = max(t, 0);
        s(1:nP+1:end) = 0;
        second(:, :, di) = max(s, 0);
    end

    % Shared scale across days
    markerSizes = scale_to_range(first, 6, 9);
    lineWidths  = scale_to_range(total, 0.25, 1.5);
    maxSecond   = max(second(:));

    figure('Units', 'centimeters', 'Position', [1, 18, 17, 5.5]);
    tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    for di = 1:numel(days)
        ax = nexttile(tl, di);
        draw_network(ax, second(:, :, di), markerSizes(:, di), ...
            lineWidths(:, di), maxSecond, nodeX, nodeY, labels, ...
            edgeColors, faceColors);
        title(ax, sprintf('Day %g', days(di)), ...
            'FontSize', 8, 'FontWeight', 'normal');
    end
    set(gca, 'FontName', 'Arial');
end


function draw_network(ax, second, markerSizes, lineWidths, maxSecond, ...
        nodeX, nodeY, labels, edgeColors, faceColors)
% Draw interaction edges, then nodes, then labels.
nP = numel(labels);
hold(ax, 'on');

% Interactions first (nodes on top)
for i = 1:nP-1
    for j = i+1:nP
        v = second(i, j);
        if v <= 0 || maxSecond <= 0
            continue;
        end
        lw = 0.5 + 1.5 * (v / maxSecond)^2;
        plot(ax, [nodeX(i), nodeX(j)], [nodeY(i), nodeY(j)], ...
            'Color', [0.68, 0.68, 0.68], 'LineWidth', lw);
    end
end

% Nodes
for i = 1:nP
    plot(ax, nodeX(i), nodeY(i), 'o', ...
        'MarkerSize', markerSizes(i), ...
        'MarkerFaceColor', faceColors(i, :), ...
        'MarkerEdgeColor', edgeColors(i, :), ...
        'LineWidth', lineWidths(i));
end

% Labels outside the circle
rLabel = 1.16;
for i = 1:nP
    a = atan2(nodeY(i), nodeX(i));
    [ha, va] = label_alignment(a);
    text(ax, rLabel*cos(a), rLabel*sin(a), labels{i}, ...
        'FontSize', 7, 'HorizontalAlignment', ha, 'VerticalAlignment', va, ...
        'Interpreter', 'latex');
end

axis(ax, 'equal');
axis(ax, [-1.35, 1.35, -1.35, 1.35]);
axis(ax, 'off');
end


function [ha, va] = label_alignment(angle)
% Choose text alignment based on label angle.
if cos(angle) > 0.35
    ha = 'left';
elseif cos(angle) < -0.35
    ha = 'right';
else
    ha = 'center';
end
if sin(angle) > 0.35
    va = 'bottom';
elseif sin(angle) < -0.35
    va = 'top';
else
    va = 'middle';
end
end


function scaled = scale_to_range(values, lo, hi)
% Linearly map values into [lo, hi]; constant input maps to midpoint.
mn = min(values(:));
mx = max(values(:));
if mx - mn <= eps(max([abs(mn), abs(mx), 1]))
    scaled = repmat((lo + hi) / 2, size(values));
else
    scaled = lo + (hi - lo) * (values - mn) / (mx - mn);
end
end


function [edgeColors, faceColors] = parameter_colors()
% Rows 1 and 3, columns [1 3 4 6 7 9 10 11 13 14] of ColorMatrix.m.
edgeColors = [221,   0,   0; ...
              221,  88,   0; ...
              221, 133,   0; ...
              177, 221,   0; ...
               44, 221,   0; ...
                0, 221, 221; ...
                0, 177, 221; ...
                0,  88, 221; ...
              133,   0, 221; ...
              221,   0, 133] ./ 255;
faceColors = [255,   0,   0; ...
              255, 102,   0; ...
              255, 153,   0; ...
              204, 255,   0; ...
               51, 255,   0; ...
                0, 255, 255; ...
                0, 204, 255; ...
                0, 102, 255; ...
              153,   0, 255; ...
              255,   0, 153] ./ 255;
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

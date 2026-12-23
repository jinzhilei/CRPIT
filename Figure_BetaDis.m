%% Beta Distribution Visualization
% Plot several Beta probability density functions (PDFs) with different
% shape parameters (a, b) on one set of axes. X-axis runs from 0 to tau,
% y-ticks are hidden, and a 3-column legend sits at the top.

% clear; close all; clc;   % (optional)

%% 1. Plot parameters
FontSize  = 10;                     % font size for axes labels and ticks
LineWidth = 1;                      % line width for all curves

%% 2. Figure setup
% Size in centimeters so the layout is resolution-independent.
figure();
set(gcf, 'Units', 'centimeters', 'Position', [2 2 14 5]);   % [left bottom width height]

hold on; grid on; box on;

%% 3. Plot six Beta distributions
% Each call returns x (abscissa), y (PDF), and shape parameters a, b
% (returned only for later use in the legend labels).

% Beta(1,4) - light blue
[x, y, a1, b1] = plotBetaDistribution(1, 4);
plot(x, y, 'LineWidth', 2, 'Color', [0 0 255]./255, 'LineWidth', LineWidth);

% Beta(2,6) - deep blue
[x, y, a2, b2] = plotBetaDistribution(2, 6);
plot(x, y, 'LineWidth', 2, 'Color', [30 144 255]./255, 'LineWidth', LineWidth);

% Beta(1,1) - uniform (lightest blue)
[x, y, a3, b3] = plotBetaDistribution(1, 1);
plot(x, y, 'LineWidth', 2, 'Color', [135 206 250]./255, 'LineWidth', LineWidth);

% Beta(4,4) - symmetric bell (light red)
[x, y, a4, b4] = plotBetaDistribution(4, 4);
plot(x, y, 'LineWidth', 2, 'Color', [250 128 114]./255, 'LineWidth', LineWidth);

% Beta(6,2) - right-skewed (orange)
[x, y, a5, b5] = plotBetaDistribution(6, 2);
plot(x, y, 'LineWidth', 2, 'Color', [255 99 71]./255, 'LineWidth', LineWidth);

% Beta(4,1) - left-skewed (red)
[x, y, a6, b6] = plotBetaDistribution(4, 1);
plot(x, y, 'LineWidth', 2, 'Color', [255 0 0]./255, 'LineWidth', LineWidth);

%% 4. Axes and labels
xlabel('s', 'FontSize', FontSize);
ylabel('Probability Density', 'FontSize', FontSize);
title('Beta Distribution', 'FontSize', FontSize+1);

% X ticks: only 0 and tau
xlim([0, 1]);
xticks([0, 1]);
xticklabels({'0', '\tau'});

% Hide y ticks
set(gca, 'YTick', []);
set(gca, 'YTickLabel', []);

%% 5. Legend
% Each entry is formatted as "a = X, b = Y".
legend(sprintf('a = %.0f, b = %.0f', a1, b1), ...
       sprintf('a = %.0f, b = %.0f', a2, b2), ...
       sprintf('a = %.0f, b = %.0f', a3, b3), ...
       sprintf('a = %.0f, b = %.0f', a4, b4), ...
       sprintf('a = %.0f, b = %.0f', a5, b5), ...
       sprintf('a = %.0f, b = %.0f', a6, b6), ...
       'Location', 'north', 'NumColumns', 3, ...
       'FontSize', FontSize-2, 'Box', 'off');

set(gca, 'FontSize', FontSize, 'FontName', 'Arial');

%% ========================================================================
%  Helper function
%  ========================================================================
function [x, y, a, b] = plotBetaDistribution(a, b)
%PLOTBETADISTRIBUTION Compute the Beta PDF.
%
%   [X, Y, A, B] = PLOTBETADISTRIBUTION(A, B) returns X (100 points in
%   [0, 1]) and Y = BetaPDF(X; A, B). Does not create a figure.
%
%   Notes:
%       - Uses BETAPDF if the Statistics Toolbox is available;
%         otherwise computes the PDF in the log domain for stability.
%       - When a < 1 or b < 1, the endpoint value is set to NaN to
%         avoid plotting artifacts.

    nPoints = 100;
    x = linspace(0, 1, nPoints);

    if exist('betapdf', 'file')
        y = betapdf(x, a, b);
    else
        % Log-domain evaluation: y = (1/B(a,b)) * x^(a-1) * (1-x)^(b-1)
        logy = (a-1) * log(x) + (b-1) * log(1-x) - betaln(a, b);
        y = exp(logy);

        % Handle boundary singularities
        if a < 1
            y(x == 0) = NaN;
        end
        if b < 1
            y(x == 1) = NaN;
        end
    end
end
%% Beta Distribution Visualization
% =========================================================================
% SCRIPT:  Beta Distribution Visualization
%
% PURPOSE:
%   Plots multiple Beta probability density functions (PDFs) with different
%   shape parameters (a, b) on a single figure. The x-axis is labelled from
%   0 to τ (tau), while the y-axis ticks are hidden for a clean appearance.
%   A legend with three columns is placed at the top of the figure.
%
%   This script is used to illustrate the shape flexibility of the Beta
%   distribution, which serves as the delay kernel in the T cell exhaustion
%   model.
%
% OUTPUT FILES:
%   - Figure_Tau_Beta.{jpg, png, pdf} saved in './Figure/'
%
% DEPENDENCIES:
%   - Statistics and Machine Learning Toolbox (for betapdf, optional)
%   - If the toolbox is not available, a manual log-domain computation is
%     used.
% =========================================================================

% Clear workspace, close figures, and clear command window (optional).
% Uncomment the line below if a clean workspace is desired.
% clear; close all; clc;

%% 1. PLOTTING PARAMETERS
% Define basic visual properties for all curves and axes.
FontSize = 10;                      % Font size for axes and labels
LineWidth = 1;                      % Line width for all curves

%% 2. CREATE FIGURE AND SET DIMENSIONS
% Create a new figure with a fixed size (14 cm wide, 5 cm high) suitable
% for inclusion in a manuscript or presentation.
figure();
set(gcf, 'Units', 'centimeters', 'Position', [2 2 14 5]);   % [left bottom width height]

% Enable overlay of multiple plots and display grid/box.
hold on; grid on; box on;

%% 3. GENERATE AND PLOT SIX BETA DISTRIBUTIONS
% Each call to plotBetaDistribution returns x (abscissa) and y (PDF values),
% along with the shape parameters a and b for legend labelling.

% Beta(1,4) – light blue curve (decreasing, heavy near 0).
[x, y, a1, b1] = plotBetaDistribution(1, 4);
plot(x, y, 'LineWidth', 2, 'Color', [0 0 255]./255, 'LineWidth', LineWidth);

% Beta(2,6) – deep blue curve (right‑skewed, peak near 0.2).
[x, y, a2, b2] = plotBetaDistribution(2, 6);
plot(x, y, 'LineWidth', 2, 'Color', [30 144 255]./255, 'LineWidth', LineWidth);

% Beta(1,1) – uniform distribution (flat, lightest blue).
[x, y, a3, b3] = plotBetaDistribution(1, 1);
plot(x, y, 'LineWidth', 2, 'Color', [135 206 250]./255, 'LineWidth', LineWidth);

% Beta(4,4) – symmetric bell‑shaped (light red).
[x, y, a4, b4] = plotBetaDistribution(4, 4);
plot(x, y, 'LineWidth', 2, 'Color', [250 128 114]./255, 'LineWidth', LineWidth);

% Beta(6,2) – left‑skewed, peak near 0.8 (orange).
[x, y, a5, b5] = plotBetaDistribution(6, 2);
plot(x, y, 'LineWidth', 2, 'Color', [255 99 71]./255, 'LineWidth', LineWidth);

% Beta(4,1) – decreasing, heavy near 1 (red).
[x, y, a6, b6] = plotBetaDistribution(4, 1);
plot(x, y, 'LineWidth', 2, 'Color', [255 0 0]./255, 'LineWidth', LineWidth);

%% 4. CUSTOMISE AXES AND LABELS
% Set axis labels and title.
xlabel('s', 'FontSize', FontSize);                     % x‑axis label (lag time)
ylabel('Probability Density', 'FontSize', FontSize);   % y‑axis label
title('Beta Distribution', 'FontSize', FontSize+1);    % figure title

% Set x‑axis limits and tick labels: show only 0 and τ (tau) to emphasise
% the support interval of the delay kernel.
xlim([0, 1]);
xticks([0, 1]);
xticklabels({'0', '\tau'});

% Hide y‑axis ticks and tick labels for a cleaner visual appearance.
set(gca, 'YTick', []);
set(gca, 'YTickLabel', []);

%% 5. ADD LEGEND (3 columns, placed at top, no box)
% Create a legend with descriptive strings (a, b values). Positioned at the
% top (outside the plot area) with three columns and no bounding box.
legend(sprintf('a = %.0f, b = %.0f', a1, b1), ...
       sprintf('a = %.0f, b = %.0f', a2, b2), ...
       sprintf('a = %.0f, b = %.0f', a3, b3), ...
       sprintf('a = %.0f, b = %.0f', a4, b4), ...
       sprintf('a = %.0f, b = %.0f', a5, b5), ...
       sprintf('a = %.0f, b = %.0f', a6, b6), ...
       'Location', 'north', 'NumColumns', 3, ...
       'FontSize', FontSize-2, 'Box', 'off');

% Apply uniform font settings to the current axes.
set(gca, 'FontSize', FontSize, 'FontName', 'Arial');

%% ========================================================================
%  HELPER FUNCTION: plotBetaDistribution
%  ========================================================================
function [x, y, a, b] = plotBetaDistribution(a, b)
% plotBetaDistribution  Compute the Beta probability density function (PDF).
%
%   [x, y] = plotBetaDistribution(a, b) returns vectors x (100 equally
%   spaced points in [0,1]) and y = BetaPDF(x; a, b). The function does not
%   create a new figure; it only returns the data for plotting.
%
%   Inputs:
%       a, b - Shape parameters of the Beta distribution (both > 0).
%
%   Outputs:
%       x - 1×N vector of abscissa values (0 to 1, linear spacing).
%       y - 1×N vector of PDF values at each x.
%       a, b - The same shape parameters (returned for convenience, e.g.,
%              for legend generation).
%
%   Implementation details:
%       - If the Statistics and Machine Learning Toolbox is available, the
%         built‑in function 'betapdf' is used.
%       - Otherwise, a manual computation in log‑domain is performed for
%         numerical stability:
%             log(PDF) = (a-1)*log(x) + (b-1)*log(1-x) - betaln(a,b)
%       - For shape parameters a < 1 or b < 1, the PDF becomes infinite at
%         the boundary x=0 or x=1. To avoid plotting artefacts, those
%         singular points are set to NaN.
%
%   See also: betapdf, betaln

    nPoints = 100;                         % Number of sample points

    % Create equally spaced x values from 0 to 1 (including endpoints).
    x = linspace(0, 1, nPoints);

    % Compute Beta PDF using either built‑in or manual method.
    if exist('betapdf', 'file')
        % Use built‑in function (requires Statistics and Machine Learning Toolbox).
        y = betapdf(x, a, b);
    else
        % Manual computation with log‑domain for numerical stability.
        % PDF: y = (1/B(a,b)) * x^(a-1) * (1-x)^(b-1)
        logy = (a-1) * log(x) + (b-1) * log(1-x) - betaln(a, b);
        y = exp(logy);

        % Handle singularities at endpoints when a<1 or b<1.
        if a < 1
            y(x == 0) = NaN;               % PDF → ∞ at x=0
        end
        if b < 1
            y(x == 1) = NaN;               % PDF → ∞ at x=1
        end
    end
end
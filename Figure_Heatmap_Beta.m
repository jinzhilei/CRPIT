%% Heatmap Visualization: Sensitivity of Summary Statistics to Parameters (a, b)
% =========================================================================
% SCRIPT:  Sensitivity Heatmaps for Beta Distribution Parameters
%
% PURPOSE:
%   Generates a 2×5 panel of heatmaps showing the sensitivity (correlation
%   or other metric) of nine summary statistics to the two parameters (a, b)
%   of the Beta distribution used as delay kernels in the T cell exhaustion
%   model.
%
%   Each heatmap corresponds to one summary statistic (e.g., mean tumour
%   volume AUC, proportion AUCs, characteristic times). The colour scale
%   ranges from blue (negative correlation) through white (zero) to red
%   (positive correlation). The 10th panel (bottom‑right) is intentionally
%   left empty.
%
% INPUT DATA:
%   Nine .mat files (Data1.mat to Data9.mat) located in './Data/Beta/'.
%   Each file contains a matrix (presumably of correlation coefficients
%   between the summary statistic and the parameters a and b, computed over
%   a grid of a and b values).
%
% OUTPUT:
%   A single figure (28 cm × 10 cm) with nine heatmaps, saved manually
%
% DEPENDENCIES:
%   - MATLAB base functions (imagesc, colormap, colorbar, etc.)
% =========================================================================

%% 1. CUSTOM DIVERGING COLORMAP (Blue → White → Red)
% The colormap is divided into three segments:
%   - Blue to white for negative values (first third)
%   - White to red for positive values (remaining two thirds)
% This creates a symmetric diverging colormap suitable for correlation plots.
n = 256;                              % total number of colours
n1 = round(n/3);                      % number of blue–white colours
n2 = round(n/3);                      % number of white–red colours
n3 = n - n1 - n2;                     % remainder (ensures total = n)
blue_to_white = [linspace(0,1,n1)', linspace(0,1,n1)', ones(n1,1)];
white_to_red   = [ones(n2,1), linspace(1,0,n2)', linspace(1,0,n2)'];
myColormap = [blue_to_white; white_to_red];

%% 2. GRAPHICAL PARAMETERS
FontSize = 6;   % font size for axes and labels

% Labels for the nine summary statistics (using LaTeX interpreter).
% These correspond to:
%   1: mean tumour volume (c)
%   2: mean R proportion (x_R)
%   3: mean P proportion (x_P)
%   4: mean I proportion (x_I)
%   5: mean T proportion (x_T)
%   6: characteristic time for R (t_R)
%   7: characteristic time for P (t_P)
%   8: characteristic time for I (t_I)
%   9: characteristic time for T (t_T)
YitleLabels = {'$\langle c \rangle$', '$\langle x_R \rangle$', '$\langle x_P \rangle$', ...
    '$\langle x_I \rangle$', '$\langle x_T \rangle$', '$t_R$', '$t_P$', '$t_I$', '$t_T$'};

%% 3. FIGURE SETUP (28 cm wide, 10 cm tall)
figure('Units', 'centimeters', 'Position', [2, 2, 28, 10]);

%% 4. MANUAL SUBPLOT LAYOUT (2 rows × 5 columns)
% We reserve the 10th position (bottom‑right) empty.
nRows = 2;          % number of rows
nCols = 5;          % number of columns

% Margins and gaps (normalised units [0,1] relative to figure size).
leftMargin   = 0.08;
rightMargin  = 0.05;
bottomMargin = 0.15;   % space for x‑axis label
topMargin    = 0.12;   % space for title
gap_h = 0.01;          % horizontal gap between subplots
gap_v = 0.125;         % vertical gap between rows

% Compute uniform subplot dimensions.
subplotWidth  = (1 - leftMargin - rightMargin - (nCols-1)*gap_h) / nCols;
subplotHeight = (1 - bottomMargin - topMargin - (nRows-1)*gap_v) / nRows;

%% 5. LOOP OVER THE FIRST 9 SUBPLOTS (i = 1 to 9)
% The 10th subplot (row 2, column 5) is left empty.
for i = 1:9
    % Determine row and column index (1‑based).
    row = ceil(i / nCols);
    col = mod(i-1, nCols) + 1;
    
    % Compute the normalised position [left, bottom, width, height].
    left = leftMargin + (col-1) * (subplotWidth + gap_h);
    % Bottom coordinate: row 1 is at the top, so its bottom is larger.
    bottom = bottomMargin + (nRows - row) * (subplotHeight + gap_v);
    
    % Create axes at the computed position.
    ax = axes('Position', [left, bottom, subplotWidth, subplotHeight]);
    
    % Load the pre‑computed data matrix (e.g., Data1.mat contains the
    % correlation coefficients for summary statistic 1 across a grid of
    % a and b values).
    Data = cell2mat(struct2cell(load(['./Data/Beta/Data' num2str(i) '.mat'])));
    
    % Display the heatmap.
    imagesc(Data);
    colormap(myColormap);
    colorbar;
    clim([-0.2 0.2]);   % symmetric color limits (correlation range)
    
    % Axis labels: x = parameter b, y = parameter a.
    xlabel('b');
    ylabel('a');
    
    % Title: summary statistic name (LaTeX interpreted).
    title(YitleLabels{i}, 'Interpreter', 'latex');
    
    % Set font and orientation.
    set(gca, 'FontSize', FontSize, 'FontName', 'Arial');
    set(gca, 'YDir', 'normal');   % ensure y‑axis direction is normal (not reversed)
end
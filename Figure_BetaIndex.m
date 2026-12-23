%% Beta Mechanism Heatmap Grid Visualization
% Load nine 2-D matrices from ./Data/Beta/Data*.mat and show them as a
% 2x5 grid of heatmaps (10th slot left empty). Each subplot uses the
% Color_PiYG colormap with a fixed color limit of [-0.175, 0.175].
%
% Each .mat file: 2-D matrix, rows = parameter a, cols = parameter b.

%% 1. Colormap and font
n = 256;
myColormap = Color_PiYG(n);         % pink-white-green diverging colormap
FontSize = 8;

%% 2. Subplot titles (LaTeX)
% Order: 5 mean-field quantities, then 4 transition-time quantities.
YitleLabels = {'$\langle c \rangle$', '$\langle x_R \rangle$', ...
               '$\langle x_P \rangle$', '$\langle x_I \rangle$', ...
               '$\langle x_T \rangle$', '$t_R$', '$t_P$', '$t_I$', '$t_T$'};

%% 3. Figure
% Size in centimeters so layout is resolution-independent.
figure('Units', 'centimeters', 'Position', [2, 2, 28, 10]);

%% 4. Manual subplot layout
nRows = 2;
nCols = 5;

% Margins and gaps (normalized units)
leftMargin   = 0.08;
rightMargin  = 0.05;
bottomMargin = 0.15;   % space for xlabel
topMargin    = 0.12;   % space for title
gap_h = 0.01;          % horizontal gap between subplots
gap_v = 0.125;         % vertical gap between subplots

% Single-subplot size
subplotWidth  = (1 - leftMargin - rightMargin - (nCols-1)*gap_h) / nCols;
subplotHeight = (1 - bottomMargin - topMargin - (nRows-1)*gap_v) / nRows;

%% 5. Plot 9 subplots (slot 10 intentionally empty)
for i = 1:9
    % Row and column of this subplot (row 1 = top)
    row = ceil(i / nCols);
    col = mod(i-1, nCols) + 1;

    % Normalized position; bottom is measured from figure bottom,
    % so the top row (row = 1) has the largest bottom value.
    left   = leftMargin + (col-1) * (subplotWidth + gap_h);
    bottom = bottomMargin + (nRows - row) * (subplotHeight + gap_v);

    ax = axes('Position', [left, bottom, subplotWidth, subplotHeight]);

    % Load the 2-D matrix for this subplot
    Data = cell2mat(struct2cell(load(['./Data/Beta/Data' num2str(i) '.mat'])));

    % Heatmap
    imagesc(Data);
    colormap(ax, myColormap);
    colorbar;
    clim([-0.175 0.175]);          % symmetric color range

    % Labels, title, fonts
    xlabel('b');
    ylabel('a');
    title(YitleLabels{i}, 'Interpreter', 'latex');
    set(gca, 'FontSize', FontSize, 'FontName', 'Arial');
    set(gca, 'YDir', 'normal');    % row index increases bottom -> top
end
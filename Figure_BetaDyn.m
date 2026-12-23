%% Data Visualization for Tau Mechanism Simulations
% Load simulation results for 6 conditions and generate two figures:
%   Figure 1 - Tumor volume over time
%   Figure 2 - Proportions of the 4 exhaustion states
%
% Each .mat file: matrix with columns [time, volume, R, P, I, T].

%% 1. Clear and setup
clear; close all; clc;

%% 2. Parameters
t = 0:0.01:25;                      
conversion = 6.95e-6;              
FontSize = 10;
LineWidth = 1;

% Colors for the 6 conditions (light blue -> red)
colors = [135 206 250; 0 0 255; 30 144 255; ...
          250 128 114; 255 99 71; 255 0 0] / 255;

% Input files (one per condition)
fileNames = {'1-1_data.mat', '1-4_data.mat', '2-6_data.mat', ...
             '4-4_data.mat', '6-2_data.mat', '4-1_data.mat'};

% Labels for the 4 T-cell states and the proportion y-axis
stateNames = {'Tumor-reactive', 'Progenitor exhaustion', ...
              'Intermediate exhaustion', 'Terminal exhaustion'};
propYlabel = 'Cell proportion';

%% 3. Load data
% Each .mat file -> struct -> numeric matrix via struct2cell + cell2mat.
rawData = cell(1, 6);

for i = 1:6
    loadPath = fullfile('./Data/TauMechanism', fileNames{i});
    S = load(loadPath);
    rawData{i} = cell2mat(struct2cell(S));
end

%% 4. Compute proportions
% prop(state) = count(state) / sum(count(R, P, I, T)), per time point.
R_prop = cell(1,6);
P_prop = cell(1,6);
I_prop = cell(1,6);
T_prop = cell(1,6);

for i = 1:6
    data = rawData{i};
    All = sum(data(:,3:6), 2);
    R_prop{i} = data(:,3) ./ All;
    P_prop{i} = data(:,4) ./ All;
    I_prop{i} = data(:,5) ./ All;
    T_prop{i} = data(:,6) ./ All;
end

%% 5. Figure 1: Tumor volume over time (full + zoomed)
% Layout: 1x2. Left = [0, 20] days, right = [19, 20] days.
% Y-axis: tumor volume in cm^3.
figure('Units', 'centimeters', 'Position', [2 2 14.5 5.5]);

% Manual subplot layout
leftMargin   = 0.12;
rightMargin  = 0.08;
bottomMargin = 0.2;
topMargin    = 0.15;
gap          = 0.14;
totalWidth   = 1 - leftMargin - rightMargin;
subplotWidth = (totalWidth - gap) / 2;
height       = 1 - bottomMargin - topMargin;

% Subplot 1: full time course (0-20 days)
subplot('Position', [leftMargin, bottomMargin, subplotWidth, height]);
hold on; grid on; box on;
for i = 1:6
    plot(t, conversion * rawData{i}(:,2), ...
         'Color', colors(i,:), 'LineWidth', LineWidth);
end
xlim([0 20]);
xlabel('Time (days)', 'FontSize', FontSize);
ylabel('Tumor volume (cm^3)', 'FontSize', FontSize);
set(gca, 'FontSize', FontSize, 'FontName', 'Arial');

% Subplot 2: zoomed end (19-20 days)
subplot('Position', [leftMargin+subplotWidth+gap, bottomMargin, ...
                     subplotWidth, height]);
hold on; grid on; box on;
for i = 1:6
    plot(t, conversion * rawData{i}(:,2), ...
         'Color', colors(i,:), 'LineWidth', LineWidth);
end
xlim([19 20]);
xlabel('Time (days)', 'FontSize', FontSize);
ylabel('Tumor volume (cm^3)', 'FontSize', FontSize);
set(gca, 'FontSize', FontSize, 'FontName', 'Arial');

%% 6. Figure 2: Cell proportions for the 4 exhaustion states
% Layout: 1x4, one subplot per state. Y-axis: proportion in [0, 1].
figure('Units', 'centimeters', 'Position', [2 2 28 5.5]);

% Manual subplot layout
leftMargin   = 0.08;
rightMargin  = 0.05;
bottomMargin = 0.2;
topMargin    = 0.15;
gap          = 0.05;
totalWidth   = 1 - leftMargin - rightMargin;
subplotWidth = (totalWidth - 3*gap) / 4;
height       = 1 - bottomMargin - topMargin;

% One subplot per state (s = 1..4 -> R, P, I, T)
for s = 1:4
    left = leftMargin + (s-1)*(subplotWidth + gap);
    subplot('Position', [left, bottomMargin, subplotWidth, height]);
    hold on; grid on; box on;

    % Pick the proportion data for this state
    switch s
        case 1  % R (tumor-reactive)
            for i = 1:6, plot(t, R_prop{i}, ...
                'Color', colors(i,:), 'LineWidth', LineWidth); end
        case 2  % P (progenitor exhaustion)
            for i = 1:6, plot(t, P_prop{i}, ...
                'Color', colors(i,:), 'LineWidth', LineWidth); end
        case 3  % I (intermediate exhaustion)
            for i = 1:6, plot(t, I_prop{i}, ...
                'Color', colors(i,:), 'LineWidth', LineWidth); end
        case 4  % T (terminal exhaustion)
            for i = 1:6, plot(t, T_prop{i}, ...
                'Color', colors(i,:), 'LineWidth', LineWidth); end
    end

    xlim([0 25]);
    xlabel('Time (days)', 'FontSize', FontSize);
    ylabel(propYlabel, 'FontSize', FontSize);
    set(gca, 'FontSize', FontSize, 'FontName', 'Arial');
    title(stateNames{s}, 'FontSize', FontSize+1);
end
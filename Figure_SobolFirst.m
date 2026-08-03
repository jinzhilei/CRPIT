% Convergence Analysis of First-Order Sobol' Indices for All Cell States
% =========================================================================
% SCRIPT:  Convergence of First-Order Sobol' Sensitivity Indices
%
% PURPOSE:
%   This script visualises the convergence of first-order Sobol' sensitivity
%   indices (Si) for all five cell populations (C, R, P, I, T) as a function
%   of the sample size (number of model evaluations) used in the Sobol'
%   analysis. For each cell state, the script creates a figure with:
%     - 10 subplots (one per parameter) showing the evolution of Si with
%       increasing sample size (from 100 to 40,000).
%     - A combined bar chart at the bottom (spanning subplots 11-12)
%       displaying the final Si values (at the largest sample size) for all
%       parameters, with numerical labels above each bar.
%
%   This allows assessment of convergence of the sensitivity estimates and
%   identification of the most influential parameters for each cell state.
%
% INPUT DATA:
%   - 'Data/Sobol/data_S.mat' containing variables:
%       data_C_S, data_R_S, data_P_S, data_I_S, data_T_S
%     Each is a matrix where rows correspond to increasing sample sizes
%     (Nsample_values) and columns correspond to the 10 model parameters.
%   - Nsample_values = 100:100:40000 (vector of sample sizes)
%
% OUTPUT:
%   Five figures saved in the './Figure/' directory:
%     - Data_C_S.{pdf, png}
%     - Data_R_S.{pdf, png}
%     - Data_P_S.{pdf, png}
%     - Data_I_S.{pdf, png}
%     - Data_T_S.{pdf, png}
%
% DEPENDENCIES:
%   - data_S.mat (must exist in ./Data/Sobol/)
% =========================================================================

% Load the pre-computed sensitivity data.
load('Data/Sobol/data_S.mat'); 

% Parameter names (in LaTeX format for axes and titles).
ParaNames = {'$\alpha_C$', '$K_C$', '$N$', '$K_Q$', '$\varphi_P$', '$K_P$', '$\varphi_I$', '$K_I$', 'varphi_T$', '$K_T$'};

% Colour palette for the 10 parameters (hex codes).
Colors = {'#EE2C2C' '#FF4500' '#EE7621' '#FFA500' '#32CD32' '#00BFFF' '#1E90FF' '#0000CD' '#8A2BE2' '#C71585'};

% Sample size vector (from 100 to 40,000 in steps of 100).
Nsample_values = 100:100:40000;

% Plotting parameters.
FontSize = 12;
LineWidth = 2;

%% ==================== FIGURE 1: TUMOUR CELLS (C) ====================
% This figure shows the convergence of first-order indices for the tumour
% cell population (C).
figure()
for i = 1:10
    subplot(4,3,i)   % 4 rows, 3 columns; positions 1-10
    hold on; grid on; box on;
    plot(Nsample_values, data_C_S(:,i)', 'Color', Colors{i}, 'LineWidth', LineWidth);
    xlabel('Sample size'); ylabel('First order index');
    title(ParaNames{i}, 'Interpreter', 'latex'); 
    xlim([0 4e4]);
    set(gca, 'FontSize', FontSize, 'FontName', 'Arial');
end

% Subplot 11-12 (bottom row, spanning two columns): final index bar chart.
subplot(4,3,[11,12])
hold on; grid on; box on;
final_values = data_C_S(end, 1:10);   % values at largest sample size
for i = 1:10
    bar(i, final_values(i), 'FaceColor', Colors{i}, 'EdgeColor', 'k', 'LineWidth', LineWidth-0.75);
end
% Add numeric labels above bars.
for i = 1:10
    text(i, final_values(i) + 0.02, num2str(final_values(i), '%.2f'), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', FontSize, 'FontName', 'Arial');
end
set(gca, 'XTick', 1:10, 'XTickLabel', ParaNames(1:10), 'FontSize', FontSize, 'FontName', 'Arial');
xtickangle(45);
xlabel('Parameter'); ylabel('First order index');
title('Final first order indexes');
ylim([0 0.75]);
set(gca, 'TickLabelInterpreter', 'latex');

% Save the figure.
set(gcf, 'unit', 'centimeters', 'position', [2 2 28 40]);
set(gcf, 'Renderer', 'painters');
print('Figure/Data_C_S','-dpdf','-r600');
print('Figure/Data_C_S','-dpng','-r600');

%% ==================== FIGURE 2: TUMOUR-REACTIVE T CELLS (R) ====================
% Convergence of first-order indices for the tumour-reactive T cell population (R).
figure()
for i = 1:10
    subplot(4,3,i)
    hold on; grid on; box on;
    plot(Nsample_values, data_R_S(:,i)', 'Color', Colors{i}, 'LineWidth', LineWidth);
    xlabel('Sample size'); ylabel('First order index');
    title(ParaNames{i}, 'Interpreter', 'latex'); 
    xlim([0 4e4]);
    set(gca, 'FontSize', FontSize, 'FontName', 'Arial');
end
subplot(4,3,[11,12])
hold on; grid on; box on;
final_values = data_R_S(end, 1:10);
for i = 1:10
    bar(i, final_values(i), 'FaceColor', Colors{i}, 'EdgeColor', 'k', 'LineWidth', LineWidth-0.75);
end
for i = 1:10
    text(i, final_values(i) + 0.02, num2str(final_values(i), '%.2f'), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', FontSize, 'FontName', 'Arial');
end
set(gca, 'XTick', 1:10, 'XTickLabel', ParaNames(1:10), 'FontSize', FontSize, 'FontName', 'Arial');
xtickangle(45);
xlabel('Parameter'); ylabel('First order index');
title('Final first order indexes');
ylim([0 0.75]);
set(gca, 'TickLabelInterpreter', 'latex');
set(gcf, 'unit', 'centimeters', 'position', [2 2 28 40]);
set(gcf, 'Renderer', 'painters');
print('Figure/Data_R_S','-dpdf','-r600');
print('Figure/Data_R_S','-dpng','-r600');

%% ==================== FIGURE 3: PROGENITOR EXHAUSTED T CELLS (P) ====================
% Convergence of first-order indices for the progenitor exhausted T cell population (P).
figure()
for i = 1:10
    subplot(4,3,i)
    hold on; grid on; box on;
    plot(Nsample_values, data_P_S(:,i)', 'Color', Colors{i}, 'LineWidth', LineWidth);
    xlabel('Sample size'); ylabel('First order index');
    title(ParaNames{i}, 'Interpreter', 'latex'); 
    xlim([0 4e4]);
    set(gca, 'FontSize', FontSize, 'FontName', 'Arial');
end
subplot(4,3,[11,12])
hold on; grid on; box on;
final_values = data_P_S(end, 1:10);
for i = 1:10
    bar(i, final_values(i), 'FaceColor', Colors{i}, 'EdgeColor', 'k', 'LineWidth', LineWidth-0.75);
end
for i = 1:10
    text(i, final_values(i) + 0.02, num2str(final_values(i), '%.2f'), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', FontSize, 'FontName', 'Arial');
end
set(gca, 'XTick', 1:10, 'XTickLabel', ParaNames(1:10), 'FontSize', FontSize, 'FontName', 'Arial');
xtickangle(45);
xlabel('Parameter'); ylabel('First order index');
title('Final first order indexes');
ylim([0 0.75]);
set(gca, 'TickLabelInterpreter', 'latex');
set(gcf, 'unit', 'centimeters', 'position', [2 2 28 40]);
set(gcf, 'Renderer', 'painters');
print('Figure/Data_P_S','-dpdf','-r600');
print('Figure/Data_P_S','-dpng','-r600');

%% ==================== FIGURE 4: INTERMEDIATE EXHAUSTED T CELLS (I) ====================
% Convergence of first-order indices for the intermediate exhausted T cell population (I).
figure()
for i = 1:10
    subplot(4,3,i)
    hold on; grid on; box on;
    plot(Nsample_values, data_I_S(:,i)', 'Color', Colors{i}, 'LineWidth', LineWidth);
    xlabel('Sample size'); ylabel('First order index');
    title(ParaNames{i}, 'Interpreter', 'latex'); 
    xlim([0 4e4]);
    set(gca, 'FontSize', FontSize, 'FontName', 'Arial');
end
subplot(4,3,[11,12])
hold on; grid on; box on;
final_values = data_I_S(end, 1:10);
for i = 1:10
    bar(i, final_values(i), 'FaceColor', Colors{i}, 'EdgeColor', 'k', 'LineWidth', LineWidth-0.75);
end
for i = 1:10
    text(i, final_values(i) + 0.02, num2str(final_values(i), '%.2f'), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', FontSize, 'FontName', 'Arial');
end
set(gca, 'XTick', 1:10, 'XTickLabel', ParaNames(1:10), 'FontSize', FontSize, 'FontName', 'Arial');
xtickangle(45);
xlabel('Parameter'); ylabel('First order index');
title('Final first order indexes');
ylim([0 0.75]);
set(gca, 'TickLabelInterpreter', 'latex');
set(gcf, 'unit', 'centimeters', 'position', [2 2 28 40]);
set(gcf, 'Renderer', 'painters');
print('Figure/Data_I_S','-dpdf','-r600');
print('Figure/Data_I_S','-dpng','-r600');

%% ==================== FIGURE 5: TERMINAL EXHAUSTED T CELLS (T) ====================
% Convergence of first-order indices for the terminal exhausted T cell population (T).
figure()
for i = 1:10
    subplot(4,3,i)
    hold on; grid on; box on;
    plot(Nsample_values, data_T_S(:,i)', 'Color', Colors{i}, 'LineWidth', LineWidth);
    xlabel('Sample size'); ylabel('First order index');
    title(ParaNames{i}, 'Interpreter', 'latex'); 
    xlim([0 4e4]);
    set(gca, 'FontSize', FontSize, 'FontName', 'Arial');
end
subplot(4,3,[11,12])
hold on; grid on; box on;
final_values = data_T_S(end, 1:10);
for i = 1:10
    bar(i, final_values(i), 'FaceColor', Colors{i}, 'EdgeColor', 'k', 'LineWidth', LineWidth-0.75);
end
for i = 1:10
    text(i, final_values(i) + 0.02, num2str(final_values(i), '%.2f'), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', FontSize, 'FontName', 'Arial');
end
set(gca, 'XTick', 1:10, 'XTickLabel', ParaNames(1:10), 'FontSize', FontSize, 'FontName', 'Arial');
xtickangle(45);
xlabel('Parameter'); ylabel('First order index');
title('Final first order indexes');
ylim([0 0.75]);
set(gca, 'TickLabelInterpreter', 'latex');
set(gcf, 'unit', 'centimeters', 'position', [2 2 28 40]);
set(gcf, 'Renderer', 'painters');
print('Figure/Data_T_S','-dpdf','-r600');
print('Figure/Data_T_S','-dpng','-r600');
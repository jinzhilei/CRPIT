%% ABC-SMC Posterior Distribution Visualization
% =========================================================================
% SCRIPT:  Posterior Density Plots for ABC-SMC Inferred Parameters
%
% PURPOSE:
%   This script visualises the marginal posterior distributions of the
%   inferred model parameters obtained from the ABC‑SMC inference routine.
%   The plots show weighted kernel density estimates (using the function
%   Method_DisWeight) for each parameter across the ABC‑SMC generations.
%   Three treatment conditions are shown:
%     - P1 (Control): 10 parameters (alpha_c, K_c, N, K_Q, phi_p, K_P,
%                      phi_i, K_I, phi_t, K_T)
%     - P2 (Anti‑PD‑1): 2 parameters (phi_p, eta_c) [in addition to those
%                        inferred from P1, but only these two are plotted]
%     - P3 (Anti‑PD‑1+Anti‑CTLA‑4): 1 parameter (lambda_r) [similarly]
%
%   For each parameter, the weighted densities from five ABC‑SMC generations
%   (gen 0 to 4) are overlaid, with colours progressing from light to dark
%   to indicate increasing generations (i.e., decreasing tolerance).
%
% INPUT DATA:
%   - Weight and Matrix files for each generation and condition:
%       ./Data/ABCSMC/Matrix_<gen>_P<cond>.mat
%       ./Data/ABCSMC/Weight_<gen>_P<cond>.mat
%     where gen = 0,1,2,3,4 and cond = 1,2,3.
%   - Method_DisWeight.m function (weighted kernel density estimation).
%
% OUTPUT:
%   A single figure (28 cm wide × 4.5 cm high) with a 2×10 subplot layout.
%   The first row shows the 10 parameters for P1; the second row shows
%   two parameters for P2 (phi_p, eta_c) and one for P3 (lambda_r).
%   The figure is saved manually or by uncommenting print commands.
%
% DEPENDENCIES:
%   - Method_DisWeight.m (custom function)
% =========================================================================

%% 1. PLOTTING PARAMETERS AND CONFIGURATION
nPoints = 100;                     % number of points for density estimation
m = 5;                             % number of ABC‑SMC generations (0 to 4)
FontSize = 6;                      % axes font size

% Parameter labels (LaTeX) for the three conditions.
% P1 (Control) – 10 parameters.
Lable_1 = {'$\alpha_C$', '$K_C$', '$N$', '$K_Q$', '$\varphi_P$', ...
    '$K_P$', '$\varphi_I$', '$K_I$', '$\varphi_T$', '$K_T$'};

% P2 (Anti‑PD‑1) – additional parameters (phi_p and eta_c).
Lable_2 = {'$\varphi_P$', '$\eta_C$'};

% P3 (Anti‑PD‑1+Anti‑CTLA‑4) – additional parameter (lambda_r).
Lable_3 = {'$\lambda_R$'};

% Colour schemes for the five generations (light → dark for each condition).
% P1: blue shades.
Colors_1 = {'#B0E2FF', '#00BFFF', '#1E90FF', '#0000FF','#0000CD'};
% P2: red shades.
Colors_2 = {'#FFE4E1', '#FF7256', '#FF4500', '#FF0000', '#CD0000'};
% P3: green shades.
Colors_3 = {'#CAFF70', '#B3EE3A', '#76EE00', '#66CD00','#00CD00'};

% Line widths for the five generations (constant).
LineWidths = [0.75 0.75 0.75 0.75 0.75];

%% 2. CREATE FIGURE AND SET SIZE
figure();
% Set figure size in centimeters (28 cm wide, 4.5 cm high).
set(gcf, 'unit', 'centimeters', 'position', [2 2 28 4.5]);

%% 3. PLOT PARAMETERS FOR CONDITION P1 (Control) – First row
% The first row (subplots 1–10) shows the marginal posteriors for the
% 10 parameters of P1, with the five generations overlaid.
for i = 1:10
    subplot(2,10,i)          % 2 rows, 10 columns, position i
    hold on; grid on; box on;
    
    for j = 1:m
        % Load the Matrix and Weight for generation j-1 (since j=1 → gen 0)
        Matrix = cell2mat(struct2cell(load(strcat('./Data/ABCSMC/Matrix_', num2str(j-1), '_P1.mat'))));
        Weight = cell2mat(struct2cell(load(strcat('./Data/ABCSMC/Weight_', num2str(j-1), '_P1.mat'))));
        
        % Compute weighted kernel density for the i‑th parameter.
        [x, y] = Method_DisWeight(Matrix(i,:), Weight, nPoints);
        
        % Plot the density curve with the corresponding colour and line width.
        plot(x, y, 'LineWidth', LineWidths(j), 'Color', Colors_1{j});
        
        % Set axis limits to the range of the density and add title.
        set(gca, 'XLim', [min(x), max(x)], ...
            'Title', text('String', Lable_1{i}, 'Interpreter', 'latex'), ...
            'FontSize', FontSize, 'FontName', 'Arial');
    end
end

%% 4. PLOT PARAMETERS FOR CONDITION P2 (Anti‑PD‑1) – Second row, first two
% P2 has two additional parameters (phi_p and eta_c) plotted in subplots
% 11 and 12 (second row, columns 1 and 2).
for i = 1:2
    subplot(2,10,10+i)       % position: row 2, column i (since 10+i)
    hold on; grid on; box on;
    
    for j = 1:m
        Matrix = cell2mat(struct2cell(load(strcat('./Data/ABCSMC/Matrix_', num2str(j-1), '_P2.mat'))));
        Weight = cell2mat(struct2cell(load(strcat('./Data/ABCSMC/Weight_', num2str(j-1), '_P2.mat'))));
        
        % Parameters 9+i correspond to phi_p (i=1 → param 10?) and eta_c (i=2 → param 11)
        % Note: In the P2 parameter set, the indices are 9+i (since phi_p is 10th, eta_c 11th).
        [x, y] = Method_DisWeight(Matrix(9+i,:), Weight, nPoints);
        
        plot(x, y, 'LineWidth', LineWidths(j), 'Color', Colors_2{j});
        set(gca, 'XLim', [min(x), max(x)], ...
            'Title', text('String', Lable_2{i}, 'Interpreter', 'latex'), ...
            'FontSize', FontSize, 'FontName', 'Arial');
    end
end

%% 5. PLOT PARAMETER FOR CONDITION P3 (Combination) – Second row, third
% P3 has one additional parameter (lambda_r) plotted in subplot 13
% (second row, column 3).
for i = 1
    subplot(2,10,12+i)       % i=1 → position 13
    hold on; grid on; box on;
    
    for j = 1:m
        Matrix = cell2mat(struct2cell(load(strcat('./Data/ABCSMC/Matrix_', num2str(j-1), '_P3.mat'))));
        Weight = cell2mat(struct2cell(load(strcat('./Data/ABCSMC/Weight_', num2str(j-1), '_P3.mat'))));
        
        % Parameter index 11+i (since lambda_r is the 12th parameter in P3 set).
        [x, y] = Method_DisWeight(Matrix(11+i,:), Weight, nPoints);
        
        plot(x, y, 'LineWidth', LineWidths(j), 'Color', Colors_3{j});
        set(gca, 'XLim', [min(x), max(x)], ...
            'Title', text('String', Lable_3{i}, 'Interpreter', 'latex'), ...
            'FontSize', FontSize, 'FontName', 'Arial');
    end
end

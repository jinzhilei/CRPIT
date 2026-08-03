%% Unified Data Processing: AUC and Characteristic Times for All Conditions
% =========================================================================
% SCRIPT:  AUC and Characteristic Times Analysis
%
% PURPOSE:
%   Loads population dynamics data for three experimental conditions 
%   (P1, P2, P3), computes the area under the curve (AUC) for tumor volume 
%   (C) and for the proportions of four T‑cell subsets (R, P, I, T), and 
%   calculates four characteristic times (tau) for each state:
%       - tau_R : time when R proportion drops below 0.5
%       - tau_P : time of peak P proportion
%       - tau_I : time of peak I proportion
%       - tau_T : time when T proportion rises above 0.25
%
%   The script then loads the parameter sets for each condition, computes 
%   Pearson correlation coefficients between each parameter and each 
%   summary statistic (AUCs and taus), and generates three heatmaps 
%   (one per condition) visualizing these correlations.
%
% INPUT DATA:
%   - Population dynamics files: ./Data/PopDynamics/C_VP_P*.mat, etc.
%   - Parameter matrices: ./Data/PopDynamics/Matrix_VP_P*.mat
%
% OUTPUT:
%   - Three heatmap figures (Figure_heatmap_A, B, C) saved as JPEG, PNG,
%     and PDF in the './Figure/' directory.
%
% DEPENDENCIES:
%   - MATLAB Statistics and Machine Learning Toolbox (for corr function).
% =========================================================================

clear; close all; clc;

%% 1. DEFINITION OF PARAMETERS AND THRESHOLDS
% Time vector (must match simulation output) and total time for 
% normalisation of AUC values.
t = 0:0.01:25;                     % time vector [days]
Time = 25;                         % total simulation time [days]

% Conversion factor: cell count to tumour volume (cm^3).
conversion = 6.95e-6;              % [cm^3 per cell]

% Thresholds used for characteristic time definitions.
threshold_R = 0.5;                 % R proportion falls below this value
threshold_T = 0.25;                % T proportion rises above this value

% Condition names and state labels.
conditions = {'P1', 'P2', 'P3'};   % experimental conditions
states = {'R', 'P', 'I', 'T'};     % cell state names
nCond = length(conditions);
nSim = 100;                        % number of simulations per condition

%% 2. PREALLOCATE STORAGE FOR AUC AND CHARACTERISTIC TIMES
% Structure 'auc' stores AUC values (normalised by total time) for each 
% condition and each simulation.
auc = struct();
auc.C = zeros(nCond, nSim);        % tumor volume AUC (cm^3·days)
auc.R = zeros(nCond, nSim);        % R proportion AUC
auc.P = zeros(nCond, nSim);        % P proportion AUC
auc.I = zeros(nCond, nSim);        % I proportion AUC
auc.T = zeros(nCond, nSim);        % T proportion AUC

% Structure 'tau' stores the four characteristic times.
tau = struct();
tau.R = zeros(nCond, nSim);        % time when R drops below threshold_R
tau.P = zeros(nCond, nSim);        % time of peak P proportion
tau.I = zeros(nCond, nSim);        % time of peak I proportion
tau.T = zeros(nCond, nSim);        % time when T rises above threshold_T

%% 3. MAIN LOOP: COMPUTE AUC AND TAU FOR EACH CONDITION
for c = 1:nCond
    cond = conditions{c};
    
    % --- Load raw population data ---
    % Each .mat file contains a matrix where columns are simulations and
    % rows are time points (t = 0:0.01:25). The data are loaded as a struct
    % and converted to a matrix.
    C_raw = cell2mat(struct2cell(load(['./Data/PopDynamics/C_VP_' cond '.mat'])));
    R_raw = cell2mat(struct2cell(load(['./Data/PopDynamics/R_VP_' cond '.mat'])));
    P_raw = cell2mat(struct2cell(load(['./Data/PopDynamics/P_VP_' cond '.mat'])));
    I_raw = cell2mat(struct2cell(load(['./Data/PopDynamics/I_VP_' cond '.mat'])));
    T_raw = cell2mat(struct2cell(load(['./Data/PopDynamics/T_VP_' cond '.mat'])));
    
    % --- Compute proportions ---
    All = R_raw + P_raw + I_raw + T_raw;          % total T cells
    R_prop = R_raw ./ All;
    P_prop = P_raw ./ All;
    I_prop = I_raw ./ All;
    T_prop = T_raw ./ All;
    
    % Remove initial transient artefact (first time point) by copying the 
    % second time point to the first (avoids unrealistic spikes).
    R_prop(1,:) = R_prop(2,:);
    P_prop(1,:) = P_prop(2,:);
    I_prop(1,:) = I_prop(2,:);
    T_prop(1,:) = T_prop(2,:);
    
    % --- AUC calculation using trapezoidal integration ---
    % AUC is normalised by total time to obtain a time‑averaged value.
    for k = 1:nSim
        auc.C(c, k) = trapz(t, conversion * C_raw(:,k)) / Time;
        auc.R(c, k) = trapz(t, R_prop(:,k)) / Time;
        auc.P(c, k) = trapz(t, P_prop(:,k)) / Time;
        auc.I(c, k) = trapz(t, I_prop(:,k)) / Time;
        auc.T(c, k) = trapz(t, T_prop(:,k)) / Time;
    end
    
    % --- Characteristic time (tau) calculation ---
    for k = 1:nSim
        % tau_R: first time when R proportion drops below threshold_R.
        idx = find(R_prop(:,k) <= threshold_R, 1, 'first');
        if ~isempty(idx)
            tau.R(c, k) = t(idx);
        else
            tau.R(c, k) = NaN;    % never drops below threshold
        end
        
        % tau_P: time of maximum P proportion.
        [~, idx] = max(P_prop(:,k));
        tau.P(c, k) = t(idx);
        
        % tau_I: time of maximum I proportion.
        [~, idx] = max(I_prop(:,k));
        tau.I(c, k) = t(idx);
        
        % tau_T: first time when T proportion rises above threshold_T.
        idx = find(T_prop(:,k) >= threshold_T, 1, 'first');
        if ~isempty(idx)
            tau.T(c, k) = t(idx);
        else
            tau.T(c, k) = NaN;    % never reaches threshold
        end
    end
end

%% 4. LOAD PARAMETER MATRICES FOR EACH CONDITION
% Each file contains a matrix of parameters (rows = parameters, 
% columns = simulations).
Para1 = cell2mat(struct2cell(load('./Data/PopDynamics/Matrix_VP_P1.mat')));
Para2 = cell2mat(struct2cell(load('./Data/PopDynamics/Matrix_VP_P2.mat')));
Para3 = cell2mat(struct2cell(load('./Data/PopDynamics/Matrix_VP_P3.mat')));

%% 5. PREPARE DATA FOR CORRELATION ANALYSIS
% For each condition, we combine the AUCs and taus into a response matrix Y,
% and reorder the parameters (X) to match the desired plotting order.

% --- Condition P1 (Control) ---
X_A = Para1';                            % transposed: simulations × parameters
Y_A = [auc.C(1,:); auc.R(1,:); auc.P(1,:); auc.I(1,:); auc.T(1,:); ...
       tau.R(1,:); tau.P(1,:); tau.I(1,:); tau.T(1,:)]';
[R_A, P_A] = corr(X_A, Y_A);             % correlation matrix: params × stats
R_A_extended = [R_A; nan(2, size(R_A,2))];  % add empty rows for visual spacing

% --- Condition P2 (Anti‑PD‑1) ---
X_B_sim = Para2';
% Reorder parameters: keep first 4, then parameter 10, then 5-9, then 11
newOrder_B = [1:4, 10, 5:9, 11];
X_B = X_B_sim(:, newOrder_B);
Y_B = [auc.C(2,:); auc.R(2,:); auc.P(2,:); auc.I(2,:); auc.T(2,:); ...
       tau.R(2,:); tau.P(2,:); tau.I(2,:); tau.T(2,:)]';
[R_B, P_B] = corr(X_B, Y_B);
R_B_extended = [R_B; nan(1, size(R_B,2))];   % add one empty row

% --- Condition P3 (Anti‑PD‑1 + Anti‑CTLA‑4) ---
X_C_sim = Para3';
% Reorder: first 4, then 10, then 5-9, then 11-12
newOrder_C = [1:4, 10, 5:9, 11:12];
X_C = X_C_sim(:, newOrder_C);
Y_C = [auc.C(3,:); auc.R(3,:); auc.P(3,:); auc.I(3,:); auc.T(3,:); ...
       tau.R(3,:); tau.P(3,:); tau.I(3,:); tau.T(3,:)]';
[R_C, P_C] = corr(X_C, Y_C);
R_C_extended = R_C;                           % no empty rows needed

%% 6. GENERATE HEATMAP FIGURES
% A custom diverging colormap: blue (negative) → white → red (positive).
n = 256;
n1 = round(n/3); 
n2 = round(n/3);  
n3 = n - n1 - n2; 
blue_to_white = [linspace(0,1,n1)', linspace(0,1,n1)', ones(n1,1)];
white_to_red   = [ones(n2,1), linspace(1,0,n2)', linspace(1,0,n2)'];
myColormap = [blue_to_white; white_to_red];

% Labels for x-axis (summary statistics) and y-axis (parameters).
xLabels = {'$\langle c \rangle$', '$\langle x_R \rangle$', '$\langle x_P \rangle$', ...
           '$\langle x_I \rangle$', '$\langle x_T \rangle$', '$t_R$', '$t_P$', '$t_I$', '$t_T$'};
yLabels = {'$\alpha_c$', '$K_c$', '$N$', '$K_t$', '$\varphi_p$', '$K_P$', ...
           '$\varphi_i$', '$K_I$', '$\varphi_t$', '$K_T$', '$\eta_c$', '$\lambda_r$'};
FontSize = 8;

% --- FIGURE A: Control (P1) ---
figure('Units', 'centimeters', 'Position', [2, 2, 11, 8]);
% Set last two rows to NaN to create a visual separator (parameters not present).
R_A_extended(11:12, :) = NaN;
imagesc(R_A_extended);
colormap(myColormap); 
colorbar;
clim([-0.95 0.95]);                % symmetric color limits

% Overlay numeric values where |r| ≥ 0.6, in white text.
[nRows, nCols] = size(R_A_extended);
for iRow = 1:nRows
    for iCol = 1:nCols
        value = R_A_extended(iRow, iCol);
        if abs(value) >= 0.6
            labelText = sprintf('%.2f', value);
            text(iCol, iRow, labelText, ...
                'HorizontalAlignment', 'center', 'Color', 'w', ...
                'VerticalAlignment', 'middle', ...
                'FontSize', FontSize, 'FontName', 'Arial');
        end
    end
end

% Add white grid lines to separate cells.
xLimits = get(gca, 'XLim');
yLimits = get(gca, 'YLim');
for i = 0.5:1:(nCols+0.5)
    line([i, i], yLimits, 'Color', 'w', 'LineWidth', 1);
end
for i = 0.5:1:(nRows+0.5)
    line(xLimits, [i, i], 'Color', 'w', 'LineWidth', 1);
end

% Add a white rectangle to cover the extra empty rows.
rectangle('Position', [0.5, nRows-1.5, nCols, 2], ...
          'FaceColor', 'w', 'EdgeColor', 'none');

% Set axis labels with LaTeX interpreter.
set(gca, 'XTick', 1:length(xLabels), 'XTickLabel', xLabels);
set(gca, 'YTick', 1:length(yLabels), 'YTickLabel', yLabels);
set(gca, 'TickLabelInterpreter', 'latex');
set(gca, 'FontSize', FontSize, 'FontName', 'Arial');

% --- FIGURE B: Anti‑PD‑1 (P2) ---
figure('Units', 'centimeters', 'Position', [2, 2, 11, 8]);
R_B_extended(12, :) = NaN;          % hide the 12th row (λ_r not present)
imagesc(R_B_extended);
colormap(myColormap); 
colorbar;
clim([-0.95 0.95]);

% Overlay significant values (|r| ≥ 0.6).
[nRows, nCols] = size(R_B_extended);
for iRow = 1:nRows
    for iCol = 1:nCols
        value = R_B_extended(iRow, iCol);
        if abs(value) >= 0.6
            labelText = sprintf('%.2f', value);
            text(iCol, iRow, labelText, ...
                'HorizontalAlignment', 'center', 'Color', 'w', ...
                'VerticalAlignment', 'middle', ...
                'FontSize', FontSize, 'FontName', 'Arial');
        end
    end
end

% Grid lines.
xLimits = get(gca, 'XLim');
yLimits = get(gca, 'YLim');
for i = 0.5:1:(nCols+0.5)
    line([i, i], yLimits, 'Color', 'w', 'LineWidth', 1);
end
for i = 0.5:1:(nRows+0.5)
    line(xLimits, [i, i], 'Color', 'w', 'LineWidth', 1);
end

% White rectangle to mask the extra row.
rectangle('Position', [0.5, nRows-0.5, nCols, 1], ...
          'FaceColor', 'w', 'EdgeColor', 'none');

set(gca, 'XTick', 1:length(xLabels), 'XTickLabel', xLabels);
set(gca, 'YTick', 1:length(yLabels), 'YTickLabel', yLabels);
set(gca, 'TickLabelInterpreter', 'latex');
set(gca, 'FontSize', FontSize, 'FontName', 'Arial');

% --- FIGURE C: Anti‑PD‑1 + Anti‑CTLA‑4 (P3) ---
figure('Units', 'centimeters', 'Position', [2, 2, 11, 8]);
imagesc(R_C_extended);
colormap(myColormap); 
colorbar;
clim([-0.95 0.95]);

% Overlay values.
[nRows, nCols] = size(R_C_extended);
for iRow = 1:nRows
    for iCol = 1:nCols
        value = R_C_extended(iRow, iCol);
        if abs(value) >= 0.6
            labelText = sprintf('%.2f', value);
            text(iCol, iRow, labelText, ...
                'HorizontalAlignment', 'center', 'Color', 'w', ...
                'VerticalAlignment', 'middle', ...
                'FontSize', FontSize, 'FontName', 'Arial');
        end
    end
end

% Grid lines.
xLimits = get(gca, 'XLim');
yLimits = get(gca, 'YLim');
for i = 0.5:1:(nCols+0.5)
    line([i, i], yLimits, 'Color', 'w', 'LineWidth', 1);
end
for i = 0.5:1:(nRows+0.5)
    line(xLimits, [i, i], 'Color', 'w', 'LineWidth', 1);
end

set(gca, 'XTick', 1:length(xLabels), 'XTickLabel', xLabels);
set(gca, 'YTick', 1:length(yLabels), 'YTickLabel', yLabels);
set(gca, 'TickLabelInterpreter', 'latex');
set(gca, 'FontSize', FontSize, 'FontName', 'Arial');
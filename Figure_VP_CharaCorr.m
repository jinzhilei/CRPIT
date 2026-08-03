%% ========================================================================
%  SCRIPT: Characteristic Times Analysis and Correlation Plots
%
%  PURPOSE:
%    This script loads population dynamics data for three experimental
%    conditions (P1 = Control, P2 = Anti‑PD‑1, P3 = Anti‑PD‑1+Anti‑CTLA‑4)
%    and computes four characteristic times for each of the four T‑cell
%    subsets (R: tumor‑reactive, P: progenitor exhausted, I: intermediate
%    exhausted, T: terminal exhausted). The characteristic times are:
%      - t_R : time when the R proportion drops below 0.5 (loss of 
%              functional T cells)
%      - t_P : time of peak P proportion (maximal progenitor exhaustion)
%      - t_I : time of peak I proportion (maximal intermediate exhaustion)
%      - t_T : time when the T proportion rises above 0.25 (terminal 
%              exhaustion dominance)
%
%    The script then generates three scatter plots (one for each transition:
%    R→P, P→I, I→T) comparing these times across the three conditions.
%    Each subplot displays:
%      - Scatter points (coloured by condition)
%      - Log‑log linear fits (power‑law relationships) with shaded 95%
%        confidence intervals
%      - Spearman correlation coefficients (ρ) and p‑values for each
%        condition, annotated on the plot.
%
%  INPUT DATA:
%    Population dynamics files (R_VP_P*.mat, P_VP_P*.mat, I_VP_P*.mat,
%    T_VP_P*.mat) located in './Data/PopDynamics/'. Each file contains a
%    matrix with rows = time points (0:0.01:25 days) and columns = 100
%    simulation runs per condition.
%
%  OUTPUT:
%    A single figure (28 cm wide × 5.25 cm high) with three subplots,
%    saved manually or via print commands (commented out).
%
%  DEPENDENCIES:
%    - MATLAB Statistics and Machine Learning Toolbox (for corr, tinv)
% ========================================================================

%% 1. LOAD AND PREPROCESS DATA FOR ALL CONDITIONS (OPTIMISED WITH LOOPS)
% Define condition labels and state names.
conditions = {'P1', 'P2', 'P3'};
states = {'R', 'P', 'I', 'T'};
nCond = length(conditions);
nSim = 100;                     % number of simulation runs (columns in each .mat file)
t = 0:0.01:25;                  % time vector (days)

% Initialise structures to store raw counts and proportions.
raw = struct();
prop = struct();

% Loop over each condition to load data, compute proportions, and store.
for i = 1:nCond
    cond = conditions{i};
    
    % Load raw absolute counts (tumour volume C is not needed here).
    raw.R = cell2mat(struct2cell(load(['./Data/PopDynamics/R_VP_' cond '.mat'])));
    raw.P = cell2mat(struct2cell(load(['./Data/PopDynamics/P_VP_' cond '.mat'])));
    raw.I = cell2mat(struct2cell(load(['./Data/PopDynamics/I_VP_' cond '.mat'])));
    raw.T = cell2mat(struct2cell(load(['./Data/PopDynamics/T_VP_' cond '.mat'])));
    
    % Total T‑cell population = R + P + I + T.
    All = raw.R + raw.P + raw.I + raw.T;
    
    % Compute proportions (each state divided by total).
    prop.R = raw.R ./ All;
    prop.P = raw.P ./ All;
    prop.I = raw.I ./ All;
    prop.T = raw.T ./ All;
    
    % Remove initial transient artefacts: set the first time point equal to
    % the second time point to avoid unrealistic early spikes.
    prop.R(1,:) = prop.R(2,:);
    prop.P(1,:) = prop.P(2,:);
    prop.I(1,:) = prop.I(2,:);
    prop.T(1,:) = prop.T(2,:);
    
    % Assign the proportion matrices to individual workspace variables
    % with names like R_P1, P_P1, etc., for backward compatibility.
    eval([ 'R_' cond ' = prop.R;' ]);
    eval([ 'P_' cond ' = prop.P;' ]);
    eval([ 'I_' cond ' = prop.I;' ]);
    eval([ 'T_' cond ' = prop.T;' ]);
end

%% 2. COMPUTE CHARACTERISTIC TIMES FOR EACH STATE AND CONDITION
% Threshold definitions (based on biological rationale or literature).
threshold_R = 0.5;   % R proportion falls below this threshold.
threshold_T = 0.25;  % T proportion rises above this threshold.

% Preallocate output vectors for each condition and characteristic time.
% (Although preallocation is optional, it improves clarity.)
tau_R_P1 = zeros(1, nSim); tau_R_P2 = zeros(1, nSim); tau_R_P3 = zeros(1, nSim);
tau_P_P1 = zeros(1, nSim); tau_P_P2 = zeros(1, nSim); tau_P_P3 = zeros(1, nSim);
tau_I_P1 = zeros(1, nSim); tau_I_P2 = zeros(1, nSim); tau_I_P3 = zeros(1, nSim);
tau_T_P1 = zeros(1, nSim); tau_T_P2 = zeros(1, nSim); tau_T_P3 = zeros(1, nSim);
P_max_P1 = zeros(1, nSim); P_max_P2 = zeros(1, nSim); P_max_P3 = zeros(1, nSim);
I_max_P1 = zeros(1, nSim); I_max_P2 = zeros(1, nSim); I_max_P3 = zeros(1, nSim);

% Loop over conditions and simulations to compute characteristic times.
for i = 1:nCond
    cond = conditions{i};
    
    % Retrieve the proportion matrices for this condition.
    R = eval(['R_' cond]);
    P = eval(['P_' cond]);
    I = eval(['I_' cond]);
    T = eval(['T_' cond]);
    
    % Temporary storage for this condition.
    tau_R = zeros(1, nSim);
    tau_P = zeros(1, nSim);
    tau_I = zeros(1, nSim);
    tau_T = zeros(1, nSim);
    P_max = zeros(1, nSim);
    I_max = zeros(1, nSim);
    
    for k = 1:nSim
        % t_R: first time when R proportion falls below threshold_R.
        idx = find(R(:,k) <= threshold_R, 1, 'first');
        tau_R(k) = t(idx);
        
        % t_P: time of maximum P proportion.
        [P_max(k), idx] = max(P(:,k));
        tau_P(k) = t(idx);
        
        % t_I: time of maximum I proportion.
        [I_max(k), idx] = max(I(:,k));
        tau_I(k) = t(idx);
        
        % t_T: first time when T proportion rises above threshold_T.
        idx = find(T(:,k) >= threshold_T, 1, 'first');
        tau_T(k) = t(idx);
    end
    
    % Store the computed vectors back into workspace variables.
    eval(['tau_R_' cond ' = tau_R;']);
    eval(['tau_P_' cond ' = tau_P;']);
    eval(['tau_I_' cond ' = tau_I;']);
    eval(['tau_T_' cond ' = tau_T;']);
    eval(['P_max_' cond ' = P_max;']);
    eval(['I_max_' cond ' = I_max;']);
end

%% 3. GENERATE SCATTER PLOTS WITH LOG‑LOG FITS AND SPEARMAN CORRELATIONS
% Colour definitions for the three conditions (hex → RGB conversion).
hexColors = {'#0057ca', '#0886e9', '#71cbff'};
colors_rgb = zeros(3,3);
for k = 1:3
    hex = hexColors{k};
    colors_rgb(k,:) = [hex2dec(hex(2:3)), hex2dec(hex(4:5)), hex2dec(hex(6:7))] / 255;
end

% Condition labels for legend/annotation.
labels = {'A', 'B', 'C'};

% Plotting parameters.
FontSize = 10;
FaceAlpha = 0.2;    % transparency for confidence interval shading
MarkerSize = 20;    % size of scatter markers
LineWidth = 1.5;    % width of regression lines

% Create figure with a fixed size (28 cm wide × 5.25 cm high).
figure('Units', 'centimeters', 'Position', [2, 2, 28, 5.25]);

% Define subplot layout (1 row, 3 columns) using normalised margins.
leftMargin   = 0.08;
rightMargin  = 0.05;
bottomMargin = 0.22;   % extra space for x‑axis label
topMargin    = 0.12;
gap          = 0.05;
nSubplots    = 3;
subplotWidth = (1 - leftMargin - rightMargin - (nSubplots-1)*gap) / nSubplots;

% Configuration for each subplot: {xData_cell, yData_cell, xlabel, ylabel}
% where xData_cell and yData_cell are cell arrays containing the three
% condition vectors (P1, P2, P3) for that particular x‑y pair.
subplotConfigs = {
    {{tau_R_P1, tau_R_P2, tau_R_P3}, {tau_P_P1, tau_P_P2, tau_P_P3}, 't_R (days)', 't_P (days)'};
    {{tau_P_P1, tau_P_P2, tau_P_P3}, {tau_I_P1, tau_I_P2, tau_I_P3}, 't_P (days)', 't_I (days)'};
    {{tau_I_P1, tau_I_P2, tau_I_P3}, {tau_T_P1, tau_T_P2, tau_T_P3}, 't_I (days)', 't_T (days)'}
};

% Predefined text positions (normalised coordinates) for correlation annotations.
% Each row corresponds to (subplot_index, condition_index) in row‑major order.
textPos = [0.05, 0.900;  
           0.05, 0.775;  
           0.05, 0.650;  
           0.50, 0.350;  
           0.50, 0.225;
           0.50, 0.100;
           0.05, 0.900;  
           0.05, 0.775;
           0.05, 0.650];

% Loop over the three subplots.
for idx = 1:nSubplots
    % Compute subplot position.
    left = leftMargin + (idx-1) * (subplotWidth + gap);
    bottom = bottomMargin;
    width = subplotWidth;
    height = 1 - bottomMargin - topMargin;
    
    ax = subplot('Position', [left, bottom, width, height]);
    hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    
    xData = subplotConfigs{idx}{1};
    yData = subplotConfigs{idx}{2};
    xLabel = subplotConfigs{idx}{3};
    yLabel = subplotConfigs{idx}{4};
    
    % For each condition (g = 1,2,3) plot the data, fit a power law,
    % and annotate the correlation.
    for g = 1:3
        x = xData{g}(:);
        y = yData{g}(:);
        
        % Scatter plot (filled circles with white edge).
        scatter(ax, x, y, MarkerSize, 'MarkerFaceColor', colors_rgb(g,:), 'MarkerEdgeColor', 'w');
        
        % Spearman rank correlation (non‑parametric).
        [rho, pval] = corr(x, y, 'Type', 'Spearman');
        
        % Log‑log linear fit: y = a * x^b  →  log10(y) = b*log10(x) + log10(a)
        logx = log10(x);
        logy = log10(y);
        [p_coef, S] = polyfit(logx, logy, 1);
        
        % Generate fitted curve over the full x‑range.
        x_fit_log = linspace(min(logx), max(logx), 100);
        y_fit_log = polyval(p_coef, x_fit_log);
        x_fit = 10.^x_fit_log;
        y_fit = 10.^y_fit_log;
        plot(ax, x_fit, y_fit, 'Color', colors_rgb(g,:), 'LineWidth', LineWidth);
        
        % Compute 95% confidence interval for the fitted line (prediction
        % interval for the mean response).
        n = length(logx);
        resid = logy - polyval(p_coef, logx);
        resid_var = sum(resid.^2) / (n-2);
        se_mean = sqrt(resid_var * (1/n + (x_fit_log - mean(logx)).^2 / sum((logx - mean(logx)).^2)));
        t_val = tinv(0.975, n-2);
        y_fit_log_ci_low = y_fit_log - t_val * se_mean;
        y_fit_log_ci_up  = y_fit_log + t_val * se_mean;
        y_fit_ci_low = 10.^y_fit_log_ci_low;
        y_fit_ci_up  = 10.^y_fit_log_ci_up;
        
        % Shaded confidence interval.
        fill(ax, [x_fit, fliplr(x_fit)], [y_fit_ci_up, fliplr(y_fit_ci_low)], ...
            colors_rgb(g,:), 'FaceAlpha', FaceAlpha, 'EdgeColor', 'none');
        
        % Add correlation text (Spearman ρ and p‑value) at predefined position.
        text(textPos((idx-1)*3 + g, 1), textPos((idx-1)*3 + g, 2), ...
            sprintf('%s: \\rho = %.2f, p = %.2e', labels{g}, rho, pval), ...
            'Units', 'normalized', 'FontSize', FontSize-2, ...
            'Color', colors_rgb(g,:), 'EdgeColor', 'none');
    end
    
    % Set log‑log scales and axis labels.
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xlabel(ax, xLabel, 'Interpreter', 'tex', 'FontSize', FontSize);
    ylabel(ax, yLabel, 'Interpreter', 'tex', 'FontSize', FontSize);
end

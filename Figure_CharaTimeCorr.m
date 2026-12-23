%% Characteristic Times and Correlations
% Load population dynamics data for 3 conditions (P1, P2, P3), compute
% characteristic times for the 4 T-cell states (R, P, I, T), and plot
% scatter plots with log-log fits and Spearman correlations.
%
% Conditions : P1, P2, P3 (100 simulations each)
% States     : R (reactive), P (progenitor), I (intermediate), T (terminal)

%% 1. Load and preprocess data
conditions = {'P1', 'P2', 'P3'};
states = {'R', 'P', 'I', 'T'};
nCond = length(conditions);
nSim = 100;                     % simulations per condition (columns)
t = 0:0.01:25;                  % time vector (days)

raw = struct();
prop = struct();

for i = 1:nCond
    cond = conditions{i};

    % Load raw counts
    raw.R = cell2mat(struct2cell(load(['./Data/PopDynamics/R_VP_' cond '.mat'])));
    raw.P = cell2mat(struct2cell(load(['./Data/PopDynamics/P_VP_' cond '.mat'])));
    raw.I = cell2mat(struct2cell(load(['./Data/PopDynamics/I_VP_' cond '.mat'])));
    raw.T = cell2mat(struct2cell(load(['./Data/PopDynamics/T_VP_' cond '.mat'])));

    % Proportions within the exhausted pool (R + P + I + T)
    All = raw.R + raw.P + raw.I + raw.T;
    prop.R = raw.R ./ All;
    prop.P = raw.P ./ All;
    prop.I = raw.I ./ All;
    prop.T = raw.T ./ All;

    % Replace first time point with second to remove initial transient
    prop.R(1,:) = prop.R(2,:);
    prop.P(1,:) = prop.P(2,:);
    prop.I(1,:) = prop.I(2,:);
    prop.T(1,:) = prop.T(2,:);

    % Store per-condition variables (R_P1, P_P1, ...) for later lookup
    eval(['R_' cond ' = prop.R;']);
    eval(['P_' cond ' = prop.P;']);
    eval(['I_' cond ' = prop.I;']);
    eval(['T_' cond ' = prop.T;']);
end

%% 2. Compute characteristic times
% Thresholds:
%   tau_R = time when R first drops below 0.5
%   tau_T = time when T first rises above 0.25
%   tau_P = time of the P peak
%   tau_I = time of the I peak
threshold_R = 0.5;
threshold_T = 0.25;

% Preallocate per-condition result vectors
tau_R_P1 = zeros(1, nSim); tau_R_P2 = zeros(1, nSim); tau_R_P3 = zeros(1, nSim);
tau_P_P1 = zeros(1, nSim); tau_P_P2 = zeros(1, nSim); tau_P_P3 = zeros(1, nSim);
tau_I_P1 = zeros(1, nSim); tau_I_P2 = zeros(1, nSim); tau_I_P3 = zeros(1, nSim);
tau_T_P1 = zeros(1, nSim); tau_T_P2 = zeros(1, nSim); tau_T_P3 = zeros(1, nSim);
P_max_P1 = zeros(1, nSim); P_max_P2 = zeros(1, nSim); P_max_P3 = zeros(1, nSim);
I_max_P1 = zeros(1, nSim); I_max_P2 = zeros(1, nSim); I_max_P3 = zeros(1, nSim);

for i = 1:nCond
    cond = conditions{i};

    % Retrieve proportions for this condition
    R = eval(['R_' cond]);
    P = eval(['P_' cond]);
    I = eval(['I_' cond]);
    T = eval(['T_' cond]);

    % Local results for this condition
    tau_R = zeros(1, nSim);
    tau_P = zeros(1, nSim);
    tau_I = zeros(1, nSim);
    tau_T = zeros(1, nSim);
    P_max = zeros(1, nSim);
    I_max = zeros(1, nSim);

    for k = 1:nSim
        % tau_R: first time R <= threshold_R
        idx = find(R(:,k) <= threshold_R, 1, 'first');
        tau_R(k) = t(idx);

        % tau_P: time of P peak
        [P_max(k), idx] = max(P(:,k));
        tau_P(k) = t(idx);

        % tau_I: time of I peak
        [I_max(k), idx] = max(I(:,k));
        tau_I(k) = t(idx);

        % tau_T: first time T >= threshold_T
        idx = find(T(:,k) >= threshold_T, 1, 'first');
        tau_T(k) = t(idx);
    end

    % Store per-condition results
    eval(['tau_R_' cond ' = tau_R;']);
    eval(['tau_P_' cond ' = tau_P;']);
    eval(['tau_I_' cond ' = tau_I;']);
    eval(['tau_T_' cond ' = tau_T;']);
    eval(['P_max_' cond ' = P_max;']);
    eval(['I_max_' cond ' = I_max;']);
end

%% 3. Scatter plots with power-law fits and Spearman correlations
hexColors = {'#0057ca', '#0886e9', '#71cbff'};
colors_rgb = zeros(3,3);
for k = 1:3
    hex = hexColors{k};
    colors_rgb(k,:) = [hex2dec(hex(2:3)), hex2dec(hex(4:5)), hex2dec(hex(6:7))] / 255;
end
labels = {'A', 'B', 'C'};
FontSize = 13;
FaceAlpha = 0.2;
MarkerSize = 20;
LineWidth = 1.5;

% Figure size in centimeters
figure('Units', 'centimeters', 'Position', [2, 2, 28, 8]);

% Manual subplot layout (normalized units)
leftMargin   = 0.08;
rightMargin  = 0.05;
bottomMargin = 0.22;
topMargin    = 0.12;
gap          = 0.05;
nSubplots    = 3;
subplotWidth = (1 - leftMargin - rightMargin - (nSubplots-1)*gap) / nSubplots;

% {x data, y data, xlabel, ylabel} for each subplot
subplotConfigs = {
    {{tau_R_P1, tau_R_P2, tau_R_P3}, {tau_P_P1, tau_P_P2, tau_P_P3}, 't_R (days)', 't_P (days)'};
    {{tau_P_P1, tau_P_P2, tau_P_P3}, {tau_I_P1, tau_I_P2, tau_I_P3}, 't_P (days)', 't_I (days)'};
    {{tau_I_P1, tau_I_P2, tau_I_P3}, {tau_T_P1, tau_T_P2, tau_T_P3}, 't_I (days)', 't_T (days)'}
};

% Predefined positions (normalized) for correlation text annotations
textPos = [0.05, 0.900;
           0.05, 0.800;
           0.05, 0.700;
           0.35, 0.300;
           0.35, 0.200;
           0.35, 0.100;
           0.05, 0.900;
           0.05, 0.800;
           0.05, 0.700];

for idx = 1:nSubplots
    % Subplot position
    left = leftMargin + (idx-1) * (subplotWidth + gap);
    bottom = bottomMargin;
    width = subplotWidth;
    height = 1 - bottomMargin - topMargin;

    ax = subplot('Position', [left, bottom, width, height]);
    hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');

    xData  = subplotConfigs{idx}{1};
    yData  = subplotConfigs{idx}{2};
    xLabel = subplotConfigs{idx}{3};
    yLabel = subplotConfigs{idx}{4};

    for g = 1:3
        x = xData{g}(:);
        y = yData{g}(:);

        % Scatter points
        scatter(ax, x, y, MarkerSize, ...
            'MarkerFaceColor', colors_rgb(g,:), 'MarkerEdgeColor', 'w');

        % Spearman rank correlation
        [rho, pval] = corr(x, y, 'Type', 'Spearman');

        % Log-log linear fit (power law: y = a * x^b)
        logx = log10(x);
        logy = log10(y);
        [p_coef, S] = polyfit(logx, logy, 1);

        % Fitted curve in linear space
        x_fit_log = linspace(min(logx), max(logx), 100);
        y_fit_log = polyval(p_coef, x_fit_log);
        x_fit = 10.^x_fit_log;
        y_fit = 10.^y_fit_log;
        plot(ax, x_fit, y_fit, 'Color', colors_rgb(g,:), 'LineWidth', LineWidth);

        % 95% confidence interval of the fit
        n = length(logx);
        resid = logy - polyval(p_coef, logx);
        resid_var = sum(resid.^2) / (n-2);
        se_mean = sqrt(resid_var * (1/n + (x_fit_log - mean(logx)).^2 / sum((logx - mean(logx)).^2)));
        t_val = tinv(0.975, n-2);
        y_fit_log_ci_low = y_fit_log - t_val * se_mean;
        y_fit_log_ci_up  = y_fit_log + t_val * se_mean;
        y_fit_ci_low = 10.^y_fit_log_ci_low;
        y_fit_ci_up  = 10.^y_fit_log_ci_up;

        % Shaded confidence band
        fill(ax, [x_fit, fliplr(x_fit)], [y_fit_ci_up, fliplr(y_fit_ci_low)], ...
            colors_rgb(g,:), 'FaceAlpha', FaceAlpha, 'EdgeColor', 'none');

        % Correlation text
        text(textPos((idx-1)*3 + g, 1), textPos((idx-1)*3 + g, 2), ...
            sprintf('%s: \\rho = %.2f, p = %.2e', labels{g}, rho, pval), ...
            'Units', 'normalized', 'FontSize', FontSize-2, ...
            'Color', colors_rgb(g,:), 'EdgeColor', 'none');
    end

    % Reference line y = x (only over the shared axis range)
    xLimits = xlim(ax);
    yLimits = ylim(ax);
    diagonalRange = [max(xLimits(1), yLimits(1)), min(xLimits(2), yLimits(2))];
    if diagonalRange(1) < diagonalRange(2)
        hReference = plot(ax, diagonalRange, diagonalRange, '--', ...
            'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
        uistack(hReference, 'bottom');
    end

    % Linear axes and labels
    set(ax, 'XScale', 'linear', 'YScale', 'linear');
    xlabel(ax, xLabel, 'Interpreter', 'tex', 'FontSize', FontSize);
    ylabel(ax, yLabel, 'Interpreter', 'tex', 'FontSize', FontSize);
end
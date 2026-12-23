clear; close all;

%% ========================= Parameter settings =========================
dt = 0.01;                 
conversion = 6.95e-6;     

% Colors (same as elsewhere)
color = struct('control', '#0057ca', 'antiPD1', '#0886e9', 'combo', '#71cbff', ...
    'prog', '#fdb338', 'int', '#f26849', 'term', '#ce0300');

% Plot aesthetics
LineWidth = 1.5;
FontSize = 10;
MarkerSize = 4.5;
x_state = 0.05;
y_state = 0.5;

%% ========================= Experimental data =========================
% Tumor volume (3 groups): time, mean, lower/upper error
exp_tumor_time = [6 9 12 15 18];   % days
exp_tumor = struct();
exp_tumor.control = struct('mean', [32 100 362 592 1078], 'neg', [26 40 120 162 260], 'pos', [26 40 120 162 260]);
exp_tumor.antiPD1 = struct('mean', [41.5 89.6 137.8 172 353], 'neg', [0 0 37.5 77 206], 'pos', [0 0 37.5 77 206]);
exp_tumor.combo = struct('mean', [41.5 89.6 112 112 231], 'neg', [0 0 0 0 104], 'pos', [0 0 0 0 104]);

% T-cell subset proportions (control group)
exp_tcell_time = [9 12 15 18 21];   % days
exp_prop = struct();
exp_prop.prog = struct('mean', [72 43.44 29.73 25.18 15.34]/100, ...
                       'neg', [3.26 7.36 3.73 8.92 2.71]/100, ...
                       'pos', [3.26 7.36 3.73 8.92 2.71]/100);
exp_prop.int = struct('mean', [26.38 35.24 31.12 17.03 17.85]/100, ...
                      'neg', [1.36 4.21 2.66 1.84 1.62]/100, ...
                      'pos', [1.36 4.21 2.66 1.84 1.62]/100);
exp_prop.term = struct('mean', [1.36 21.30 39.17 57.83 66.82]/100, ...
                       'neg', [0.27 9.73 5.33 11.08 3.79]/100, ...
                       'pos', [0.27 9.73 5.33 11.08 3.79]/100);

%% ========================= Load model data =========================
% Files in ./Data/Basic/, one per group
model_files = {'Control_data.mat', 'AntiPD1_data.mat', 'AntiPD1CTLA4_data.mat'};
model_data = struct();
for i = 1:length(model_files)
    data = load(fullfile('Data/Basic/', model_files{i}));
    model_data.(erase(model_files{i}, '_data.mat')) = cell2mat(struct2cell(data));
end

% Time vector (shared by all groups)
Time = model_data.Control(:,1);

% Tumor volume
tumor_sim = struct();
tumor_sim.control = conversion * model_data.Control(:,2);
tumor_sim.antiPD1 = conversion * model_data.AntiPD1(:,2);
tumor_sim.combo = conversion * model_data.AntiPD1CTLA4(:,2);

% T-cell subset numbers per group
group_names = {'control', 'antiPD1', 'combo'};
data_names = {'Control', 'AntiPD1', 'AntiPD1CTLA4'};
tcell_sim = struct();
for i = 1:length(group_names)
    group = group_names{i};
    group_data = model_data.(data_names{i});
    tcell_sim.(group).P = group_data(:,4);
    tcell_sim.(group).I = group_data(:,5);
    tcell_sim.(group).T = group_data(:,6);
    tcell_sim.(group).Exhaustion = tcell_sim.(group).P + ...
        tcell_sim.(group).I + tcell_sim.(group).T;
end

%% ========================= Row 1: Tumor volume =========================
figure();
titles = {'Control', 'Anti-PD1', 'Anti-PD1+Anti-CTLA-4'};

for i = 1:3
    group = group_names{i};
    subplot(2,3,i);
    hold on; grid on; box on;

    % Model curve
    plot(Time, tumor_sim.(group), 'LineWidth', LineWidth, 'Color', color.(group));

    % Experimental points
    errorbar(exp_tumor_time, exp_tumor.(group).mean, ...
             exp_tumor.(group).neg, exp_tumor.(group).pos, 'o', ...
             'LineWidth', LineWidth, 'Color', color.(group), ...
             'MarkerSize', MarkerSize, 'MarkerEdgeColor', color.(group), ...
             'MarkerFaceColor', color.(group));

    % R^2 annotation
    idx = round(exp_tumor_time / dt) + 1;
    idx = min(idx, length(tumor_sim.(group)));
    sim_vals = tumor_sim.(group)(idx);
    R2 = Method_R2(exp_tumor.(group).mean(:), sim_vals(:));
    text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', color.(group), 'FontSize', FontSize, 'FontWeight', 'bold');

    legend('Baseline parameters', 'Experimental data', ...
           'FontSize', FontSize-3, 'Location', 'northwest', 'Box', 'off');
    set(gca, 'XLim', [0,20], 'YLim', [0,1500], ...
             'XLabel', text('String', 'Time (days)'), ...
             'YLabel', text('String', 'Tumor volume (mm^3)'), ...
             'Title', text('String', titles{i}), ...
             'FontSize', FontSize, 'FontName', 'Arial');
end

%% ========================= Row 2: T-cell subsets =========================
% Each subset: field name, experimental data, color, label, legend location
subsets = { ...
    struct('field', 'P', 'data', exp_prop.prog, 'color', color.prog, ...
           'label', 'Progenitor', 'Location', 'northeast'); ...
    struct('field', 'I', 'data', exp_prop.int, 'color', color.int, ...
           'label', 'Intermediate', 'Location', 'northeast'); ...
    struct('field', 'T', 'data', exp_prop.term, 'color', color.term, ...
           'label', 'Terminal', 'Location', 'northwest'); ...
};

for j = 1:3
    s = subsets{j};
    subplot(2,3,3+j);
    hold on; grid on; box on;

    % Same color per subset; line style distinguishes the 3 conditions
    p_control = plot(Time, tcell_sim.control.(s.field) ./ tcell_sim.control.Exhaustion, '-', ...
        'LineWidth', LineWidth, 'Color', s.color);
    p_antiPD1 = plot(Time, tcell_sim.antiPD1.(s.field) ./ tcell_sim.antiPD1.Exhaustion, '--', ...
        'LineWidth', LineWidth, 'Color', s.color);
    p_combo = plot(Time, tcell_sim.combo.(s.field) ./ tcell_sim.combo.Exhaustion, ':', ...
        'LineWidth', LineWidth, 'Color', s.color);
    p_data = errorbar(exp_tcell_time, s.data.mean, s.data.neg, s.data.pos, 'o', ...
        'LineWidth', LineWidth, 'Color', s.color, 'MarkerSize', MarkerSize, ...
        'MarkerEdgeColor', s.color, 'MarkerFaceColor', s.color);

    % R^2 for the control group (matches experimental data)
    idx = round(exp_tcell_time / dt) + 1;
    idx = min(idx, length(tcell_sim.control.(s.field)));
    sim_ratio = tcell_sim.control.(s.field)(idx) ./ tcell_sim.control.Exhaustion(idx);
    R2 = Method_R2(s.data.mean(:), sim_ratio(:));
    text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', s.color, 'FontSize', FontSize, 'FontWeight', 'bold');

    legend([p_control, p_antiPD1, p_combo, p_data], ...
        {'Control', 'Anti-PD1', 'Anti-PD1+Anti-CTLA-4', 'Experimental data'}, ...
        'FontSize', FontSize-3, 'Location', s.Location, 'Box', 'off');
    set(gca, 'XLim', [0,25], 'YLim', [0,1], ...
             'XLabel', text('String', 'Time (days)'), ...
             'YLabel', text('String', {strcat(s.label,' exhaustion T cells'), 'ratio in exhausted T cells'}), ...
             'FontSize', FontSize, 'FontName', 'Arial');
end
function Figure(model_data, dt)
% Plot the three treatment results supplied by Main.m.

conversion = 6.95e-6; 

% Colors
color = struct('control', '#0057ca', 'antiPD1', '#0886e9', 'combo', '#71cbff', ...
    'prog', '#fdb338', 'int', '#f26849', 'term', '#ce0300');

% Plot aesthetics
LineWidth = 1.5;
FontSize = 10;
MarkerSize = 4.5;
x_state = 0.05;
y_state = 0.5;

%% Experimental data
exp_tumor_time = [6 9 12 15 18]; 
exp_tumor = struct();
exp_tumor.control = struct('mean', [32 100 362 592 1078], 'neg', [26 40 120 162 260], 'pos', [26 40 120 162 260]);
exp_tumor.antiPD1 = struct('mean', [41.5 89.6 137.8 172 353], 'neg', [0 0 37.5 77 206], 'pos', [0 0 37.5 77 206]);
exp_tumor.combo = struct('mean', [41.5 89.6 112 112 231], 'neg', [0 0 0 0 104], 'pos', [0 0 0 0 104]);

% T cell subset proportions
exp_tcell_time = [9 12 15 18 21];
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

%% ========================= Model data =========================
% Time vector (common)
Time = model_data.Control(:,1);

% Tumor volume simulations
tumor_sim = struct();
tumor_sim.control = conversion * model_data.Control(:,2);
tumor_sim.antiPD1 = conversion * model_data.AntiPD1(:,2);
tumor_sim.combo = conversion * model_data.AntiPD1CTLA4(:,2);

% T cell subset numbers for Control group
P_sim = model_data.Control(:,4);
I_sim = model_data.Control(:,5);
T_sim = model_data.Control(:,6);
Exhaustion = P_sim + I_sim + T_sim;

figure();
group_names = {'control', 'antiPD1', 'combo'};
titles = {'Control', 'Anti-PD1', 'Anti-PD1+Anti-CTLA-4'};

for i = 1:3
    group = group_names{i};
    subplot(2,3,i);
    hold on; grid on; box on;
    
    % Model curve
    plot(Time, tumor_sim.(group), 'LineWidth', LineWidth, 'Color', color.(group));
    
    % Experimental data points
    errorbar(exp_tumor_time, exp_tumor.(group).mean, ...
             exp_tumor.(group).neg, exp_tumor.(group).pos, 'o', ...
             'LineWidth', LineWidth, 'Color', color.(group), ...
             'MarkerSize', MarkerSize, 'MarkerEdgeColor', color.(group), ...
             'MarkerFaceColor', color.(group));
    
    % R² value
    idx = round(exp_tumor_time / dt) + 1;
    idx = min(idx, length(tumor_sim.(group)));
    sim_curve = tumor_sim.(group);
    sim_vals = sim_curve(idx);
    R2 = Method_R2(exp_tumor.(group).mean(:), sim_vals(:));
    text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', color.(group), 'FontSize', FontSize, 'FontWeight', 'bold');
    
    legend('Baseline parameters', 'Experimental data', 'FontSize', FontSize-3, 'Location', 'northwest', 'Box', 'off');
    set(gca, 'XLim', [0,20], 'YLim', [0,1500], ...
             'XLabel', text('String', 'Time (days)'), ...
             'YLabel', text('String', 'Tumor volume (mm^3)'), ...
             'Title', text('String', titles{i}), ...
             'FontSize', FontSize, 'FontName', 'Arial');
end

% Define subsets: (variable, experimental data, color, label)
subsets = { ...
    struct('var', P_sim, 'data', exp_prop.prog, 'color', color.prog, ...
           'label', 'Progenitor', 'ylim_left', [0 1.5e6], 'Location', 'northeast'); ...
    struct('var', I_sim, 'data', exp_prop.int, 'color', color.int, ...
           'label', 'Intermediate', 'ylim_left', [0 1.5e6], 'Location', 'northeast'); ...
    struct('var', T_sim, 'data', exp_prop.term, 'color', color.term, ...
           'label', 'Terminal', 'ylim_left', [0 3e6], 'Location', 'northwest'); ...
};

for j = 1:3
    s = subsets{j};
    subplot(2,3,3+j);
    hold on; grid on; box on;
    p1 = plot(Time, s.var ./ Exhaustion, '-', 'LineWidth', LineWidth, 'Color', s.color);
    p2 = errorbar(exp_tcell_time, s.data.mean, s.data.neg, s.data.pos, 'o', ...
                  'LineWidth', LineWidth, 'Color', s.color, 'MarkerSize', MarkerSize, ...
                  'MarkerEdgeColor', s.color, 'MarkerFaceColor', s.color);
    
    % R² for proportion
    idx = round(exp_tcell_time / dt) + 1;
    idx = min(idx, length(s.var));
    sim_ratio = s.var(idx) ./ Exhaustion(idx);
    R2 = Method_R2(s.data.mean(:), sim_ratio(:));
    text(x_state, y_state, sprintf('R^2 = %.2f', R2), 'Units', 'normalized', ...
         'Color', s.color, 'FontSize', FontSize, 'FontWeight', 'bold');
    legend([p1, p2], {'Baseline parameters', 'Experimental data'}, ...
        'FontSize', FontSize-3, 'Location', s.Location, 'Box', 'off');
    set(gca, 'XLim', [0,25], 'YLim', [0,1], 'XLabel', text('String', 'Time (days)'), ...
             'YLabel', text('String', {strcat(s.label,' exhaustion T cells'), 'ratio in exhausted T cells'}), ...
             'FontSize', FontSize, 'FontName', 'Arial');
end

% Set and save figure position (units: centimeters)
set(gcf, 'unit', 'centimeters', 'position', [2 2 28 14]);

end

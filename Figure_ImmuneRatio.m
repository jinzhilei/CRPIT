%% T-cell-to-tumor ratios: posterior mean and 90% confidence interval
% One panel per T-cell state. Colors = state; line styles = treatment.

%% 1. Parameters
t = 0:0.01:25;                      % time vector (days)
LineWidth = 1.5;                    % line thickness
FontSize = 10;                      % axis font size

% T-cell states and their colors
states = {'R', 'P', 'I', 'T'};
stateColors = {[154 205 50]/255, ...    % R: #9acd32
               [253 179 56]/255, ...    % P: #fdb338
               [242 104 73]/255, ...    % I: #f26849
               [206 3 0]/255};          % T: #ce0300
stateTitles = {'Tumor-reactive', 'Progenitor exhaustion', ...
               'Intermediate exhaustion', 'Terminal exhaustion'};

conditions = {'P1', 'P2', 'P3'};
condTitles = {'A', 'B', 'C'};
condLineStyles = {'-', '--', '-.'};

%% 2. Load data and compute ratio summaries
% Ratio is computed per posterior sample, then summarized by mean and
% 5th/95th percentiles (90% CI).
meanData = struct();
lowData = struct();
highData = struct();

for s = 1:length(states)
    state = states{s};
    meanData.(state) = struct();
    lowData.(state) = struct();
    highData.(state) = struct();

    for c = 1:length(conditions)
        cond = conditions{c};
        tumor = cell2mat(struct2cell(load(['./Data/PopDynamics/C_VP_', cond, '.mat'])));
        tcell = cell2mat(struct2cell(load(['./Data/PopDynamics/', state, '_VP_', cond, '.mat'])));

        ratio = tcell ./ tumor;
        meanData.(state).(cond) = mean(ratio, 2)';
        lowData.(state).(cond) = prctile(ratio, 5, 2)';
        highData.(state).(cond) = prctile(ratio, 95, 2)';
    end
end

%% 3. Plot: one state per panel
figure();
set(gcf, 'Units', 'centimeters', 'Position', [2 2 28 5.5]);
tiledlayout(1, 4, 'Padding', 'compact', 'TileSpacing', 'compact');

for s = 1:length(states)
    state = states{s};
    nexttile;
    hold on; grid on; box on;

    for c = 1:length(conditions)
        cond = conditions{c};
        meanVec = meanData.(state).(cond);
        lowVec = lowData.(state).(cond);
        highVec = highData.(state).(cond);

        % 90% CI band
        fill([t, fliplr(t)], [lowVec, fliplr(highVec)], stateColors{s}, ...
            'EdgeColor', 'none', 'FaceAlpha', 0.15, 'HandleVisibility', 'off');

        % Mean ratio line
        plot(t, meanVec, condLineStyles{c}, 'Color', stateColors{s}, ...
            'LineWidth', LineWidth, 'DisplayName', condTitles{c});
    end

    xlim([0 25]);
    xlabel('Time (days)');
    ylabel('T cell : tumor cell');
    title(stateTitles{s});
    set(gca, 'FontSize', FontSize, 'FontName', 'Arial');
    legend('Location', 'northwest', 'FontSize', FontSize-2, 'Box', 'off');
end

%% Data Processing and Visualization (State-wise Subplots)
% Load population dynamics data for 3 conditions (P1, P2, P3), compute
% the mean of the 4 T-cell state proportions over time, and plot each
% state in its own subplot with the 3 conditions overlaid.

%% 1. Parameters
t = 0:0.01:25;                      % time vector (days)
LineWidth = 1.5;                    % line thickness
FontSize = 10;                      % axis font size

% T-cell states and their colors
states = {'R', 'P', 'I', 'T'};
stateColors = {[154 205 50]/255, ...    % R: #9acd32
               [253 179 56]/255, ...   % P: #fdb338
               [242 104 73]/255, ...   % I: #f26849
               [206 3 0]/255};         % T: #ce0300
stateTitles = {'Tumor-reactive', 'Progenitor exhaustion', ...
               'Intermediate exhaustion', 'Terminal exhaustion'};

conditions = {'P1', 'P2', 'P3'};
condTitles = {'A', 'B', 'C'};
condLineStyles = {'-', '--', '-.'};    % line styles for P1/P2/P3

%% 2. Load data and compute mean proportions
% meanData.(state).(condition): vector over time
meanData = struct();

for s = 1:length(states)
    state = states{s};
    meanData.(state) = struct();

    for c = 1:length(conditions)
        cond = conditions{c};

        % Load this state's raw data
        raw = cell2mat(struct2cell(load(['./Data/PopDynamics/', state, '_VP_', cond, '.mat'])));

        % Sum the other three states to get the total
        otherStates = setdiff(states, state);
        total = raw;
        for os = 1:length(otherStates)
            otherRaw = cell2mat(struct2cell(load(['./Data/PopDynamics/', otherStates{os}, '_VP_', cond, '.mat'])));
            total = total + otherRaw;
        end

        % Proportion within the exhausted pool
        prop = raw ./ total;

        % Replace first time point with second (remove initial transient)
        prop(1,:) = prop(2,:);

        % Mean across simulations
        meanVec = mean(prop, 2)';

        % Consistent first time point
        meanVec(1) = meanVec(2);

        % Store
        meanData.(state).(cond) = meanVec;
    end
end

%% 3. Plot: one subplot per state, 3 conditions overlaid
figure();
set(gcf, 'Units', 'centimeters', 'Position', [2 2 28 5.5]);
tiledlayout(1, 4, 'Padding', 'compact', 'TileSpacing', 'compact');

% Per-state y-axis limits (order: R, P, I, T)
yLimits = {[0 1], [0 0.4], [0 0.3], [0 0.7]};

for s = 1:4
    state = states{s};
    nexttile;
    hold on; grid on; box on;

    % One line per condition (same color, different line style)
    for c = 1:3
        cond = conditions{c};
        meanVec = meanData.(state).(cond);

        plot(t, meanVec, condLineStyles{c}, 'Color', stateColors{s}, ...
            'LineWidth', LineWidth, 'DisplayName', condTitles{c});
    end

    % Axis settings
    xlim([0 25]);
    ylim(yLimits{s});
    xlabel('Time (days)'); ylabel('Cell proportion'); title(stateTitles{s});
    set(gca, 'FontSize', FontSize, 'FontName', 'Arial');

    % Legend (all subplots; adjust Location if needed)
    legend('Location', 'best', 'FontSize', FontSize-2, 'Box', 'off');
end
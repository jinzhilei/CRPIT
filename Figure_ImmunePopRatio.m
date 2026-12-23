%% Data Processing and Visualization
% Load population dynamics data for 3 conditions (P1, P2, P3), compute
% mean and 5th/95th percentiles of the 4 T-cell state proportions over
% time, and plot time series with shaded confidence bands.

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
condTitles = {'Control (A)', 'Anti-PD-1 (B)', 'Anti-PD-1+Anti-CTLA-4 (C)'};

%% 2. Load data and compute summary statistics
% meanData/lowData/highData.(state).(condition): vectors over time
meanData = struct();
lowData  = struct();
highData = struct();

for s = 1:length(states)
    state = states{s};
    meanData.(state) = struct();
    lowData.(state)  = struct();
    highData.(state) = struct();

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

        % Mean and percentiles across simulations
        meanVec = mean(prop, 2)';
        lowVec  = prctile(prop, 5, 2)';
        highVec = prctile(prop, 95, 2)';

        % Consistent first time point
        meanVec(1) = meanVec(2);
        lowVec(1)  = lowVec(2);
        highVec(1) = highVec(2);

        % Store
        meanData.(state).(cond) = meanVec;
        lowData.(state).(cond)  = lowVec;
        highData.(state).(cond) = highVec;
    end
end

%% 3. Plot time series with mean lines and confidence bands
figure();
set(gcf, 'Units', 'centimeters', 'Position', [2 2 28 5.5]);
tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');

for c = 1:3
    cond = conditions{c};
    nexttile;
    hold on; grid on; box on;

    % One state per curve (with band + mean line)
    for s = 1:4
        state = states{s};
        meanVec = meanData.(state).(cond);
        lowVec  = lowData.(state).(cond);
        highVec = highData.(state).(cond);

        % Credible band
        fill([t, fliplr(t)], [lowVec, fliplr(highVec)], stateColors{s}, ...
            'EdgeColor', 'none', 'FaceAlpha', 0.3);

        % Mean line
        plot(t, meanVec, '-', 'Color', stateColors{s}, ...
            'LineWidth', LineWidth, 'DisplayName', stateTitles{s});
    end

    % Axis settings
    xlim([0 25]); ylim([0 1]);
    xlabel('Time (days)'); ylabel('Cell proportion'); title(condTitles{c});
    set(gca, 'FontSize', FontSize, 'FontName', 'Arial');
end

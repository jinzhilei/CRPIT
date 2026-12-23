%% Parameter Posterior Distributions (ABC-SMC)
% Plot posterior distributions of 13 model parameters across 5 ABC-SMC
% iterations, for 3 conditions (P1/P2/P3). Subplots are arranged in a
% 2x10 grid: subplots 1-10 -> P1, 11-12 -> P2, 13 -> P3.
%
% Each subplot shows one parameter; 5 colored curves correspond to the
% 5 ABC-SMC iterations (j = 1..5).
%
% Data files : ./Data/ABCSMC/Matrix_<j>_<cond>.mat   (posterior samples)
%              ./Data/ABCSMC/Weight_<j>_<cond>.mat   (sample weights)

%% 1. Plot setup
nPoints = 100;                      % Number of x points for density curve
m = 5;                              % Number of ABC-SMC iterations
FontSize = 6;                       % Font size for titles and axes

%% 2. Parameter labels (LaTeX) and colors per condition
% P1: 10 parameters (blue palette)
Lable_1 = {'$\alpha_C$', '$K_C$', '$N$', '$K_Q$', '$\varphi_P$', ...
           '$K_P$', '$\varphi_I$', '$K_I$', '$\varphi_T$', '$K_T$'};

% P2: 2 parameters (red palette)
Lable_2 = {'$\varphi_P$', '$\eta_C$'};

% P3: 1 parameter (green palette)
Lable_3 = {'$\lambda_R$'};

% Colors: 5 shades for 5 iterations, one palette per condition
Colors_1 = {'#B0E2FF', '#00BFFF', '#1E90FF', '#0000FF', '#0000CD'};   % P1
Colors_2 = {'#FFE4E1', '#FF7256', '#FF4500', '#FF0000', '#CD0000'};   % P2
Colors_3 = {'#CAFF70', '#B3EE3A', '#76EE00', '#66CD00', '#00CD00'};   % P3

LineWidths = [0.75 0.75 0.75 0.75 0.75];   % Line width per iteration

%% 3. Create figure
figure()

%% 4. Subplots 1-10: P1 parameters (rows 1-10 of Matrix)
for i = 1:10
    subplot(2,10,i)
    hold on; grid on; box on;

    for j = 1:m
        % Load posterior samples and weights for iteration j
        Matrix = cell2mat(struct2cell(load(strcat('./Data/ABCSMC/Matrix_', num2str(j), '_P1.mat'))));
        Weight = cell2mat(struct2cell(load(strcat('./Data/ABCSMC/Weight_', num2str(j), '_P1.mat'))));

        % Density estimate for parameter i
        [x, y] = Method_DisWeight(Matrix(i,:), Weight, nPoints);
        plot(x, y, 'LineWidth', LineWidths(j), 'Color', Colors_1{j});

        % Axes settings and LaTeX title
        set(gca, 'XLim', [min(x), max(x)], ...
            'Title', text('String', Lable_1{i}, 'Interpreter', 'latex'), ...
            'FontSize', FontSize, 'FontName', 'Arial');
    end
end

%% 5. Subplots 11-12: P2 parameters (rows 10-11 of Matrix)
for i = 1:2
    subplot(2,10,10+i)
    hold on; grid on; box on;

    for j = 1:m
        Matrix = cell2mat(struct2cell(load(strcat('./Data/ABCSMC/Matrix_', num2str(j), '_P2.mat'))));
        Weight = cell2mat(struct2cell(load(strcat('./Data/ABCSMC/Weight_', num2str(j), '_P2.mat'))));

        % Parameter index: row 10 for i=1, row 11 for i=2
        [x, y] = Method_DisWeight(Matrix(9+i,:), Weight, nPoints);
        plot(x, y, 'LineWidth', LineWidths(j), 'Color', Colors_2{j});

        set(gca, 'XLim', [min(x), max(x)], ...
            'Title', text('String', Lable_2{i}, 'Interpreter', 'latex'), ...
            'FontSize', FontSize, 'FontName', 'Arial');
    end
end

%% 6. Subplot 13: P3 parameter (row 12 of Matrix)
for i = 1
    subplot(2,10,12+i)
    hold on; grid on; box on;

    for j = 1:m
        Matrix = cell2mat(struct2cell(load(strcat('./Data/ABCSMC/Matrix_', num2str(j), '_P3.mat'))));
        Weight = cell2mat(struct2cell(load(strcat('./Data/ABCSMC/Weight_', num2str(j), '_P3.mat'))));

        % Parameter index: row 12
        [x, y] = Method_DisWeight(Matrix(11+i,:), Weight, nPoints);
        plot(x, y, 'LineWidth', LineWidths(j), 'Color', Colors_3{j});

        set(gca, 'XLim', [min(x), max(x)], ...
            'Title', text('String', Lable_3{i}, 'Interpreter', 'latex'), ...
            'FontSize', FontSize, 'FontName', 'Arial');
    end
end

%% 7. Set figure size (in centimeters)
set(gcf, 'unit', 'centimeters', 'position', [2 2 28 4.5]);
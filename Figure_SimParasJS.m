%% ABC-SMC posterior stability for Control parameters
% Track how each Control (P1) parameter's weighted marginal posterior
% changes between consecutive ABC-SMC populations via Jensen-Shannon
% divergence (values near 0 = stable).

clear; close all;

%% 1. Plot settings
generations = 1:5;
transitionLabels = {'1 \rightarrow 2', '2 \rightarrow 3', ...
    '3 \rightarrow 4', '4 \rightarrow 5'};
parameterLabels = {'$\alpha_C$', '$K_C$', '$N$', '$K_t$', '$\varphi_P$', ...
    '$K_P$', '$\varphi_I$', '$K_I$', '$\varphi_T$', '$K_T$'};
nParameters = length(parameterLabels);
nBins = 25;                         % common histogram bins for JS divergence
LineWidth = 1.5;
FontSize = 10;
lineColor = '#0057ca';

%% 2. Load the 5 Control populations
matrices = cell(1, length(generations));
weights = cell(1, length(generations));
for g = 1:length(generations)
    generation = generations(g);
    matrices{g} = loadFirstNumericArray( ...
        sprintf('./Data/ABCSMC/Matrix_%d_P1.mat', generation));
    weights{g} = loadFirstNumericArray( ...
        sprintf('./Data/ABCSMC/Weight_%d_P1.mat', generation));
    weights{g} = weights{g}(:) ./ sum(weights{g}(:));
end

%% 3. JS divergence between consecutive populations
JS = zeros(nParameters, length(generations)-1);
for p = 1:nParameters
    for g = 2:length(generations)
        xPrevious = matrices{g-1}(p, :)';
        xCurrent = matrices{g}(p, :)';
        JS(p, g-1) = weightedJSDivergence( ...
            xPrevious, weights{g-1}, xCurrent, weights{g}, nBins);
    end
end

%% 4. Plot: one panel per Control parameter
figure();
set(gcf, 'Units', 'centimeters', 'Position', [2 2 28 11]);
tiledlayout(2, 5, 'Padding', 'loose', 'TileSpacing', 'loose');

for p = 1:nParameters
    nexttile;
    plot(1:length(transitionLabels), JS(p, :), '-o', ...
        'Color', lineColor, 'LineWidth', LineWidth, ...
        'MarkerSize', 4, 'MarkerFaceColor', lineColor);
    grid on; box on;
    xlim([0.8, length(transitionLabels)+0.2]);
    xticks(1:length(transitionLabels));
    xticklabels(transitionLabels);
    xlabel('Consecutive populations');
    ylabel('JS divergence');
    ylim([0 1]);
    title(parameterLabels{p}, 'Interpreter', 'latex');
    set(gca, 'FontSize', FontSize, 'FontName', 'Arial');
end

%% Local functions
function array = loadFirstNumericArray(filename)
    loaded = load(filename);
    names = fieldnames(loaded);
    array = loaded.(names{1});
end

function js = weightedJSDivergence(x1, w1, x2, w2, nBins)
    x1 = x1(:); w1 = w1(:) ./ sum(w1(:));
    x2 = x2(:); w2 = w2(:) ./ sum(w2(:));
    lower = min([x1; x2]);
    upper = max([x1; x2]);
    if upper == lower
        js = 0;
        return;
    end

    edges = linspace(lower, upper, nBins + 1);
    p = weightedHistogram(x1, w1, edges);
    q = weightedHistogram(x2, w2, edges);
    midpoint = (p + q) / 2;
    js = 0.5 * sum(p(p > 0) .* log2(p(p > 0) ./ midpoint(p > 0))) + ...
        0.5 * sum(q(q > 0) .* log2(q(q > 0) ./ midpoint(q > 0)));
end

function probability = weightedHistogram(x, w, edges)
    bin = discretize(x, edges);
    bin(x == edges(end)) = length(edges) - 1;
    valid = ~isnan(bin);
    probability = accumarray(bin(valid), w(valid), [length(edges)-1, 1], @sum, 0);
    probability = probability ./ sum(probability);
end
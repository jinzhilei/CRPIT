% Visualisation of Second-Order Sobol' Sensitivity Indices (Sij) for All Cell States
% =========================================================================
% SCRIPT:  Second-Order Sensitivity Heatmaps
%
% PURPOSE:
%   This script visualises the second-order Sobol' sensitivity indices (Sij)
%   for all five cell populations (C, R, P, I, T) over five time points
%   (days 5, 10, 15, 20, 25). The second-order indices capture the
%   interaction effects between pairs of parameters on the model output.
%
%   For each cell state, the script loads a cell array containing five
%   matrices (one per time point), each representing the 10×10 Sij matrix.
%   The diagonal elements (self-interactions) are set to zero. The matrices
%   are then visualised as heatmaps using a diverging colour map
%   (Color_RdYlBu), with colour limits fixed between 0 and 1.
%
%   The output consists of five figures (one per cell state), each with
%   five heatmap subplots arranged in a 3×2 grid (one subplot per time
%   point). All axes are labelled with parameter names (LaTeX format).
%
% INPUT DATA:
%   - Five .mat files in './Data/Sobol/':
%       Sij_C.mat, Sij_R.mat, Sij_P.mat, Sij_I.mat, Sij_T.mat
%     Each contains a variable Sij_<state> which is a 1×5 cell array.
%     Each cell element is a 10×10 matrix of second-order indices for a
%     given time point.
%   - Color_RdYlBu.m (user‑defined function for the colour map)
%
% OUTPUT:
%   Five figures saved in the './Figure/' directory:
%     - Data_C_Sij.{pdf, png}
%     - Data_R_Sij.{pdf, png}
%     - Data_P_Sij.{pdf, png}
%     - Data_I_Sij.{pdf, png}
%     - Data_T_Sij.{pdf, png}
%
% DEPENDENCIES:
%   - Color_RdYlBu.m (user‑defined function for the RdYlBu colour map)
% =========================================================================

% Parameter names (LaTeX format) for axes and labels.
ParaNames = {'$\alpha_C$', '$K_C$', '$N$', '$K_Q$', '$\varphi_P$', '$K_P$', '$\varphi_I$', '$K_I$', '$\varphi_T$', '$K_T$'};

% Time point labels for subplot titles.
timeLabels = {'Day 5', 'Day 10', 'Day 15', 'Day 20', 'Day 25'};

% Names of the five cell states.
vars = {'C','R','P','I','T'};

%% DATA PROCESSING: LOAD AND CLEAN SECOND-ORDER MATRICES
% For each cell state, load the Sij cell array, set diagonal elements to
% zero (to remove self-interaction effects), and symmetrise the matrix.
for v = 1:length(vars)
    varName = vars{v};
    load(['Data/Sobol/Sij_' varName '.mat']);   % loads variable Sij_<state>
    eval(['raw = Sij_' varName ';']);           % raw is a 1×5 cell array
    
    processed = cell(1, 5);
    for k = 1:5
        Q = raw{k};                     % 10×10 matrix for time point k
        Q(eye(size(Q,1)) == 1) = 0;     % set diagonal to zero
        Q = tril(Q) + tril(Q, -1)';     % symmetrise: Q(i,j) = Q(j,i)
        Q(eye(size(Q,1)) == 1) = 0;     % ensure diagonal remains zero
        processed{k} = Q;
    end
    eval([varName ' = processed;']);    % create workspace variable (C, R, P, I, T)
end
% After this loop, the workspace contains five 1×5 cell arrays: C, R, P, I, T.

% Common plotting parameters.
FontSize = 9;

%% FIGURE 1: SECOND-ORDER INDICES FOR TUMOUR CELLS (C)
figure('Position', [100 100 500 700]);   % [left, bottom, width, height] in pixels
for i = 1:5
    subplot(3, 2, i);
    data = C{i};                        % 10×10 matrix for day i
    imagesc(data);
    colormap(Color_RdYlBu(256));        % diverging blue–red–yellow colour map
    colorbar; clim([0, 1]);             % fixed scale [0,1]
    axis square;
    title(timeLabels{i});
    xlabel('Parameters'); ylabel('Parameters');
    set(gca, 'XTick', 1:10, 'YTick', 1:10);
    set(gca, 'XTickLabel', ParaNames, 'YTickLabel', ParaNames);
    set(gca, 'XTickLabelRotation', 45);
    set(gca, 'FontSize', FontSize);
    set(gca, 'TickLabelInterpreter', 'latex');
end
% Save figure.
set(gcf, 'Renderer', 'painters');
print('Figure/Data_C_Sij','-dpdf','-r600');
print('Figure/Data_C_Sij','-dpng','-r600');

%% FIGURE 2: SECOND-ORDER INDICES FOR TUMOUR-REACTIVE T CELLS (R)
figure('Position', [100 100 500 700]);
for i = 1:5
    subplot(3, 2, i);
    data = R{i};
    imagesc(data);
    colormap(Color_RdYlBu(256)); colorbar; clim([0, 1]);
    axis square;
    title(timeLabels{i}); xlabel('Parameters'); ylabel('Parameters');
    set(gca, 'XTick', 1:10, 'YTick', 1:10);
    set(gca, 'XTickLabel', ParaNames, 'YTickLabel', ParaNames);
    set(gca, 'XTickLabelRotation', 45);
    set(gca, 'FontSize', FontSize);
    set(gca, 'TickLabelInterpreter', 'latex');
end
set(gcf, 'Renderer', 'painters');
print('Figure/Data_R_Sij','-dpdf','-r600');
print('Figure/Data_R_Sij','-dpng','-r600');

%% FIGURE 3: SECOND-ORDER INDICES FOR PROGENITOR T CELLS (P)
figure('Position', [100 100 500 700]);
for i = 1:5
    subplot(3, 2, i);
    data = P{i};
    imagesc(data);
    colormap(Color_RdYlBu(256)); colorbar; clim([0, 1]);
    axis square;
    title(timeLabels{i}); xlabel('Parameters'); ylabel('Parameters');
    set(gca, 'XTick', 1:10, 'YTick', 1:10);
    set(gca, 'XTickLabel', ParaNames, 'YTickLabel', ParaNames);
    set(gca, 'XTickLabelRotation', 45);
    set(gca, 'FontSize', FontSize);
    set(gca, 'TickLabelInterpreter', 'latex');
end
set(gcf, 'Renderer', 'painters');
print('Figure/Data_P_Sij','-dpdf','-r600');
print('Figure/Data_P_Sij','-dpng','-r600');

%% FIGURE 4: SECOND-ORDER INDICES FOR INTERMEDIATE T CELLS (I)
figure('Position', [100 100 500 700]);
for i = 1:5
    subplot(3, 2, i);
    data = I{i};
    imagesc(data);
    colormap(Color_RdYlBu(256)); colorbar; clim([0, 1]);
    axis square;
    title(timeLabels{i}); xlabel('Parameters'); ylabel('Parameters');
    set(gca, 'XTick', 1:10, 'YTick', 1:10);
    set(gca, 'XTickLabel', ParaNames, 'YTickLabel', ParaNames);
    set(gca, 'XTickLabelRotation', 45);
    set(gca, 'FontSize', FontSize);
    set(gca, 'TickLabelInterpreter', 'latex');
end
set(gcf, 'Renderer', 'painters');
print('Figure/Data_I_Sij','-dpdf','-r600');
print('Figure/Data_I_Sij','-dpng','-r600');

%% FIGURE 5: SECOND-ORDER INDICES FOR TERMINAL T CELLS (T)
figure('Position', [100 100 500 700]);
for i = 1:5
    subplot(3, 2, i);
    data = T{i};
    imagesc(data);
    colormap(Color_RdYlBu(256)); colorbar; clim([0, 1]);
    axis square;
    title(timeLabels{i}); xlabel('Parameters'); ylabel('Parameters');
    set(gca, 'XTick', 1:10, 'YTick', 1:10);
    set(gca, 'XTickLabel', ParaNames, 'YTickLabel', ParaNames);
    set(gca, 'XTickLabelRotation', 45);
    set(gca, 'FontSize', FontSize);
    set(gca, 'TickLabelInterpreter', 'latex');
end
set(gcf, 'Renderer', 'painters');
print('Figure/Data_T_Sij','-dpdf','-r600');
print('Figure/Data_T_Sij','-dpng','-r600');
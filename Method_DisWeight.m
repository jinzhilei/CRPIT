function [x, y] = Method_DisWeight(data, weights, nPoints)
% Weighted kernel density estimation.
%   Inputs:
%       data    - Vector of parameter values.
%       weights - Vector of sample weights.
%       nPoints - Number of points in the evaluation grid.
%   Outputs:
%       x - Grid of parameter values.
%       y - Corresponding weighted density values.

    % Ensure both inputs are row vectors.
    data = data(:)';
    weights = weights(:)';

    % Normalize weights so that they sum to 1.
    weights = weights / sum(weights);

    % Weighted kernel density estimation.
    [y, x] = ksdensity(data, 'Weights', weights, 'NumPoints', nPoints);
    y = y(:)';
end
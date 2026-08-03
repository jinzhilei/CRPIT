function [x, y] = Method_DisWeight(data, weights, nPoints)
% METHOD_DISWEIGHT  Weighted kernel density estimation.
%   This function computes a weighted kernel density estimate of a 1D
%   data sample using the built-in MATLAB function ksdensity, with
%   user-supplied weights. It is particularly useful for representing
%   the posterior distribution of parameters from ABC-SMC or other
%   weighted particle methods.
%
%   The function ensures the input vectors are row vectors, normalises the
%   weights to sum to 1, and calls ksdensity with the 'Weights' option.
%   The number of evaluation points can be specified (default is 100 in
%   ksdensity, but here we allow it to be passed as input).
%
%   Inputs:
%       data    - (1 x N) or (N x 1) vector of parameter values
%       weights - (1 x N) or (N x 1) vector of corresponding weights
%                 (these need not be normalised; the function will do so)
%       nPoints - number of points at which to evaluate the density
%                 (positive integer, passed to ksdensity as 'NumPoints')
%
%   Outputs:
%       x       - (1 x nPoints) row vector of the evaluation grid points
%       y       - (1 x nPoints) row vector of estimated density values
%                 (the area under the curve sums to 1 if kernel bandwidth
%                  is appropriate)
%
%   See also: ksdensity, Method_ABCSMC

    % Ensure both input vectors are row vectors.
    data = data(:)';
    weights = weights(:)';

    % Normalise the weights so they sum to 1 (required for density
    % estimation with weights in ksdensity).
    weights = weights / sum(weights);

    % Perform weighted kernel density estimation.
    % ksdensity uses a normal kernel by default, and the bandwidth is
    % selected automatically based on the data and weights.
    [y, x] = ksdensity(data, 'Weights', weights, 'NumPoints', nPoints);

    % Convert output to row vector for consistency.
    y = y(:)';

end
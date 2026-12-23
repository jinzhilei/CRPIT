function R2 = Method_R2(observed, simulated)
%METHOD_R2 Compute the coefficient of determination (R^2).
%
%   R2 = METHOD_R2(OBSERVED, SIMULATED) returns the coefficient of
%   determination between the observed data and the model-simulated
%   values, defined as:
%
%       R2 = 1 - RSS / TSS
%
%   where RSS is the residual sum of squares and TSS is the total
%   sum of squares.
%
%   Inputs:
%       observed   - Vector of observed (reference) values.
%       simulated  - Vector of simulated (model) values.
%
%   Output:
%       R2         - Coefficient of determination (scalar).
%                    R2 = 1 indicates a perfect fit; R2 = 0 indicates
%                    the model performs no better than predicting the
%                    mean of the observed data.
%
%   Notes:
%       - OBSERVED and SIMULATED must have the same length.
%       - This is a standard goodness-of-fit measure for nonlinear
%         regression and model calibration.
%
%   Example:
%       R2 = Method_R2(observed, simulated);

    % Residual sum of squares: total squared error between
    % observed and simulated values.
    RSS = sum((observed - simulated).^2);

    % Total sum of squares: total squared deviation of observed
    % values from their mean.
    TSS = sum((observed - mean(observed)).^2);

    % Coefficient of determination.
    R2 = 1 - (RSS / TSS);

end
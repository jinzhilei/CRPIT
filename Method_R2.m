function R2 = Method_R2(observed, simulated)
% METHOD_R2  Computes the coefficient of determination (R-squared).
%   This function calculates the R² value between observed (experimental)
%   data and simulated (model-predicted) data. R² measures the proportion
%   of variance in the observed data that is explained by the model.
%
%   The formula used is:
%       R² = 1 - (RSS / TSS)
%   where:
%       RSS = sum((observed - simulated).^2)   (residual sum of squares)
%       TSS = sum((observed - mean(observed)).^2) (total sum of squares)
%
%   R² ranges from -inf to 1. A value of 1 indicates a perfect fit,
%   0 indicates that the model explains no more variance than the mean,
%   and negative values indicate that the model performs worse than
%   simply using the mean of the observed data.
%
%   Inputs:
%       observed  - vector of experimental/true values (N x 1 or 1 x N)
%       simulated - vector of model-predicted values (same size as observed)
%
%   Output:
%       R2        - scalar coefficient of determination
%
%   Note: No pre-processing (e.g., removal of NaN or Inf) is performed;
%         the user should ensure both inputs are finite and of equal length.
%
%   See also: corrcoef, fitlm

    % Compute residual sum of squares (differences between observed and simulated).
    RSS = sum((observed - simulated).^2);

    % Compute total sum of squares (variance of observed data around its mean).
    TSS = sum((observed - mean(observed)).^2);

    % Calculate R-squared.
    R2 = 1 - (RSS / TSS);

end
function cmap = Color_PiYG(n)
% COLOR_PIYG Generate a pink-white-green diverging colormap (PiYG-like).
%   cmap = COLOR_PIYG(n) returns an n-by-3 RGB colormap. Default n = 256.

    if nargin < 1
        n = 256;                     % default number of colors
    end

    % Normalized positions of the 7 anchor points (0 to 1)
    pos = [0; 0.2; 0.4; 0.5; 0.6; 0.8; 1.0];

    % RGB colors at the anchor points (pink -> white -> green)
    rgb = [0.8705882, 0.4666667, 0.6823529;   % light pink
           0.9450980, 0.7137255, 0.8549020;   % pale pink
           0.9921569, 0.8784314, 0.9372549;   % very pale pink
           0.9686275, 0.9686275, 0.9686275;   % white (center)
           0.9019608, 0.9607843, 0.8156863;   % very pale green
           0.7215686, 0.8823529, 0.5254902;   % light green
           0.4980392, 0.7372549, 0.2549020];  % green

    % Generate n equally spaced query points and interpolate
    xi = linspace(0, 1, n)';
    cmap = interp1(pos, rgb, xi, 'pchip');
end
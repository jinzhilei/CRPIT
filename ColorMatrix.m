function Color = ColorMatrix()
%COLORMATRIX  Colour palette for the Sobol' sensitivity bar charts.
%   COLOR = COLORMATRIX() returns a 1-by-14 cell array. Each cell holds a
%   1-by-3 RGB triple (values in [0,1]) used as the FaceColor of one bar.
%
%   The ten colours actually selected by Figure_SobolBarChart_{C,R,P,I,T}.m
%   are at indices 1, 3, 4, 6, 7, 9, 10, 11, 13, 14, in the parameter order
%       alpha_c, K_c, N, K_t, phi_p, K_P, phi_i, K_I, phi_t, K_T
%   They are the same palette defined inline in Figure_SobolFirst.m and
%   Figure_SobolTotal.m, so every Sobol' figure uses one consistent colour
%   for each parameter.
%
%   The remaining positions (2, 5, 8, 12) are midpoints between neighbouring
%   palette colours. They are not referenced by the current scripts but are
%   filled so that the cell array is complete and indexing is safe.
%
%   Usage in the figure scripts:
%       Color = ColorMatrix();
%       Colors_params = [cell2mat(Color(1,1)); cell2mat(Color(1,3)); ...];
%       bar(x, y, 'FaceColor', Colors_params(p,:));
%
%   See also: Figure_SobolBarChart_C, Figure_SobolFirst, Figure_SobolTotal.

    Color = cell(1, 14);

    % 1   alpha_c   #EE2C2C
    Color{1,1}  = [238  44  44] / 255;
    % 2   midpoint of 1 and 3  (unused by current scripts)
    Color{1,2}  = [247  57  22] / 255;
    % 3   K_c       #FF4500
    Color{1,3}  = [255  69   0] / 255;
    % 4   N         #EE7621
    Color{1,4}  = [238 118  33] / 255;
    % 5   midpoint of 4 and 6  (unused by current scripts)
    Color{1,5}  = [247 142  17] / 255;
    % 6   K_t       #FFA500
    Color{1,6}  = [255 165   0] / 255;
    % 7   phi_p     #32CD32
    Color{1,7}  = [ 50 205  50] / 255;
    % 8   midpoint of 7 and 9  (unused by current scripts)
    Color{1,8}  = [ 25 198 153] / 255;
    % 9   K_P       #00BFFF
    Color{1,9}  = [  0 191 255] / 255;
    % 10  phi_i     #1E90FF
    Color{1,10} = [ 30 144 255] / 255;
    % 11  K_I       #0000CD
    Color{1,11} = [  0   0 205] / 255;
    % 12  midpoint of 11 and 13  (unused by current scripts)
    Color{1,12} = [ 69  22 216] / 255;
    % 13  phi_t     #8A2BE2
    Color{1,13} = [138  43 226] / 255;
    % 14  K_T       #C71585
    Color{1,14} = [199  21 133] / 255;

end

%% SHMODE2SHLMCS - Restores degree, order, cosine and sine columns from signed modes.
%
% Syntax
%   coeffShlmcs = ulmo.sh.shmode2shlmcs(coeffShmode)
%   coeffShlmcs = ulmo.sh.shmode2shlmcs(coeffShmode, DimensionOrder = "timelast")
%
% Input arguments
%   coeffShmode - Complete real spherical harmonic expansion from degree zero.
%       Orders run from -l through l within each degree.
%       Size: ((Lmax + 1)^2, nTimes).
%   DimensionOrder (name-value) - Position of time in coeffShlmcs, "timefirst" or "timelast".
%       Default order: "timefirst".
%
% Output arguments
%   coeffShlmcs - Degree-major rows [l, m, C, S].
%       Size: (nTimes, nRows, 4) or (nRows, 4, nTimes).
%       Zonal sine entries are zero except for entirely missing epochs,
%       which retain their labels and have NaN in both coefficient columns.
%
% See also
%   ulmo.sh.shlmcs2shmode
%
% Created by
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

function coeffShlmcs = shmode2shlmcs(coeffShmode, options)

arguments (Input)
    coeffShmode (:, :) {mustBeFloat, mustBeReal}
    options.DimensionOrder (1, 1) string ...
        {mustBeMember(options.DimensionOrder, ["timefirst", "timelast"])} = "timefirst"
end

[nModes, nTimes] = size(coeffShmode);
Lmax = sqrt(nModes) - 1;
assert(Lmax >= 0 && Lmax == fix(Lmax), 'ULMO:shmode2shlmcs:InvalidSize', ...
    'Supply a positive square number of modes.');

% The template supplies the labels and zeros for the omitted zonal sines.
[~, ~, zonal, template, ~, ~, ~, ~, ~, mapping] = addmon(Lmax);
nRows = size(template, 1);
columns = repmat(cast(template(:), 'like', coeffShmode), 1, nTimes);
if nTimes > 0
    columns(2 * nRows + mapping, :) = coeffShmode;
    columns(3 * nRows + zonal, all(isnan(coeffShmode), 1)) = NaN;
end
coeffShlmcs = reshape(columns, nRows, 4, nTimes);
if options.DimensionOrder == "timefirst"
    coeffShlmcs = permute(coeffShlmcs, [3, 1, 2]);
end
end

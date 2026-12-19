%% SHLMCS2SHMODE - Arranges real spherical harmonic coefficients in signed order.
%
% Syntax
%   coeffShmode = ulmo.sh.shlmcs2shmode(coeffShlmcs)
%   coeffShmode = ulmo.sh.shlmcs2shmode(coeffShlmcs, DimensionOrder = "timelast")
%
% Input arguments
%   coeffShlmcs - Complete degree-major rows [l, m, C, S] from degree zero.
%       Size: (nTimes, nRows, 4) or (nRows, 4, nTimes).
%       A single epoch can also be supplied as (nRows, 4).
%   DimensionOrder (name-value) - Position of time in coeffShlmcs, "timefirst" or "timelast".
%       Default order: "timefirst".
%
% Output arguments
%   coeffShmode - One column per epoch, with orders -l through l per degree.
%       Negative orders select C, positive orders select S and zero selects C.
%       Zonal sine entries are omitted.
%       Size: ((Lmax + 1)^2, nTimes).
%
% See also
%   ulmo.sh.shmode2shlmcs
%
% Created by
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

function coeffShmode = shlmcs2shmode(coeffShlmcs, options)

arguments (Input)
    coeffShlmcs (:, :, :) {mustBeFloat, mustBeReal}
    options.DimensionOrder (1, 1) string ...
        {mustBeMember(options.DimensionOrder, ["timefirst", "timelast"])} = "timefirst"
end

if options.DimensionOrder == "timefirst" && ~ismatrix(coeffShlmcs)
    coeffShlmcs = permute(coeffShlmcs, [2, 3, 1]);
end
[nRows, nColumns, nTimes] = size(coeffShlmcs);
Lmax = (sqrt(8 * nRows + 1) - 3) / 2;
assert(nColumns == 4 && Lmax >= 0 && Lmax == fix(Lmax), ...
    'ULMO:shlmcs2shmode:InvalidSize', ...
    'Supply four columns and a complete triangle of harmonic rows.');

% The mapping indexes the stacked cosine and sine columns for one epoch.
[~, ~, ~, template, ~, ~, ~, ~, ~, mapping] = addmon(Lmax);
assert(all(coeffShlmcs(:, 1:2, :) == template(:, 1:2), 'all'), ...
    'ULMO:shlmcs2shmode:InvalidLabels', 'Use degree-major labels from degree zero for every epoch.');
columns = reshape(coeffShlmcs, 4 * nRows, nTimes);
coeffShmode = columns(2 * nRows + mapping, :);
end

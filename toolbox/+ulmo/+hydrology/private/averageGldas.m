%% AVERAGEGLDAS - Averages monthly GLDAS grids over observation windows.
% Each monthly mean is constant from the start of the month up to the
% start of the next month. Every window must have complete coverage.
%
% Syntax
%   [gldas, times] = averageGldas(inGldas, inTimeBounds, timeBounds)
%
% Input arguments
%   inGldas - Monthly surface load.
%       Size: (nLon, nLat, nMonths).
%       Unit: kg/m^2.
%   inTimeBounds - Monthly starts and exclusive ends in chronological order.
%       Size: (nMonths, 2).
%   timeBounds - Start and exclusive end of each averaging window.
%       Size: (nTimes, 2).
%
% Output arguments
%   gldas - Surface load weighted by the duration of each monthly overlap.
%       Size: (nLon, nLat, nTimes).
%       Unit: kg/m^2.
%   times - Midpoints of the averaging windows.
%       Size: (nTimes, 1).
%
% See also
%   processGldasTime, readGldas

function [gldas, times] = averageGldas(inGldas, inTimeBounds, timeBounds)

arguments (Input)
    inGldas (:, :, :) double
    inTimeBounds (:, 2) datetime
    timeBounds (:, 2) datetime
end

arguments (Output)
    gldas (:, :, :) double
    times (:, 1) datetime
end

lengths = seconds(timeBounds(:, 2) - timeBounds(:, 1));
assert(all(isfinite(lengths) & lengths > 0), 'ULMO:averageGldas:InvalidWindows', ...
    'Each averaging window must have finite bounds and positive duration.');

% Rows are output windows and columns are input months.
starts = max(timeBounds(:, 1), inTimeBounds(:, 1).');
ends = min(timeBounds(:, 2), inTimeBounds(:, 2).');
overlap = max(0, seconds(ends - starts));
months = inTimeBounds(any(overlap > 0, 1), :);
assert(all(months(2:end, 1) >= months(1:end-1, 2)), 'ULMO:averageGldas:DuplicateMonth', ...
    'Contributing GLDAS months must not overlap.');
assert(all(abs(sum(overlap, 2) - lengths) < 1e-6 & any(overlap > 0, 2)), ...
    'ULMO:averageGldas:Coverage', 'GLDAS does not cover every averaging window.');

times = mean(timeBounds, 2);
weights = overlap ./ lengths;
gldas = zeros(size(inGldas, 1), size(inGldas, 2), numel(times));
for iTime = 1:numel(times)
    % Exclude zero weights so missing cells in other months have no effect.
    used = weights(iTime, :) > 0;
    w = reshape(weights(iTime, used), 1, 1, []);
    gldas(:, :, iTime) = sum(inGldas(:, :, used) .* w, 3);
end
end

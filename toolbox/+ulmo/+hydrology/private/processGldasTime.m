%% PROCESSGLDASTIME - Processes the full GLDAS time series.
% A window with incomplete monthly coverage keeps its midpoint and has an all-NaN grid.
% The public reader applies output time limits after processing the full record.
%
% Syntax
%   [gldas, times, timeBound] = processGldasTime(inGldas, inTimes, inTimeBounds)
%   [gldas, times, timeBound] = processGldasTime(__, "Name", value)
%
% Input arguments
%   inGldas - Monthly surface load.
%       Size: (nLon, nLat, nMonths).
%       Unit: kg/m^2.
%   inTimes - Monthly midpoints in chronological order.
%       Size: (nMonths, 1).
%   inTimeBounds - Start and exclusive end of each input month.
%       Size: (nMonths, 2).
%   TimeStep (name-value) - "GRACE" for CSR RL06 degree-60 epochs, [] or
%       "midmonth" for native months, or a positive number of days or duration.
%       Default schedule: "GRACE".
%   Interpolation (name-value) - "linear" or "mean" for fixed time steps.
%       GRACE and fixed-step means use the duration of each monthly overlap.
%       The first fixed-step averaging window starts at the first monthly midpoint.
%       Default method: "linear".
%
% Output arguments
%   gldas - Surface load at the output times.
%       Size: (nLon, nLat, nTimes).
%       Unit: kg/m^2.
%   times - Native midpoints, interpolation times or averaging window midpoints.
%       Size: (nTimes, 1).
%   timeBound - Start and exclusive end of each mean, including incomplete windows.
%       Size: (nTimes, 2) for means or (0, 2) for linearly interpolated samples.
%
% See also
%   normalisetimeconfig, graceepochs, ulmo.time.buildEpochBounds, interptemporal
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function [gldas, times, timeBound] = processGldasTime(inGldas, inTimes, inTimeBounds, options)

arguments (Input)
    inGldas (:, :, :) double
    inTimes (:, 1) datetime
    inTimeBounds (:, 2) datetime
    options.TimeStep {mustBeTimeStep} = "GRACE"
    options.Interpolation (1, 1) string {mustBeMember(options.Interpolation, ["linear", "mean"])} = "linear"
end

arguments (Output)
    gldas (:, :, :) double
    times (:, 1) datetime
    timeBound (:, 2) datetime
end

[timeStep, method, useMean] = normalisetimeconfig(options.TimeStep, options.Interpolation);

if isempty(timeStep) || strcmpi(timeStep, 'midmonth')
    % Noah already supplies monthly means. Preserve gaps in the record.
    times = inTimes;
    timeBound = inTimeBounds;
    gldas = inGldas;
elseif useMean
    if isduration(timeStep)
        timeBound = ulmo.time.buildEpochBounds(inTimes, timeStep, []);
    else
        % Passing GLDAS limits to graceepochs can extend the mission record.
        timeBound = graceepochs({'CSR', 'RL06', 60});
    end
    [gldas, times] = averageGldas(inGldas, inTimeBounds, timeBound);
else
    timeBound = NaT(0, 2);
    [gldas, times] = interptemporal(inTimes, inGldas, timeStep, method, BeQuiet = true);
    times = times(:);
end
end

%% Subfunctions
function [gldas, times] = averageGldas(inGldas, inTimeBounds, timeBounds)
lengths = seconds(timeBounds(:, 2) - timeBounds(:, 1));
assert(all(isfinite(lengths) & lengths > 0), 'ULMO:averageGldas:InvalidWindows', ...
    'Each averaging window must have finite bounds and positive duration.');

% Rows are output windows and columns are input months.
inBoundStarts = max(timeBounds(:, 1), inTimeBounds(:, 1).');
inBoundEnds = min(timeBounds(:, 2), inTimeBounds(:, 2).');
overlap = max(0, seconds(inBoundEnds - inBoundStarts));
months = inTimeBounds(any(overlap > 0, 1), :);
assert(all(months(2:end, 1) >= months(1:end-1, 2)), ...
    'ULMO:averageGldas:DuplicateMonth', ...
    'Contributing GLDAS months must not overlap.');
isCovered = abs(sum(overlap, 2) - lengths) < 1e-6 & any(overlap > 0, 2);

times = mean(timeBounds, 2);
weights = sparse(overlap ./ lengths);
gldas = reshape(inGldas, [], size(inGldas, 3)) * weights.';
gldas(:, ~isCovered) = NaN;
gldas = reshape(gldas, size(inGldas, 1), size(inGldas, 2), []);
end

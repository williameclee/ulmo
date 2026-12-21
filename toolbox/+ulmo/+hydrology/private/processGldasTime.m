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
%   normalisetimeconfig, ulmo.grace.graceepochs, ulmo.time.buildEpochBounds, ulmo.time.averageTemporal, interptemporal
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
        % Passing GLDAS limits to ulmo.grace.graceepochs can extend the mission record.
        timeBound = ulmo.grace.graceepochs({'CSR', 'RL06', 60});
    end
    [gldas, times] = ulmo.time.averageTemporal(inTimeBounds, inGldas, timeBound);
else
    timeBound = NaT(0, 2);
    [gldas, times] = interptemporal(inTimes, inGldas, timeStep, method, BeQuiet = true);
    times = times(:);
end
end

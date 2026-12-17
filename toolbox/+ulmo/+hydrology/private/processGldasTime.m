%% PROCESSGLDASTIME - Processes the full GLDAS time series.
% Apply output time limits in formatOutput after reading or saving the cache.
%
% Syntax
%   [gldas, times] = processGldasTime(inGldas, inTimes, inTimeBounds)
%   [gldas, times] = processGldasTime(__, "Name", value)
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
%
% See also
%   readGldas, averageGldas, formatOutput, normalisetimeconfig, graceepochs,
%   temporalmeanepochs, interptemporal

function [gldas, times] = processGldasTime(inGldas, inTimes, inTimeBounds, options)

arguments (Input)
    inGldas (:, :, :) double
    inTimes (:, 1) datetime
    inTimeBounds (:, 2) datetime
    options.TimeStep = "GRACE"
    options.Interpolation (1, 1) string {mustBeMember(options.Interpolation, ["linear", "mean"])} = "linear"
end

arguments (Output)
    gldas (:, :, :) double
    times (:, 1) datetime
end

[timeStep, method, useMean] = normalisetimeconfig(options.TimeStep, options.Interpolation);

if isempty(timeStep) || strcmpi(timeStep, 'midmonth')
    % Noah already supplies monthly means. Preserve gaps in the record.
    times = inTimes;
    gldas = inGldas;
elseif useMean
    if isduration(timeStep)
        timeBounds = temporalmeanepochs(inTimes, timeStep, []);
    else
        % Passing GLDAS limits to graceepochs can extend the mission record.
        timeBounds = graceepochs({'CSR', 'RL06', 60});
    end
    [gldas, times] = averageGldas(inGldas, inTimeBounds, timeBounds);
else
    [gldas, times] = interptemporal(inTimes, inGldas, timeStep, method, BeQuiet = true);
    times = times(:);
end
end

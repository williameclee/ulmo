%% PROCESSGLDASTIME - Processes the full GLDAS time series.
% Returns the native or interpolated grids, or the windows for averaging.
% Apply output time limits in formatOutput after reading or saving the cache.
%
% Syntax
%   [times, timeBounds, gldas] = processGldasTime(inTimes, inGldas)
%   [times, timeBounds, gldas] = processGldasTime(__, "Name", value)
%
% Input arguments
%   inTimes - Monthly midpoints in chronological order.
%       Size: (nMonths, 1).
%   inGldas - Monthly surface load.
%       Size: (nLon, nLat, nMonths).
%       Unit: kg/m^2.
%   TimeStep (name-value) - "GRACE" for CSR RL06 degree-60 epochs, [] or
%       "midmonth" for native months, or a positive number of days or duration.
%       Default schedule: "GRACE".
%   Interpolation (name-value) - "linear" or "mean" for fixed time steps.
%       Default method: "linear".
%
% Output arguments
%   times - Midpoints of the output epochs.
%       Size: (nTimes, 1).
%   timeBounds - GRACE or fixed-step averaging windows. Empty for native
%       and linearly interpolated grids.
%       Size: (nTimes, 2) for means.
%   gldas - Native or linearly interpolated surface load. Empty for means.
%       Size: (nLon, nLat, nTimes) for native and interpolated grids.
%       Unit: kg/m^2.
%
% See also
%   readGldas, formatOutput, normalisetimeconfig, graceepochs, temporalmeanepochs, interptemporal

function [times, timeBounds, gldas] = processGldasTime(inTimes, inGldas, options)

arguments (Input)
    inTimes (:, 1) datetime
    inGldas (:, :, :) double
    options.TimeStep = "GRACE"
    options.Interpolation (1, 1) string {mustBeMember(options.Interpolation, ["linear", "mean"])} = "linear"
end

arguments (Output)
    times (:, 1) datetime
    timeBounds (:, 2) datetime
    gldas (:, :, :) double
end

[timeStep, method, useMean] = normalisetimeconfig(options.TimeStep, options.Interpolation);

timeBounds = NaT(0, 2);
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
    times = mean(timeBounds, 2);
    gldas = inGldas(:, :, []);
else
    [gldas, times] = interptemporal(inTimes, inGldas, timeStep, method, BeQuiet = true);
    times = times(:);
end
end

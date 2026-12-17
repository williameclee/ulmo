%% SELECTGLDASDATES - Selects GLDAS dates and interpolates monthly grids.
% For means, returns the full averaging windows for the selected midpoints.
%
% Syntax
%   [dates, epochs, grids] = selectGldasDates(times, gldas, timelim)
%   [dates, epochs, grids] = selectGldasDates(__, "Name", value)
%
% Input arguments
%   times - Monthly midpoints in chronological order.
%       Size: (nMonths, 1).
%   gldas - Monthly surface load.
%       Size: (nLon, nLat, nMonths).
%       Unit: kg/m^2.
%   timelim (optional) - Inclusive limits on output dates as datetime or datenum.
%       Default range: [] (full schedule).
%   TimeStep (name-value) - "GRACE" for CSR RL06 degree-60 epochs, [] or
%       "midmonth" for native months, or a positive number of days or duration.
%       Default schedule: "GRACE".
%   Interpolation (name-value) - "linear" or "mean" for fixed time steps.
%       Default method: "linear".
%
% Output arguments
%   dates - Output dates as a datetime column vector.
%   epochs - Full GRACE or fixed-step averaging windows. Empty for native
%       and linearly interpolated grids.
%       Size: (nEpochs, 2).
%   grids - Native or linearly interpolated surface load. Empty for means.
%       Size: (nLon, nLat, nDates) for native and interpolated grids.
%       Unit: kg/m^2.
%
% See also
%   readGldas, normalisetimeconfig, graceepochs, temporalmeanepochs, interptemporal

function [dates, epochs, grids] = selectGldasDates(times, gldas, timelim, options)

arguments (Input)
    times (:, 1) datetime
    gldas (:, :, :) double
    timelim {mustBeTimeRange} = []
    options.TimeStep = "GRACE"
    options.Interpolation (1, 1) string {mustBeMember(options.Interpolation, ["linear", "mean"])} = "linear"
end

arguments (Output)
    dates (:, 1) datetime
    epochs (:, 2) datetime
    grids (:, :, :) double
end

[timeStep, method, useMean] = normalisetimeconfig(options.TimeStep, options.Interpolation);
if ~isempty(timelim) && isnumeric(timelim)
    timelim = datetime(timelim, 'ConvertFrom', 'datenum');
end

epochs = NaT(0, 2);
grids = gldas(:, :, []);
if isempty(timeStep) || strcmpi(timeStep, 'midmonth')
    % Noah already supplies monthly means. Preserve gaps in the record.
    keep = inTimeRange(times, timelim);
    dates = times(keep);
    grids = gldas(:, :, keep);
elseif ~useMean
    [grids, dates] = interptemporal(times, gldas, timeStep, method, ...
        TimeRange = timelim, BeQuiet = true);
    dates = dates(:);
elseif isduration(timeStep)
    epochs = temporalmeanepochs(times, timeStep, timelim);
    dates = mean(epochs, 2);
else
    % Passing GLDAS limits to graceepochs can extend the mission record.
    epochs = graceepochs({'CSR', 'RL06', 60});
    dates = mean(epochs, 2);
    keep = inTimeRange(dates, timelim);
    dates = dates(keep);
    epochs = epochs(keep, :);
end
end

function keep = inTimeRange(dates, timelim)
if isempty(timelim)
    keep = true(size(dates));
else
    keep = dates >= timelim(1) & dates <= timelim(2);
end
end

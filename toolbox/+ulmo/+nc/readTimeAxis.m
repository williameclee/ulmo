%% READTIMEAXIS - Reads timestamps and epoch bounds from a netCDF file.
%
% Syntax
%   time = ulmo.nc.readTimeAxis(path)
%   [time, timeBound] = ulmo.nc.readTimeAxis(path)
%
% Input arguments
%   path - Path to netCDF file.
%
% Output arguments
%   time - Timestamps.
%       Size: (nTimes, 1).
%   timeBound - Start and exclusive end of each epoch.
%       Size: (nTimes, 2), or (0, 2).
%
% See also
%   ulmo.nc.writeTimeAxis, ulmo.nc.readTimeBound
%
% Created by
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

function [time, timeBound] = readTimeAxis(path)

arguments (Input)
    path (1, 1) string {mustBeFile}
end

arguments (Output)
    time (:, 1) datetime
    timeBound (:, 2) datetime
end

offsets = ncread(path, 'time');
units = ncreadatt(path, 'time', 'units');
origin = "seconds since 2000-01-01 00:00:00";
% Preserve the error identifier used by the compact and Slepian readers.
assert(any(strcmpi(units, [origin, origin + " UTC"])), ...
    'ULMO:readshnc:InvalidTime', 'Unsupported time coordinate units.');
assert(~isempty(offsets) && all(isfinite(offsets)) && all(diff(offsets) > 0), ...
    'ULMO:readshnc:InvalidTime', 'Time must be finite, sorted and unique.');
time = datetime(2000, 1, 1) + seconds(offsets(:));

% Read time bound only when requested
if nargout < 2
    return
end

if ulmo.nc.hasVariables(path, "time_bounds")
    timeBound = ulmo.nc.readTimeBound(path, 1, numel(time));
else
    timeBound = NaT(0, 2);
end
end

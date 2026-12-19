%% READTIMEBOUNDS - Reads consecutive epoch bounds from a ULMO netCDF file.
%
% Syntax
%   timeBound = ulmo.nc.readTimeBounds(path, first, count)
%
% Input arguments
%   path - File with time_bounds in seconds since 2000-01-01 00:00:00 UTC.
%   first - One-based index of the first epoch.
%   count - Number of consecutive epochs to read.
%
% Output arguments
%   timeBound - Start and exclusive end of each epoch as unzoned UTC datetimes.
%       Size: (count, 2).
%
% See also
%   ulmo.nc.readTimeAxis, ulmo.nc.writeTimeAxis
%
% Created by
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

function timeBound = readTimeBounds(path, first, count)

arguments (Input)
    path (1, 1) string {mustBeFile}
    first (1, 1) double {mustBeInteger, mustBePositive}
    count (1, 1) double {mustBeInteger, mustBePositive}
end

arguments (Output)
    timeBound (:, 2) datetime
end

offsets = ncread(path, 'time_bounds', [1, first], [2, count]);
timeBound = datetime(2000, 1, 1) + seconds(offsets.');
end

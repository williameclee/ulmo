%% WRITETIMEAXIS - Writes netCDF timestamps and optional epoch bounds.
%
% Syntax
%   ulmo.nc.writeTimeAxis(path, time)
%   ulmo.nc.writeTimeAxis(path, time, timeBound)
%
% Input arguments
%   path - Path to a new or existing netCDF-4 file.
%   time - Sample times or epoch midpoints.
%   timeBound (optional) - Start and exclusive end of each epoch.
%       Size: (nTimes, 2).
%       Default bounds: none.
%
% Output file content
%   time - Time stamp.
%       Unit: Seconds since 2000-01-01 00:00:00 UTC in the proleptic Gregorian calendar.
%   time_bounds - Epoch bounds in the same units, omitted for samples.
%       Size: (time, bnds) in netCDF, (2, nTimes) in MATLAB.
%
% See also
%   ulmo.nc.writeCoordinate
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function writeTimeAxis(path, time, timeBound)

arguments (Input)
    path (1, 1) string
    time (:, 1) datetime {mustBeNonempty}
    timeBound datetime = NaT(0, 2)
end

if ~isempty(timeBound) && ~isequal(size(timeBound), [numel(time), 2])
    error('ULMO:writeTimeAxis:InvalidBounds', 'Supply one pair of bounds per timestamp.');
end

origin = datetime(2000, 1, 1, 'TimeZone', 'UTC');
time.TimeZone = 'UTC';
ulmo.nc.writeCoordinate(path, 'time', seconds(time - origin), 'time', ...
    'seconds since 2000-01-01 00:00:00', StandardName = 'time');
ncwriteatt(path, 'time', 'calendar', 'proleptic_gregorian');

if ~isempty(timeBound)
    timeBound.TimeZone = 'UTC';
    nccreate(path, 'time_bounds', Dimensions = {'bnds', 2, 'time', numel(time)}, Datatype = 'double');
    ncwrite(path, 'time_bounds', seconds(timeBound - origin).');
    ncwriteatt(path, 'time_bounds', 'long_name', 'epoch bounds');
    ncwriteatt(path, 'time', 'bounds', 'time_bounds');
end
end

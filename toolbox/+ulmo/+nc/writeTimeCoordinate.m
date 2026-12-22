%% WRITETIMECOORDINATE - Writes the time coordinate variable and optional epoch bounds to netCDF.
%
% Syntax
%   ulmo.nc.writeTimeCoordinate(path, time)
%   ulmo.nc.writeTimeCoordinate(path, time, timeBound)
%
% Input arguments
%   path - Path to a new or existing netCDF-4 file.
%   time - Sample times or epoch midpoints.
%   timeBound (optional) - Start and exclusive end of each epoch.
%       Size: (nTimes, 2).
%       Default bounds: none.
%
% Output file content
%   time - Coordinate variable containing sample times or epoch midpoints.
%       Unit: Seconds since 2000-01-01 00:00:00 UTC in the proleptic Gregorian calendar.
%   time_bounds - Epoch bounds in the same units as time. Omitted if timeBound is empty.
%       Size: (time, bnds) in netCDF, (2, nTimes) in MATLAB.
%
% See also
%   ulmo.nc.writeCoordinate, ulmo.nc.readTimeCoordinate
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function writeTimeCoordinate(path, time, timeBound)

arguments (Input)
    path (1, 1) string
    time (:, 1) datetime {mustBeNonempty}
    timeBound datetime = NaT(0, 2)
end

if ~isempty(timeBound) && ~isequal(size(timeBound), [numel(time), 2])
    error('ULMO:writeTimeCoordinate:InvalidBounds', 'Supply one pair of bounds per timestamp.');
end

origin = datetime(2000, 1, 1, 'TimeZone', 'UTC');
time.TimeZone = 'UTC';
ulmo.nc.writeCoordinate(path, 'time', seconds(time - origin), 'time', ...
    'seconds since 2000-01-01 00:00:00', StandardName = 'time');
ncwriteatt(path, 'time', 'calendar', 'proleptic_gregorian');

if ~isempty(timeBound)
    timeBound.TimeZone = 'UTC';
    ulmo.nc.writeVariable(path, 'time_bounds', seconds(timeBound - origin).', ...
        Dimensions = {'bnds', 'time'}, Attributes = {'long_name', 'epoch bounds'});
    ncwriteatt(path, 'time', 'bounds', 'time_bounds');
end
end

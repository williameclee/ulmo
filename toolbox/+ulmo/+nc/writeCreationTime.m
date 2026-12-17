%% WRITECREATIONTIME - Records the current UTC time in a netCDF file.
%
% Syntax
%   ulmo.nc.writeCreationTime(path)
%
% Input arguments
%   path - Path to a new or existing netCDF-4 file.
%
% Output file content
%   creation_time - Scalar creation time in seconds since 1970-01-01 00:00:00 UTC.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function writeCreationTime(path)

arguments (Input)
    path (1, 1) string
end

nccreate(path, 'creation_time', Datatype = 'double', Format = 'netcdf4');
ncwrite(path, 'creation_time', posixtime(datetime('now', 'TimeZone', 'UTC')));
ncwriteatt(path, 'creation_time', 'long_name', 'cache creation time');
ncwriteatt(path, 'creation_time', 'units', 'seconds since 1970-01-01 00:00:00 UTC');
end

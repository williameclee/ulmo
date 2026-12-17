%% WRITECREATIONDATE - Records the current UTC time in a netCDF file.
%
% Syntax
%   ulmo.nc.writeCreationDate(path)
%
% Input arguments
%   path - Path to a new or existing netCDF-4 file.
%
% Output file content
%   creation_date - Scalar creation time in seconds since 1970-01-01 00:00:00 UTC.

function writeCreationDate(path)

arguments (Input)
    path (1, 1) string
end

nccreate(path, 'creation_date', Datatype = 'double', Format = 'netcdf4');
ncwrite(path, 'creation_date', posixtime(datetime('now', 'TimeZone', 'UTC')));
ncwriteatt(path, 'creation_date', 'long_name', 'cache creation time');
ncwriteatt(path, 'creation_date', 'units', 'seconds since 1970-01-01 00:00:00 UTC');
end

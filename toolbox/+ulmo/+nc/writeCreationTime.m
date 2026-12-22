%% WRITECREATIONTIME - Records the current UTC time in a netCDF cache.
% Call this function when generating the data. Reusing the cache or editing
% its metadata should leave the creation time unchanged.
%
% Syntax
%   ulmo.nc.writeCreationTime(path)
%
% Input arguments
%   path - Path to a new or existing netCDF-4 file.
%
% Output file content
%   date_created - Global ISO 8601 text attribute in UTC with milliseconds.
%
% See also
%   ulmo.nc.readCreationTime
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function writeCreationTime(path)

arguments (Input)
    path (1, 1) string {mustBeNonzeroLengthText}
end

% ncwriteatt needs an existing file. Create an empty one without a variable.
if ~isfile(path)
    mode = bitor(netcdf.getConstant('NETCDF4'), netcdf.getConstant('NOCLOBBER'));
    netcdf.close(netcdf.create(path, mode));
end
creationTime = datetime('now', 'TimeZone', 'UTC', 'Format', "yyyy-MM-dd'T'HH:mm:ss.SSS'Z'");
ncwriteatt(path, '/', 'date_created', char(creationTime));
end

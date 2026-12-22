%% READCREATIONTIME - Reads the creation time of a ULMO netCDF cache.
%
% Syntax
%   creationTime = ulmo.nc.readCreationTime(path)
%
% Input arguments
%   path - Path to a ULMO netCDF cache.
%
% Input file content
%   date_created - Global ISO 8601 text attribute in UTC with milliseconds.
%       The reader raises an error if this attribute is missing or invalid.
%
% Output arguments
%   creationTime - Scalar datetime in UTC.
%
% See also
%   ulmo.nc.writeCreationTime

function creationTime = readCreationTime(path)

arguments (Input)
    path (1, 1) string {mustBeFile}
end

arguments (Output)
    creationTime (1, 1) datetime
end

value = ncreadatt(path, '/', 'date_created');
fmt = "yyyy-MM-dd'T'HH:mm:ss.SSS'Z'";
assert(isStringScalar(value) || (ischar(value) && isrow(value)), ...
    'ULMO:readCreationTime:InvalidDateCreated', 'date_created must be scalar text.');
creationTime = datetime(value, 'InputFormat', fmt, 'TimeZone', 'UTC');
% Reject NaT and timestamps outside the format written by writeCreationTime.
assert(~isnat(creationTime) && strcmp(string(creationTime, fmt), value), ...
    'ULMO:readCreationTime:InvalidDateCreated', 'Invalid date_created in %s.', path);
end

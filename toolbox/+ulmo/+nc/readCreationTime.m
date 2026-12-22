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
%   creation_time - Legacy scalar in POSIX seconds, used only if date_created
%       is absent. If both are absent, use the file system creation time.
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

info = ncinfo(path);
idx = [];
if ~isempty(info.Attributes)
    idx = find(strcmp({info.Attributes.Name}, 'date_created'), 1);
end
if ~isempty(idx)
    value = info.Attributes(idx).Value;
    fmt = "yyyy-MM-dd'T'HH:mm:ss.SSS'Z'";
    assert(isStringScalar(value) || (ischar(value) && isrow(value)), ...
        'ULMO:readCreationTime:InvalidDateCreated', 'date_created must be scalar text.');
    try
        creationTime = datetime(value, 'InputFormat', fmt, 'TimeZone', 'UTC');
    catch cause
        exception = MException('ULMO:readCreationTime:InvalidDateCreated', ...
            'Cannot parse date_created in %s.', path);
        throw(addCause(exception, cause));
    end
    % Reject values that the datetime parser normalises to a different date.
    assert(~isnat(creationTime) && strcmp(string(creationTime, fmt), value), ...
        'ULMO:readCreationTime:InvalidDateCreated', 'Invalid date_created in %s.', path);
elseif ~isempty(info.Variables) && any(strcmp({info.Variables.Name}, 'creation_time'))
    value = ncread(path, 'creation_time');
    assert(isnumeric(value) && isscalar(value) && isfinite(value), ...
        'ULMO:readCreationTime:InvalidCreationTime', 'Expected finite POSIX seconds in %s.', path);
    creationTime = datetime(value, 'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');
else
    % MATLAB dir reports the modification time. Resolve relative paths from pwd.
    file = java.io.File(pwd).toPath().resolve(char(path));
    birth = java.nio.file.Files.getAttribute(file, 'creationTime', javaArray('java.nio.file.LinkOption', 0));
    creationTime = datetime(double(birth.toMillis()) / 1000, 'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');
end
end

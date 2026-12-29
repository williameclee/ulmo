%% READTEXTATTRIBUTE - Reads a global text attribute from a netCDF file.
%
% Syntax
%   value = ulmo.nc.readTextAttribute(path, name)
%   value = ulmo.nc.readTextAttribute(fileId, name)
%   value = ulmo.nc.readTextAttribute(__, AttributeMustExist=false)
%
% Input arguments
%   path - Path to a netCDF file. The reader opens it read-only and closes it on return.
%   fileId - Identifier of an open netCDF file from netcdf.open.
%       The caller retains responsibility for closing the file.
%   name - Name of the global text attribute.
%   AttributeMustExist (name-value) - Whether to raise an error if the file
%       or global attribute is missing. A present attribute must contain text
%       in either mode. Empty text counts as present.
%       Default flag: true.
%
% Output arguments
%   value - Text as a string scalar. Returns a 0-by-0 string array for empty
%       text or, with AttributeMustExist=false, a missing file or attribute.
%
% Created by
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

function value = readTextAttribute(src, name, options)
arguments (Input)
    src
    name (1, 1) string {mustBeNonmissing, mustBeNonzeroLengthText}
    options.AttributeMustExist (1, 1) logical = true
end

value = strings(0, 0);
[fileId, closeFile] = resolveFileId(src); %#ok<ASGLU>
if isempty(fileId)
    assert(~options.AttributeMustExist, ...
        'ULMO:readTextAttribute:InvalidFileName', 'File does not exist.');
    return
end

% Find attribute
[~, ~, nAttr] = netcdf.inq(fileId);
globalId = netcdf.getConstant('NC_GLOBAL');
for iAttr = 0:nAttr - 1
    if ~strcmp(netcdf.inqAttName(fileId, globalId, iAttr), name)
        continue
    end

    attr = netcdf.getAtt(fileId, globalId, name);
    assert(ischar(attr) || isstring(attr), ...
        'ULMO:readTextAttribute:InvalidAttributeType', ...
        'Global attribute %s must contain text.', name);
    attr = string(attr);
    if strlength(attr) > 0, value = attr; end
    return
end

assert(~options.AttributeMustExist, ...
    'ULMO:readTextAttribute:InvalidAttributeName', ...
    'Cannot find non-empty global attribute %s in the file.', name);
end

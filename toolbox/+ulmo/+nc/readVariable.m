%% READVARIABLE - Reads and decodes a numeric netCDF variable or slice.
%
% Syntax
%   values = ulmo.nc.readVariable(path, name)
%   values = ulmo.nc.readVariable(path, name, start, count)
%
% Input arguments
%   path - Path to a netCDF file.
%   name - Name of the numeric variable.
%   start (optional) - One-based start indices in MATLAB dimension order.
%   count (optional) - Number of values along each dimension in the same order.
%       Use Inf to read to the end of a dimension.
%       Omit both start and count to read the whole variable.
%
% Output arguments
%   values - Decoded values in MATLAB dimension order.
%       Stored _FillValue entries become NaN before scaling by scale_factor
%       and adding add_offset.
%
% See also
%   ulmo.nc.writeVariable, ulmo.nc.createVariable

function values = readVariable(path, name, start, count)

arguments (Input)
    path (1, 1) string {mustBeFile}
    name (1, 1) string {mustBeNonzeroLengthText}
    start (1, :) double {mustBePositive, mustBeInteger} = []
    count (1, :) double {mustBePositive} = []
end

% Check that we are reading a numeric variable
info = ncinfo(path, name);
assert(isfield(info, 'Datatype') && ~ismember(info.Datatype, ["char", "string"]), ...
    'ULMO:readVariable:InvalidVariable', 'Supply the name of a numeric variable.');

if ~isempty(start) || ~isempty(count)
    nDims = numel(info.Dimensions);
    assert(numel(start) == nDims && numel(count) == nDims && all(count == fix(count)), ...
        'ULMO:readVariable:InvalidSlice', ...
        'Supply one start index and one positive integer count or Inf per dimension.');
    remaining = info.Size - start + 1;
    count(isinf(count)) = remaining(isinf(count));
    assert(all(count > 0 & count <= remaining), ...
        'ULMO:readVariable:InvalidSlice', 'The slice exceeds the variable dimensions.');
end

% If there is no _FillValue, all the heavy machinery below is not needed;
% The vanilla NCREAD is sufficient
fillValue = getAttribute(info.Attributes, '_FillValue');
if isempty(fillValue)
    if isempty(start)
        values = ncread(path, name);
    else
        values = ncread(path, name, start, count);
    end
    return
end

% First read the variable without any implicit type casting (as done by NCREAD)
values = readStoredValues(path, name, start, count);
scale = getAttribute(info.Attributes, 'scale_factor');
offset = getAttribute(info.Attributes, 'add_offset');

if isinteger(values)
    % Since integer cannot have NaN; it has to be type cast
    isFill = values == fillValue;
    values = double(values);
    values(isFill) = NaN;
elseif ~isnan(fillValue)
    values(values == fillValue) = NaN;
end

if ~isempty(scale)
    values = double(values) .* double(scale);
end
if ~isempty(offset)
    values = double(values) + double(offset);
end
end

%% Subfunctions
function value = getAttribute(attributes, name)
value = [];
if ~isempty(attributes)
    value = [attributes(strcmp({attributes.Name}, name)).Value];
end
end

function values = readStoredValues(path, name, start, count)
fileId = netcdf.open(path, 'NOWRITE');
cleanup = onCleanup(@() netcdf.close(fileId));
groupId = fileId;
parts = split(strip(name, 'left', '/'), '/');
for iGroup = 1:numel(parts) - 1
    groupId = netcdf.inqNcid(groupId, parts(iGroup));
end
varId = netcdf.inqVarID(groupId, parts(end));
if isempty(start)
    values = netcdf.getVar(groupId, varId);
else
    values = netcdf.getVar(groupId, varId, start - 1, count);
end
end

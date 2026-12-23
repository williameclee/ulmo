%% READVARIABLE - Reads and decodes a numeric netCDF variable or slice.
%
% Syntax
%   values = ulmo.nc.readVariable(path, name)
%   values = ulmo.nc.readVariable(path, name, start, count)
%   values = ulmo.nc.readVariable(__, OutputType = "single")
%
% Input arguments
%   path - Path to a netCDF file.
%   name - Name of the numeric variable.
%   start (optional) - Start index for each dimension in MATLAB order.
%   count (optional) - Count for each dimension in the same order.
%       Use Inf to read to the end of a dimension.
%       Omit both start and count to read the whole variable.
%   OutputType (name-value) - Output precision, "single" or "double".
%       Overrides data_type for this call only. Conversion follows decoding.
%
% Input file content
%   The optional variable attribute 'data_type' specifies the intended precision
%   of decoded values ('single' or 'double'), independent of the storage type.
%
% Output arguments
%   values - Decoded values in MATLAB dimension order.
%       The reader identifies _FillValue in the stored values and returns
%       NaN for those entries. It applies scale_factor before add_offset.
%
% See also
%   ulmo.nc.writeVariable, ulmo.nc.createVariable
%
% Created by
%   2026/12/23, En-Chi Lee (williameclee@gmail.com)

function values = readVariable(path, name, start, count, options)

arguments (Input)
    path (1, 1) string {mustBeFile}
    name (1, 1) string {mustBeNonzeroLengthText}
    start (1, :) double {mustBePositive, mustBeInteger} = []
    count (1, :) double {mustBePositive} = []
    options.OutputType (1, 1) string {mustBeMember(options.OutputType, ["single", "double"])}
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

fillValue = getAttribute(info.Attributes, '_FillValue');
scale = getAttribute(info.Attributes, 'scale_factor');
offset = getAttribute(info.Attributes, 'add_offset');
if isempty(fillValue)
    % If there is no _FillValue, all the heavy machinery below is not needed;
    % The vanilla NCREAD is sufficient
    if isempty(start)
        values = ncread(path, name);
    else
        values = ncread(path, name, start, count);
    end
else
    % First read the variable without any implicit type casting (as done by NCREAD)
    values = readStoredValues(path, name, start, count);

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

% Keep the original scale and offset precision until decoding is complete
if isfield(options, 'OutputType')
    values = cast(values, options.OutputType);
else
    dataType = getAttribute(info.Attributes, 'data_type');
    if (ischar(dataType) || isStringScalar(dataType)) && ismember(dataType, ["single", "double"])
        values = cast(values, dataType);
    elseif (~isempty(scale) || ~isempty(offset)) && ...
            (isempty(scale) || isa(scale, 'single')) && (isempty(offset) || isa(offset, 'single')) && ...
            ismember(info.Datatype, ["int8", "uint8", "int16", "uint16"])
        % Packed 8- and 16-bit integers default to single when all supplied
        % scale and offset attributes are single.
        values = single(values);
    end
end
end

%% Subfunctions
function value = getAttribute(attrs, name)
value = [];
if ~isempty(attrs)
    value = [attrs(strcmp({attrs.Name}, name)).Value];
end
end

function values = readStoredValues(path, name, start, count)
fileId = netcdf.open(path, 'NOWRITE');
cleanup = onCleanup(@() netcdf.close(fileId));

% Find which group the variable belongs to,
% because netCDF variables can be nested (<group1>/<group2>/.../<var>)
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

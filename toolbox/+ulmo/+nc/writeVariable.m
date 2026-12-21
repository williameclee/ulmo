%% WRITEVARIABLE - Writes a variable and its attributes to a netCDF-4 file.
%
% Syntax
%   ulmo.nc.writeVariable(path, name, values)
%   ulmo.nc.writeVariable(__, Dimensions = {'mode', 'time'}, Attributes = {'units', 'm'})
%   ulmo.nc.writeVariable(__, FillValue = NaN, ChunkSize = [1024, 8], DeflateLevel = 4, Shuffle = true)
%
% Input arguments
%   path - Path to a new or existing netCDF-4 file.
%   name - Variable name.
%   values - Nonempty array with a netCDF-compatible MATLAB datatype.
%       Numeric values must be real.
%   Dimensions (name-value) - Dimension names in MATLAB axis order.
%       Default dimensions: {} (scalar variable).
%   Attributes (name-value) - Alternating names and numeric or text values.
%       Use FillValue to set the _FillValue attribute.
%       Default attributes: {}.
%   FillValue (name-value) - Scalar fill value of the same type as values.
%       Omit to use the netCDF default.
%   ChunkSize (name-value) - Number of elements per chunk along each dimension in MATLAB order.
%       Default size: [] (netCDF default).
%   DeflateLevel (name-value) - Compression level from 0 to 9.
%       Default level: 0 (no compression).
%   Shuffle (name-value) - Whether to shuffle bytes before compression.
%       Default flag: false.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function writeVariable(path, name, values, options)

arguments (Input)
    path (1, 1) string
    name (1, 1) string
    values {mustBeNonempty}
    options.Dimensions (1, :) cell {mustBeNcDimensions} = {}
    options.Attributes (1, :) cell {mustBeNcAttributes} = {}
    options.FillValue (1, 1) {mustBeReal}
    options.ChunkSize double {mustBeInteger, mustBePositive}
    options.DeflateLevel (1, 1) double {mustBeInteger, mustBeBetween(options.DeflateLevel, 0, 9)}
    options.Shuffle (1, 1) logical
end

if isnumeric(values)
    mustBeReal(values);
end

% MATLAB omits trailing singleton axes and represents vectors as matrices.
nDims = numel(options.Dimensions);
if nDims == 1 && isvector(values)
    values = values(:);
elseif ~isscalar(values) && nDims < ndims(values)
    error('ULMO:writeVariable:InvalidDimensions', ...
        'Supply a dimension name for each axis of %s.', name);
end

dims = cell(1, 2 * nDims);
for iDim = 1:nDims
    dims{2 * iDim - 1} = char(options.Dimensions{iDim});
    dims{2 * iDim} = size(values, iDim);
end

args = {};
for argName = ["FillValue", "ChunkSize", "DeflateLevel", "Shuffle"]
    if isfield(options, argName)
        if argName == "ChunkSize"
            assert(isequal(size(options.ChunkSize), [1, nDims]) && all(options.ChunkSize <= [dims{2:2:end}]), ...
                'ULMO:writeVariable:InvalidChunkSize', 'Supply one chunk length within each dimension.');
        end
        args = [args, {argName, options.(argName)}]; %#ok<AGROW>
    end
end

nccreate(path, name, "Dimensions", dims, ...
    "Datatype", class(values), "Format", "netcdf4", args{:});
ncwrite(path, name, values);

for iAttr = 1:2:numel(options.Attributes)
    ncwriteatt(path, name, options.Attributes{iAttr}, options.Attributes{iAttr + 1});
end
end

%% Subfunctions
function mustBeNcDimensions(dimensions)
for iDim = 1:numel(dimensions)
    name = dimensions{iDim};
    mustBeTextScalar(name);
    mustBeNonmissing(name);
    mustBeNonzeroLengthText(name);
end
end

function mustBeNcAttributes(attributes)
if mod(numel(attributes), 2) ~= 0
    error('ULMO:writeVariable:InvalidAttributes', 'Supply attribute names and values in pairs.');
end
for iAttr = 1:2:numel(attributes)
    name = attributes{iAttr};
    mustBeTextScalar(name);
    mustBeNonzeroLengthText(name);
    if strcmp(name, '_FillValue')
        error('ULMO:writeVariable:InvalidAttributes', ...
            'Use the FillValue option to set _FillValue.');
    end
    value = attributes{iAttr + 1};
    if ~isvector(value) || ~(ischar(value) || isstring(value) || (isnumeric(value) && isreal(value)))
        error('ULMO:writeVariable:InvalidAttributes', 'Supply a numeric or text vector for each attribute.');
    end
end
end

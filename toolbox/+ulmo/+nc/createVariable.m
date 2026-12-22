%% CREATEVARIABLE - Defines a netCDF-4 variable.
%
% Syntax
%   ulmo.nc.createVariable(path, name)
%   ulmo.nc.createVariable(path, name, ...
%       Dimensions = {'lat', nLat, 'lon', nLon, 'time', nTimes}, ...
%       Datatype = 'single', FillValue = single(NaN), Attributes = {'units', 'm'}, ...
%       ChunkSize = [nLat, nLon, 1], DeflateLevel = 4, Shuffle = true)
%   ncwrite(path, name, grid, [1, 1, iTime])
%
% Input arguments
%   path - Path to a new or existing netCDF-4 file.
%   name - Variable name.
%   Dimensions (name-value) - Alternating dimension names and positive integer lengths
%       in MATLAB axis order, including any trailing singleton axes.
%       Default dimensions: {} (scalar variable).
%   Datatype (name-value) - MATLAB datatype supported by netCDF-4.
%       Default datatype: 'double'.
%   Attributes (name-value) - Alternating names and numeric or text values.
%       Use FillValue to set the _FillValue attribute.
%       Default attributes: {}.
%   FillValue (name-value) - Scalar fill value of the variable datatype.
%       Omit to use the netCDF default.
%   ChunkSize (name-value) - Chunk lengths in MATLAB axis order.
%       Omit to use the netCDF default.
%   DeflateLevel (name-value) - Compression level from 0 to 9.
%       Default level: 0 (no compression).
%   Shuffle (name-value) - Whether to shuffle bytes before compression.
%       Default flag: false.
%
% See also
%   ulmo.nc.writeVariable, ulmo.nc.createShmodeVariable
%
% Created by
%   2026/12/22, En-Chi Lee (williameclee@gmail.com)

function createVariable(path, name, options)

arguments (Input)
    path (1, 1) string {mustBeNonzeroLengthText}
    name (1, 1) string {mustBeNonzeroLengthText}
    options.Dimensions (1, :) cell {mustBeVariableDimensions} = {}
    options.Datatype (1, 1) string {mustBeNonzeroLengthText} = "double"
    options.Attributes (1, :) cell {ulmo.nc.mustBeVariableAttributes} = {}
    options.FillValue (1, 1) {mustBeReal}
    options.ChunkSize (1, :) double {mustBeInteger, mustBePositive}
    options.DeflateLevel (1, 1) double ...
        {mustBeInteger, mustBeBetween(options.DeflateLevel, 0, 9)}
    options.Shuffle (1, 1) logical
end

if isfield(options, 'ChunkSize')
    lengths = cellfun(@double, options.Dimensions(2:2:end));
    assert(~isempty(lengths) && ...
        isequal(numel(options.ChunkSize), numel(lengths)) && ...
        all(options.ChunkSize <= lengths), ...
        'ULMO:createVariable:InvalidChunkSize', ...
        'Supply one chunk length within each dimension.');
end

% Write the attributes and the other 4 control options separately
attrs = options.Attributes;
args = namedargs2cell(rmfield(options, 'Attributes'));
nccreate(path, name, "Format", 'netcdf4', args{:});
for iAttr = 1:2:numel(attrs)
    ncwriteatt(path, name, attrs{iAttr}, attrs{iAttr + 1});
end
end

%% Subfunctions
function mustBeVariableDimensions(dims)
assert(mod(numel(dims), 2) == 0, ...
    'ULMO:createVariable:InvalidDimensions', ...
    'Supply a name and length for each dimension.');
for iDim = 1:2:numel(dims)
    mustBeTextScalar(dims{iDim});
    mustBeNonmissing(dims{iDim});
    mustBeNonzeroLengthText(dims{iDim});
    validateattributes(dims{iDim + 1}, {'numeric'}, {'scalar', 'positive', 'integer', 'finite'});
end
end

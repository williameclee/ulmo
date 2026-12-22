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
%       For packed variables, supply stored values before scaling and offset.
%   Dimensions (name-value) - Dimension names in MATLAB axis order.
%       Default dimensions: {} (scalar variable).
%   Attributes (name-value) - Alternating names and numeric or text values.
%       Use FillValue to set the _FillValue attribute.
%       Default attributes: {}.
%   FillValue (name-value) - Scalar fill value of the same type as values.
%       Omit to use the netCDF default.
%   ChunkSize (name-value) - Number of elements per chunk along each dimension in MATLAB order.
%       Omit to use the netCDF default.
%   DeflateLevel (name-value) - Compression level from 0 to 9.
%       Default level: 0 (no compression).
%   Shuffle (name-value) - Whether to shuffle bytes before compression.
%       Default flag: false.
%
% See also
%   ulmo.nc.createVariable
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/22, En-Chi Lee (williameclee@gmail.com)

function writeVariable(path, name, values, options)

arguments (Input)
    path (1, 1) string {mustBeNonzeroLengthText}
    name (1, 1) string {mustBeNonzeroLengthText}
    values {mustBeNonempty}
    options.Dimensions (1, :) cell = {}
    options.Attributes (1, :) cell {ulmo.nc.mustBeVariableAttributes} = {}
    options.FillValue
    options.ChunkSize
    options.DeflateLevel
    options.Shuffle
end

if isnumeric(values)
    mustBeReal(values);
end

% Validate dimensions
nDims = numel(options.Dimensions);
if nDims == 1 && isvector(values)
    values = values(:);
elseif ~isscalar(values) && nDims < ndims(values)
    error('ULMO:writeVariable:InvalidDimensions', ...
        'Supply a dimension name for each axis of %s.', name);
end

dims = cell(1, 2 * nDims);
for iDim = 1:nDims
    dims{2 * iDim - 1} = options.Dimensions{iDim};
    dims{2 * iDim} = size(values, iDim);
end

% Set attributes after writing so ncwrite does not repack stored values
% when the attributes include scale_factor or add_offset
attributes = options.Attributes;
options.Dimensions = dims;
args = namedargs2cell(rmfield(options, 'Attributes'));
ulmo.nc.createVariable(path, name, 'Datatype', class(values), args{:});
ncwrite(path, name, values);
for iAttr = 1:2:numel(attributes)
    ncwriteatt(path, name, attributes{iAttr}, attributes{iAttr + 1});
end
end

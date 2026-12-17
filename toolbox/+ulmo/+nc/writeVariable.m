%% WRITEVARIABLE - Writes a variable and its attributes to a netCDF-4 file.
%
% Syntax
%   ulmo.nc.writeVariable(path, name, values)
%   ulmo.nc.writeVariable(__, Dimensions = {'mode', 'time'}, Attributes = {'units', 'm'})
%
% Input arguments
%   path - Path to a new or existing netCDF-4 file.
%   name - Variable name.
%   values - Nonempty array with a netCDF-compatible MATLAB datatype.
%   Dimensions (name-value) - Dimension names in MATLAB axis order.
%       Each name must be a nonempty character vector or string scalar.
%       Supply one name for a row or column vector. Include names for
%       trailing singleton dimensions, for example time for a single grid.
%       Default dimensions: {} (scalar variable).
%   Attributes (name-value) - Alternating names and numeric or text values.
%       Default attributes: {}.
%
% Output file content
%   The variable retains the datatype of values. Each named dimension
%   has the length of its corresponding axis.
%
% See also
%   ulmo.nc.writeCoordinate, ulmo.nc.writeTimeAxis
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
end

% MATLAB omits trailing singleton axes and represents vectors as matrices.
nDims = numel(options.Dimensions);
if nDims == 1 && isvector(values)
    values = values(:);
elseif ~isscalar(values) && nDims < ndims(values)
    error('ULMO:writeVariable:InvalidDimensions', ...
        'Supply a dimension name for each axis of %s.', name);
end

dimensions = cell(1, 2 * nDims);
for iDim = 1:nDims
    dimensions{2 * iDim - 1} = char(options.Dimensions{iDim});
    dimensions{2 * iDim} = size(values, iDim);
end

nccreate(path, name, Dimensions = dimensions, Datatype = class(values), Format = 'netcdf4');
ncwrite(path, name, values);
attributes = options.Attributes;
for iAttr = 1:2:numel(attributes)
    ncwriteatt(path, name, attributes{iAttr}, attributes{iAttr + 1});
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
    mustBeTextScalar(attributes{iAttr});
    mustBeNonzeroLengthText(attributes{iAttr});
    value = attributes{iAttr + 1};
    if ~isvector(value) || ~(ischar(value) || isstring(value) || (isnumeric(value) && isreal(value)))
        error('ULMO:writeVariable:InvalidAttributes', 'Supply a numeric or text vector for each attribute.');
    end
end
end

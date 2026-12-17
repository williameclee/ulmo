%% WRITECOORDINATE - Writes a one-dimensional netCDF coordinate and its attributes.
%
% Syntax
%   ulmo.nc.writeCoordinate(path, name, values)
%   ulmo.nc.writeCoordinate(path, name, values, longName)
%   ulmo.nc.writeCoordinate(path, name, values, longName, units)
%   ulmo.nc.writeCoordinate(__, StandardName = standardName)
%
% Input arguments
%   path - Path to a new or existing netCDF-4 file.
%   name - Name of the coordinate variable and its dimension.
%   values - Numeric coordinate vector in the order of the corresponding data axis.
%   longName (optional) - Description of the coordinate.
%       Default description: "" (omit the attribute).
%   units (optional) - Units of the coordinate.
%       Default units: "" (omit the attribute).
%   StandardName (name-value) - CF standard name for the coordinate.
%       Default name: "" (omit the attribute).
%
% Output file content
%   The coordinate is a double vector. The function writes each attribute
%   (long_name, units or standard_name) only when its value is nonempty.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function writeCoordinate(path, name, values, longName, units, options)

arguments (Input)
    path (1, 1) string
    name (1, 1) string
    values (:, 1) double {mustBeReal, mustBeNonempty}
    longName (1, 1) string = ""
    units (1, 1) string = ""
    options.StandardName (1, 1) string = ""
end

nccreate(path, name, Dimensions = {char(name), numel(values)}, ...
    Datatype = 'double', Format = 'netcdf4');
ncwrite(path, name, values);

if longName ~= ""
    ncwriteatt(path, name, 'long_name', char(longName));
end
if options.StandardName ~= ""
    ncwriteatt(path, name, 'standard_name', char(options.StandardName));
end
if units ~= ""
    ncwriteatt(path, name, 'units', char(units));
end
end

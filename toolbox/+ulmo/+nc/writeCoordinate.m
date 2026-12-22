%% WRITECOORDINATE - Writes a netCDF coordinate variable and its attributes.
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
%   values - Coordinate values.
%   longName (optional) - Description of the coordinate variable.
%       Default description: "" (omit the attribute).
%   units (optional) - Units of the coordinate values.
%       Default units: "" (omit the attribute).
%   StandardName (name-value) - CF standard name of the coordinate variable.
%       Default name: "" (omit the attribute).
%
% Output file content
%   The function writes logical coordinate values as uint8.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/22, En-Chi Lee (williameclee@gmail.com)

function writeCoordinate(path, name, values, longName, units, options)

arguments (Input)
    path (1, 1) string
    name (1, 1) string
    values (:, 1) {mustBeNumericOrLogical, mustBeReal, mustBeNonempty}
    longName (1, 1) string = ""
    units (1, 1) string = ""
    options.StandardName (1, 1) string = ""
end

if islogical(values)
    values = uint8(values);
end

attributes = {};
if longName ~= ""
    attributes = {'long_name', char(longName)};
end
if options.StandardName ~= ""
    attributes(end + (1:2)) = {'standard_name', char(options.StandardName)};
end
if units ~= ""
    attributes(end + (1:2)) = {'units', char(units)};
end
ulmo.nc.writeVariable(path, name, values, Dimensions = {name}, Attributes = attributes);
end

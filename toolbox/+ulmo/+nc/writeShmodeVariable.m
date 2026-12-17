%% WRITESHMODEVARIABLE - Writes real spherical harmonic coefficients to netCDF.
%
% Syntax
%   ulmo.nc.writeShmodeVariable(path, name, values, longName, units)
%
% Input arguments
%   path - File with the time and spherical harmonic axes already defined.
%   name - Name of the data variable.
%   values - Variable to write.
%       Size in MATLAB: (nModes, nTimes).
%   longName - Description of the field.
%   units - Physical units, or "1" for a dimensionless field.
%
% Output file content
%   The variable has dimensions (time, sh_mode) in netCDF and refers to
%   sh_degree and sh_order as auxiliary coordinates.
%
% See also
%   ulmo.nc.writeVariable, ulmo.nc.writeShAxis, ulmo.nc.writeTimeAxis
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function writeShmodeVariable(path, name, values, longName, units)

arguments (Input)
    path (1, 1) string
    name (1, 1) string {mustBeNonzeroLengthText}
    values (:, :) double {mustBeReal, mustBeNonempty}
    longName (1, 1) string {mustBeNonzeroLengthText}
    units (1, 1) string {mustBeNonzeroLengthText}
end

modeAxis = ncinfo(path, 'sh_mode');
timeAxis = ncinfo(path, 'time');
assert(isequal(size(values), [modeAxis.Size, timeAxis.Size]), ...
    'ULMO:writeShmodeVariable:InvalidSize', ...
    'Supply one row per mode and one column per timestamp.');

ulmo.nc.writeVariable(path, name, values, Dimensions = {'sh_mode', 'time'}, ...
    Attributes = {'long_name', char(longName), 'units', char(units), ...
    'coordinates', 'sh_degree sh_order'});
end

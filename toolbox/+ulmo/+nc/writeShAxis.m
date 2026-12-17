%% WRITESHAXIS - Writes the netCDF coordinates of a real spherical harmonic expansion.
%
% Syntax
%   ulmo.nc.writeShAxis(path, Lmax)
%
% Input arguments
%   path - Path to a new or existing netCDF-4 file.
%   Lmax - Maximum spherical harmonic degree, including degree zero.
%
% Output file content
%   sh_mode - One-based mode index in degree-major order.
%       Size: ((Lmax + 1)^2, 1).
%   sh_degree, sh_order - Degree and signed order of each mode.
%       Orders run from -l to l within degree l.
%   max_sh_degree - Maximum spherical harmonic degree.
%
% Notes
%   The caller sets coordinates="sh_degree sh_order" on the coefficient variable.

function writeShAxis(path, Lmax)

arguments (Input)
    path (1, 1) string
    Lmax (1, 1) double {mustBeInteger, mustBeNonnegative}
end

% Degree l starts at mode l^2 + 1. Its zonal mode is at l^2 + l + 1.
shMode = (1:(Lmax + 1)^2).';
shDegree = floor(sqrt(shMode - 1));
shOrder = shMode - (shDegree.^2 + shDegree + 1);
writeModes(path, 'sh_mode', shMode, 'real spherical harmonic mode index');
writeModes(path, 'sh_degree', shDegree, 'spherical harmonic degree');
writeModes(path, 'sh_order', shOrder, 'signed spherical harmonic order');
ncwriteatt(path, 'sh_order', 'comment', ['Negative orders identify cosine coefficients, ', ...
    'positive orders identify sine coefficients, and order zero identifies the zonal coefficient.']);
nccreate(path, 'max_sh_degree', Datatype = 'int32');
ncwrite(path, 'max_sh_degree', int32(Lmax));
ncwriteatt(path, 'max_sh_degree', 'long_name', 'maximum spherical harmonic degree');
end

%% Subfunctions
function writeModes(path, name, values, longName)
nccreate(path, name, Dimensions = {'sh_mode', numel(values)}, Datatype = 'int32', Format = 'netcdf4');
ncwrite(path, name, int32(values));
ncwriteatt(path, name, 'long_name', longName);
end

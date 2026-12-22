%% WRITESHCOORDINATE - Writes the mode coordinate for a real spherical harmonic expansion to netCDF.
%
% Syntax
%   ulmo.nc.writeShCoordinate(path, Lmax)
%
% Input arguments
%   path - Path to a new or existing netCDF-4 file.
%   Lmax - Maximum spherical harmonic degree, including degree zero.
%
% Output file content
%   sh_mode - Coordinate variable containing one-based mode indices in degree-major order.
%       Size: ((Lmax + 1)^2, 1).
%   sh_degree, sh_order - Auxiliary coordinate variables giving the degree and signed order of each mode.
%       Orders run from -l to l within degree l.
%   max_sh_degree - Scalar containing the maximum spherical harmonic degree.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function writeShCoordinate(path, Lmax)

arguments (Input)
    path (1, 1) string
    Lmax (1, 1) double {mustBeInteger, mustBeNonnegative}
end

% Degree l starts at mode l^2 + 1. Its zonal mode is at l^2 + l + 1.
shMode = (1:(Lmax + 1)^2).';
shDegree = floor(sqrt(shMode - 1));
shOrder = shMode - (shDegree.^2 + shDegree + 1);
orderComment = ['Negative orders identify cosine coefficients, ', ...
    'positive orders identify sine coefficients, and order zero identifies the zonal coefficient.'];

ulmo.nc.writeVariable(path, 'sh_mode', int32(shMode), Dimensions = {'sh_mode'}, ...
    Attributes = {'long_name', 'real spherical harmonic mode index'});
ulmo.nc.writeVariable(path, 'sh_degree', int32(shDegree), Dimensions = {'sh_mode'}, ...
    Attributes = {'long_name', 'spherical harmonic degree'});
ulmo.nc.writeVariable(path, 'sh_order', int32(shOrder), Dimensions = {'sh_mode'}, ...
    Attributes = {'long_name', 'signed spherical harmonic order', 'comment', orderComment});
ulmo.nc.writeVariable(path, 'max_sh_degree', int32(Lmax), ...
    Attributes = {'long_name', 'maximum spherical harmonic degree'});
end

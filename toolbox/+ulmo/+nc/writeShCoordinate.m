%% WRITESHCOORDINATE - Writes the mode coordinate for a real spherical harmonic expansion to netCDF.
%
% Syntax
%   ulmo.nc.writeShCoordinate(path, Lmax)
%   ulmo.nc.writeShCoordinate(path, shDegree, shOrder)
%   ulmo.nc.writeShCoordinate(path, shDegree, shOrder, Alias = 1)
%
% Input arguments
%   path - Path to a new or existing netCDF-4 file.
%   Lmax - Maximum spherical harmonic degree.
%       Writes all degrees from zero to Lmax, with orders from -l to l within degree l.
%   shDegree - Degree of each mode in the supplied sequence.
%       Size: (nModes, 1).
%   shOrder - Signed order of each mode in the same sequence.
%       The absolute order must not exceed the corresponding degree.
%       Size: (nModes, 1).
%   Alias (name-value) - Numeric suffix for the coordinate and dimension names.
%       Use 1 for rows and 2 for columns. Omit for unsuffixed coordinates.
%
% Output files
%   All variables use int32. Alias appends _1 or _2 to the coordinate and dimension names.
%   sh_mode - One-based mode indices.
%       netCDF size: (sh_mode).
%   sh_degree, sh_order - Degree and signed order of each mode.
%       netCDF size: (sh_mode).
%   max_sh_degree - Maximum spherical harmonic degree, shared across axes.
%       netCDF size: scalar.
%
% See also
%   ulmo.nc.writeCoordinate, ulmo.nc.writeVariable
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/26, En-Chi Lee (williameclee@gmail.com)

function writeShCoordinate(path, shDegree, shOrder, options)

arguments (Input)
    path (1, 1) string
    shDegree (:, 1) {mustBeNumeric, mustBeNonempty, mustBeInteger, mustBeNonnegative}
    shOrder (:, 1) {mustBeNumeric, mustBeInteger} = zeros(0, 1)
    options.Alias (1, 1) {mustBeNumeric, mustBeMember(options.Alias, [1, 2])}
end

Lmax = double(max(shDegree));
if isempty(shOrder) % then shDegree is actually Lmax
    assert(isscalar(shDegree), 'ULMO:writeShCoordinate:MissingOrder', ...
        'Supply a scalar maximum degree or one signed order per degree.');
    mustBeLessThanOrEqual((Lmax + 1)^2, double(intmax('int32')));

    % Degree l starts at mode l^2 + 1. Its zonal mode is at l^2 + l + 1.
    shMode = (1:(Lmax + 1)^2).';
    shDegree = floor(sqrt(shMode - 1));
    shOrder = shMode - (shDegree.^2 + shDegree + 1);
else
    assert(numel(shOrder) == numel(shDegree) && all(abs(double(shOrder)) <= double(shDegree)), ...
        'ULMO:writeShCoordinate:InvalidOrder', ...
        'Supply one signed order per degree with magnitude no greater than the degree.');
    mustBeLessThanOrEqual([Lmax, numel(shDegree)], double(intmax('int32')));
    shMode = (1:numel(shDegree)).';
end

hasMaxDegree = ulmo.nc.hasVariables(path, "max_sh_degree");
if hasMaxDegree
    assert(ncread(path, 'max_sh_degree') == Lmax, ...
        'ULMO:writeShCoordinate:InconsistentMaxDegree', ...
        'The maximum degree must match max_sh_degree in the file.');
end

suffix = "";
if isfield(options, 'Alias')
    suffix = "_" + options.Alias;
end
modeName = "sh_mode" + suffix;

orderComment = ['Negative orders identify cosine coefficients, ', ...
    'positive orders identify sine coefficients, and order zero identifies the zonal coefficient.'];

ulmo.nc.writeCoordinate(path, modeName, int32(shMode), 'real spherical harmonic mode index');
ulmo.nc.writeVariable(path, "sh_degree" + suffix, int32(shDegree), Dimensions = {modeName}, ...
    Attributes = {'long_name', 'spherical harmonic degree'});
ulmo.nc.writeVariable(path, "sh_order" + suffix, int32(shOrder), Dimensions = {modeName}, ...
    Attributes = {'long_name', 'signed spherical harmonic order', 'comment', orderComment});
if ~hasMaxDegree
    ulmo.nc.writeVariable(path, 'max_sh_degree', int32(Lmax), ...
        Attributes = {'long_name', 'maximum spherical harmonic degree'});
end
end

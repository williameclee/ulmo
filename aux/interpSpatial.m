%% INTERPSPATIAL - Interpolates a global grid with periodic longitudes.
%
% Syntax
%   [meshIntp, lonIntp, latIntp] = interpSpatial(lon, lat, mesh, meshSize, lonOrigin, method)
%
% Input arguments
%   lon - Source longitude column vector in degrees east.
%   lat - Source latitude row vector in degrees north.
%   mesh - Source grids in longitude, latitude, time order.
%       Size: (nLon, nLat, nTimes).
%   meshSize - Output grid spacing in degrees.
%   lonOrigin - Longitude at the centre of the output grid in degrees east.
%   method (optional) - Spatial interpolation method for interp2.
%       Default method: "linear".
%
% Output arguments
%   meshIntp - Interpolated grids in longitude, latitude, time order.
%       Size: (nOutputLon, nOutputLat, nTimes).
%   lonIntp - Output longitude column vector in degrees east.
%   latIntp - Output latitude row vector in degrees north.

function [meshIntp, lonIntp, latIntp] = interpSpatial(lon, lat, mesh, meshSize, lonOrigin, method)

arguments (Input)
    lon (:, 1) double
    lat (1, :) double
    mesh (:, :, :) double
    meshSize (1, 1) double {mustBePositive, mustBeFinite}
    lonOrigin (1, 1) double {mustBeReal, mustBeFinite}
    method (1, 1) string = "linear"
end

assert(size(mesh, 1) == numel(lon) && size(mesh, 2) == numel(lat), ...
    'ULMO:Interpolation:DimensionMismatch', 'Grid dimensions must match longitude and latitude.');

lonIntp = (-180:meshSize:180).' + lonOrigin;
latIntp = -90:meshSize:90;
if isequal(lonIntp, lon) && isequal(latIntp, lat)
    meshIntp = mesh;
    return
end

% Remove a repeated longitude before sorting into [0, 360).
if lon(1) ~= 0
    if lon(end) - lon(1) == 360
        lon = lon(1:end-1);
        mesh = mesh(1:end-1, :, :);
    end
    [lon, order] = sort(mod(lon, 360));
    mesh = mesh(order, :, :);
end

% Extend both ends by one cell for interpolation across the meridian.
if lon(end) - lon(1) ~= 360
    lon = [lon(end) - 360; lon; lon(1) + 360];
    mesh = cat(1, mesh(end, :, :), mesh, mesh(1, :, :));
end

[lonQuery, latQuery] = meshgrid(mod(lonIntp, 360), latIntp);
meshIntp = nan(numel(lonIntp), numel(latIntp), size(mesh, 3), 'like', mesh);
parfor iDate = 1:size(mesh, 3)
    meshIntp(:, :, iDate) = interp2(lon, lat, mesh(:, :, iDate).', lonQuery, latQuery, method).';
end
end

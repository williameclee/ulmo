%% INTERPSPATIAL - Interpolates a global grid with periodic longitudes.
% Keep the source coordinate precision. It affects how interp2 recognises
% uniformly spaced grids for cubic interpolation.
%
% Syntax
%   [grid, lon, lat] = interpSpatial(inLon, inLat, inGrid, meshSize, lonOrigin, method)
%   [grid, lon, lat] = interpSpatial(__, OutputPrecision = "single")
%
% Input arguments
%   inLon - Source longitude.
%   inLat - Source latitude.
%   inGrid - Source grids in single or double precision.
%       Size: (nInLon, nInLat, nTimes).
%   meshSize - Output grid spacing.
%   lonOrigin - Longitude at the centre of the output grid.
%   method (optional) - Spatial interpolation method for interp2.
%       Default method: "linear".
%   OutputPrecision (name-value) - Precision of the resampled grid, "single" or "double".
%       Default precision: class of inGrid.
%
% Output arguments
%   grid - Interpolated grids in the requested precision.
%       Returns inGrid unchanged when the coordinates match.
%       Size: (nLon, nLat, nTimes).
%   lon - Output longitude.
%   lat - Output latitude.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

function [grid, lon, lat] = interpSpatial(...
    inLon, inLat, inGrid, meshSize, lonOrigin, method, options)

arguments (Input)
    inLon (:, 1) {mustBeA(inLon, {'single', 'double'})}
    inLat (1, :) {mustBeA(inLat, {'single', 'double'})}
    inGrid (:, :, :) {mustBeA(inGrid, {'single', 'double'})}
    meshSize (1, 1) double {mustBePositive, mustBeFinite}
    lonOrigin (1, 1) double {mustBeReal, mustBeFinite}
    method (1, 1) string = "linear"
    options.OutputPrecision (1, 1) string ...
        {mustBeMember(options.OutputPrecision, ["single", "double"])} = class(inGrid)
end

assert(size(inGrid, 1) == numel(inLon) && size(inGrid, 2) == numel(inLat), ...
    'ULMO:Interpolation:DimensionMismatch', ...
    'Grid dimensions must match longitude and latitude.');

lon = (-180:meshSize:180).' + lonOrigin;
lat = -90:meshSize:90;
if isequal(lon, inLon) && isequal(lat, inLat)
    grid = inGrid;
    return
end

% Remove the repeated longitude
if inLon(end) - inLon(1) == 360
    inLon = inLon(1:end-1);
    inGrid = inGrid(1:end-1, :, :);
end

% Sort longitudes into [0, 360)
[inLon, order] = sort(mod(inLon, 360));
inGrid = inGrid(order, :, :);

% Cubic interpolation needs neighbours across 0 degrees even for points inside the grid.
inLon = [inLon(end) - 360; inLon; inLon(1) + 360];
inGrid = cat(1, inGrid(end, :, :), inGrid, inGrid(1, :, :));

[lonn, latt] = meshgrid(mod(lon, 360), lat);
grid = nan(numel(lon), numel(lat), size(inGrid, 3), options.OutputPrecision);
parfor iDate = 1:size(inGrid, 3)
    grid(:, :, iDate) = interp2(inLon, inLat, inGrid(:, :, iDate).', lonn, latt, method).';
end
end

%% INTERPSPATIAL - Interpolates a global grid with periodic longitudes.
% Keep the source coordinate precision. It affects how interp2 recognises
% uniformly spaced grids for cubic interpolation.
%
% Syntax
%   [grid, lon, lat] = ulmo.grid.interpSpatial(inLon, inLat, inGrid, meshSize, lonOrigin, method)
%   [grid, lon, lat] = ulmo.grid.interpSpatial(__, OutputPrecision = "single")
%
% Input arguments
%   inLon - Source longitude.
%   inLat - Source latitude.
%   inGrid - Source grids.
%       Size: (nInLat, nInLon, nTimes) (default if ambiguous) or (nInLon, nInLat, nTimes).
%   meshSize - Output grid size.
%       Unit: degrees.
%   lonOrigin - Longitude at the centre of the output grid.
%   method (optional) - Spatial interpolation method for interp2.
%       Default method: "linear".
%   OutputPrecision (name-value) - Precision of the resampled grid, "single" or "double".
%       Default precision: class of inGrid.
%
% Output arguments
%   grid - Interpolated grids in the requested precision.
%   lon - Output longitude.
%   lat - Output latitude.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/24, En-Chi Lee (williameclee@gmail.com)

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

latFirst = size(inGrid, 1) == numel(inLat) && size(inGrid, 2) == numel(inLon);
lonFirst = size(inGrid, 1) == numel(inLon) && size(inGrid, 2) == numel(inLat);
assert(latFirst || lonFirst, ...
    'ULMO:Interpolation:DimensionMismatch', ...
    'Grid dimensions must match longitude and latitude.');

lon = (-180:meshSize:180).' + lonOrigin;
lat = -90:meshSize:90;
if isequal(lon, inLon) && isequal(lat, inLat)
    grid = inGrid;
    return
end

% Omit the repeated endpoint before sorting longitudes into [0, 360)
if inLon(end) - inLon(1) == 360
    inLon = inLon(1:end-1);
end
[inLon, lonIdx] = sort(mod(inLon, 360));

% Cubic interpolation needs neighbours across 0 degrees even for points inside the grid
inLon = [inLon(end) - 360; inLon; inLon(1) + 360];
lonIdx = [lonIdx(end); lonIdx; lonIdx(1)];

lonQuery = mod(lon, 360);
nTimes = size(inGrid, 3);
if latFirst
    inGrid = inGrid(:, lonIdx, :);
    grid = nan(numel(lat), numel(lon), nTimes, options.OutputPrecision);
    parfor iDate = 1:nTimes
        grid(:, :, iDate) = interp2(inLon, inLat, inGrid(:, :, iDate), lonQuery.', lat.', method);
    end
else
    inGrid = inGrid(lonIdx, :, :);
    grid = nan(numel(lon), numel(lat), nTimes, options.OutputPrecision);
    % Keep longitude as X for higher-order methods
    % Reversing the axes can change extrapolation and which samples INTERP2 drops around NaNs
    keepLonAsX = any(strcmpi(method, ["cubic", "spline", "makima"]));
    parfor iDate = 1:nTimes
        field = inGrid(:, :, iDate);
        if keepLonAsX
            grid(:, :, iDate) = interp2(inLon, inLat, field.', lonQuery.', lat.', method).';
        else
            grid(:, :, iDate) = interp2(inLat, inLon, field, lat, lonQuery, method);
        end
    end
end
end

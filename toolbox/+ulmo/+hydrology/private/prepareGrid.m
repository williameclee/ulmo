%% PREPAREGRID - Interpolates GLDAS surface load on a regular grid.
% Preserve the native cell centres when both spatial options are empty.
% Spatial interpolation is linear for both interpolated and averaged epochs.
%
% Syntax
%   [gldas, lon, lat] = prepareGrid(gldas, lon, lat)
%   [gldas, lon, lat] = prepareGrid(__, "Name", value)
%
% Input arguments
%   gldas - Surface load.
%       Size: (nLon, nLat, nTimes).
%       Unit: kg/m^2.
%   lon - Native longitude column vector in degrees east.
%   lat - Native latitude row vector in degrees north.
%   MeshSize (name-value) - Grid spacing in degrees or [spacing, longitudeCentre].
%       Default spacing: [] (1 degree when only LonOrigin is given).
%   LonOrigin (name-value) - Longitude at the centre of the grid in degrees east.
%       Default centre: [] (180 degrees when only spacing is given).
%
% Output arguments
%   gldas - Surface load.
%       Size: (nLon, nLat, nTimes).
%       Unit: kg/m^2.
%   lon - Output longitude column vector in degrees east.
%   lat - Output latitude row vector in degrees north.
%
% See also
%   interpSpatial, formatOutput

function [gldas, lon, lat] = prepareGrid(gldas, lon, lat, options)

arguments (Input)
    gldas (:, :, :) double
    lon (:, 1) double
    lat (1, :) double
    options.MeshSize double {mustBeReal, mustBeFinite} = []
    options.LonOrigin double {mustBeReal, mustBeFinite, mustBeScalarOrEmpty} = []
end

meshSize = options.MeshSize;
lonOrigin = options.LonOrigin;
if isempty(meshSize) && isempty(lonOrigin)
    return
elseif isempty(meshSize)
    meshSize = 1;
elseif numel(meshSize) == 2 && isempty(lonOrigin)
    lonOrigin = meshSize(2);
    meshSize = meshSize(1);
end

if isempty(lonOrigin)
    lonOrigin = 180;
end

[gldas, lon, lat] = interpSpatial(lon, lat, gldas, meshSize, lonOrigin);
end

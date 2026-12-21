%% ulmo.region.geometry.poly2xy - Converts a polygon to closed clockwise outlines.
%
% Syntax
%   lonlat = ulmo.region.geometry.poly2xy(p)
%   lonlat = ulmo.region.geometry.poly2xy(p, AddAnchors = true)
%   [lonlat, lon, lat] = ulmo.region.geometry.poly2xy(__)
%
% Input arguments
%   p - Polygon specified as a polyshape with coordinates in degrees.
%   AddAnchors (name-value) - Whether to add vertices to long, nearly
%       horizontal or vertical segments of lonlat.
%       Default value: false.
%
% Output arguments
%   lonlat - Longitude and latitude pairs.
%       Size: (m, 2).
%   lon, lat - Longitude and latitude.
%       Size: (n, 1) each.
%
% See also
%   ulmo.region.geometry.closecoastline, ulmo.region.geometry.removeduplicatevertices,
%   ulmo.region.geometry.addanchors
%
% Last modified
%   2026/12/21, En-Chi Lee (williameclee@gmail.com)

function [lonlat, lon, lat] = poly2xy(poly, options)
arguments (Input)
    poly (1, 1) polyshape
    options.AddAnchors (1, 1) logical = false
end

arguments (Output)
    lonlat (:, 2) double
    lon (:, 1) double
    lat (:, 1) double
end

%% Converting the polygon to a curve
% Make sure the polygon is closed
lonlat = ulmo.region.geometry.closecoastline(poly.Vertices);
% Make sure the polygon is clockwise
[lon, lat] = poly2cw(lonlat(:, 1), lonlat(:, 2));
% Remove duplicate vertices
lonlat = ulmo.region.geometry.removeduplicatevertices([lon, lat]);
% Shift the minimum longitude into [0, 360) without splitting outlines
lonlat(:, 1) = lonlat(:, 1) - floor(min(lonlat(:, 1)) / 360) * 360;

% Add anchors to the curve
if options.AddAnchors
    lonlat = ulmo.region.geometry.addanchors(lonlat);
end
end

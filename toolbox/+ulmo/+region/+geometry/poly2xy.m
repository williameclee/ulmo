%% ulmo.region.geometry.poly2xy - Converts a polygon to closed clockwise outlines.
% A row of NaNs separates successive outlines.
%
% Syntax
%   lonlat = ulmo.region.geometry.poly2xy(p)
%   lonlat = ulmo.region.geometry.poly2xy(p, addAnchors)
%   [lonlat, lon, lat] = ulmo.region.geometry.poly2xy(__)
%
% Input arguments
%   p - Polygon specified as a polyshape with coordinates in degrees.
%   addAnchors (optional) - Whether to add vertices to long, nearly
%       horizontal or vertical segments of lonlat.
%       Default value: false.
%
% Output arguments
%   lonlat - Longitude and latitude pairs in degrees. Removes consecutive
%       duplicates, shifts all longitudes by a common multiple of 360
%       degrees so the minimum is in [0, 360), then adds optional anchors.
%       Size: (m, 2).
%   lon, lat - Longitude and latitude columns in degrees before duplicate
%       removal, longitude adjustment and anchor insertion.
%       Size: (n, 1) each.
%
% See also
%   ulmo.region.geometry.closecoastline, ulmo.region.geometry.removeduplicatevertices,
%   ulmo.region.geometry.addanchors
%
% Last modified
%   2026/12/20, En-Chi Lee (williameclee@gmail.com)
%   2024/08/10, williameclee@arizona.edu (@williameclee)

function [lonlat, lon, lat] = poly2xy(poly, varargin)
    %% Initialisation
    % Parse inputs
    p = inputParser;
    addRequired(p, 'Polygon', @(x) isa(x, 'polyshape'));
    addOptional(p, 'AddAnchors', false, ...
        @(x) islogical(x) || isnumeric(x));
    parse(p, poly, varargin{:});
    poly = p.Results.Polygon;
    anc = p.Results.AddAnchors;

    %% Converting the polygon to a curve
    % Make sure the polygon is closed
    lonlat = ulmo.region.geometry.closecoastline(poly.Vertices);
    % Make sure the polygon is clockwise
    [lon, lat] = poly2cw(lonlat(:, 1), lonlat(:, 2));
    % Remove duplicate vertices
    lonlat = ulmo.region.geometry.removeduplicatevertices([lon, lat]);
    % Shift the minimum longitude into [0, 360) without splitting outlines.
    lonlat(:, 1) = lonlat(:, 1) - floor(min(lonlat(:, 1)) / 360) * 360;

    % Add anchors to the curve
    if anc == 0
        return
    end

    lonlat = ulmo.region.geometry.addanchors(lonlat);
end

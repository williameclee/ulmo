%% REGION2GEOPOLY - Converts a geographical region to a polygon geoshape.
%
% Syntax
%   [p, lon, lat] = ulmo.region.region2geopoly(regionSpec)
%   [p, lon, lat] = ulmo.region.region2geopoly(lon, lat)
%   [p, lon, lat] = ulmo.region.region2geopoly(__, tolerance, LonOrigin=origin, Inverse=tf)
%
% Input arguments
%   regionSpec - A region object, boundary name, boundary-call cell or
%       N-by-2 outline with columns [longitude, latitude]. Separate
%       longitude and latitude inputs must be column vectors in degrees.
%       'coast', 'coasts', 'coastline' and 'coastlines' use the crude
%       coastline from ulmo.region.gshhscoastline.
%   tolerance (optional) - Angular tolerance for boundary reduction, in degrees.
%       Default tolerance: 0.5.
%   LonOrigin (name-value) - Central meridian in degrees.
%       Default meridian: 180.
%   Inverse (name-value) - Whether to return the complement of the region.
%       Defaults to true when only coordinates or a region specification are
%       supplied, and false when any optional argument is supplied.

function [p, lon, lat] = region2geopoly(varargin)

    parseStart = 2;

    switch class(varargin{1})
        case 'ulmo.region.GeoRegion'
            regionSpec = varargin{1};
            lonlat = regionSpec.Lonlat;
        case 'cell'
            regionSpec = varargin{1};

            if ~isa(regionSpec{1}, 'function_handle')
                regionSpec{1} = ulmo.region.regionFuncName(regionSpec{1});
            end

            lonlat = feval(regionSpec{:});
        case {'char', 'string'}

            if ismember(varargin{1}, {'coast', 'coasts', 'coastline', 'coastlines'})
                lonlat = ulmo.region.gshhscoastline('c');
            else
                regionSpec = varargin{1};
                lonlat = feval(ulmo.region.regionFuncName(regionSpec));
            end

        case 'double'

            if size(varargin{1}, 2) == 2
                lonlat = varargin{1};
            elseif size(varargin{1}, 2) == 1

                if ismatrix(varargin{2}) && size(varargin{2}, 2) == 1
                    lonlat = [varargin{1}, varargin{2}];
                end

                parseStart = 3;

            end

    end

    if nargin >= parseStart
        p = inputParser;
        addOptional(p, 'Reducem', 0.5, ...
            @(x) isnumeric(x) && isscalar(x) && x > 0);
        addParameter(p, 'LonOrigin', 180, @isnumeric);
        addParameter(p, 'Inverse', false, @istruefalse);
        parse(p, varargin{parseStart:end});
        reducemFactor = p.Results.Reducem;
        lonOrigin = p.Results.LonOrigin;
        isInversed = p.Results.Inverse;
    else
        reducemFactor = 0.5;
        lonOrigin = 180;
        isInversed = true;
    end

    lat = lonlat(:, 2);
    lon = lonlat(:, 1);
    [lat, lon] = reducem(lat, lon, reducemFactor);

    if isInversed
        [lat, lon] = flatearthpoly(lat, lon, lonOrigin);
        worldBoundaryPoly = polyshape([lonOrigin - 180, -90; lonOrigin - 180, 90; lonOrigin + 180, 90; lonOrigin + 180, -90]);
        p = subtract(worldBoundaryPoly, polyshape([lon, lat]));
        p = simplify(p);
        lat = p.Vertices(:, 2);
        lon = p.Vertices(:, 1);
    end

    [lat, lon] = flatearthpoly(lat, lon, lonOrigin);
    [lat, lon] = ulmo.region.geometry.addanchors(lat, lon);
    p = geoshape(lat, lon, 'Geometry', 'polygon');
end

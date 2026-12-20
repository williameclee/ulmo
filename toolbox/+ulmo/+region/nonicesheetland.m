%% ulmo.region.nonicesheetland - Returns land outside the Greenland and Antarctic ice-sheet regions.
%
% Syntax
%   XY = ulmo.region.nonicesheetland(Upscale, Buffer)
%   [XY, polygon] = ulmo.region.nonicesheetland(__, 'Name', Value)
%   flag = ulmo.region.nonicesheetland('rotated')
%
% Input arguments
%   Upscale, Buffer, Latlim, MoreBuffers, LonOrigin - Common region options.
%       Defaults: 0, 0, [-90,90], {}, and 180 degrees respectively.
%       Positive Buffer expands the land mask and the Greenland exclusion.
%       Latlim clips the resulting land; it does not turn polar oceans into land.
%   ForceNew, SaveData, BeQuiet - Forwarded to ulmo.region.alloceans for its coastline cache.
%       Defaults: false, true, false. This function has no separate cache.
%
% Output arguments
%   XY - Closed longitude/latitude boundaries, separated by NaN; DOUBLE, N-by-2.
%   polygon - Planar POLYSHAPE in the requested longitude window.
%   flag - False: coordinates are already in their geographic orientation.
%
% Notes
%   Subtracts the ocean mask and buffered Greenland region from the globe.
%   Mountain glaciers and other land ice outside these regions remain included.
%
% See also
%   ulmo.GeoRegion, ulmo.region.alloceans, ulmo.region.icesheetPoly
%
% Created by
%   2026/10/01, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/20, En-Chi Lee (williameclee@gmail.com)

function varargout = nonicesheetland(varargin)
    if nargin == 1 && strcmpi(varargin{1}, 'rotated')
        varargout = {false};
        return
    end

    [upscale, latlim, buf, moreBuffers, lonOrigin, ~, forceNew, saveData, quiet] = ...
        parseoceaninputs(varargin, 'DefaultLonOrigin', 180, 'DefaultLatlim', [-90,90], 'DefaultMoreBuffers', {});
    world = polyshape(lonOrigin + [-180,180,180,-180], [-90,-90,90,90]);
    [~, ocean] = ulmo.region.alloceans('Upscale', upscale, 'Buffer', buf, ...
        'Latlim', [-90,90], 'MoreBuffers', moreBuffers, 'LonOrigin', lonOrigin, ...
        'ForceNew', forceNew, 'SaveData', saveData, 'BeQuiet', quiet > 0);
    polygon = subtract(world, ocean);
    greenland = ulmo.GeoRegion('greenland', 'Buffer', buf, 'Upscale', upscale);
    greenlandXY = greenland.Lonlat([]);
    polygon = subtract(polygon, geographicpolygon(greenlandXY, world));
    ais = translate(ulmo.region.icesheetPoly('AIS'), [lonOrigin-180,0]);
    polygon = subtract(polygon, ais);
    if isscalar(latlim)
        latlim = [-abs(latlim),abs(latlim)]; 
    end
    clip = polyshape(lonOrigin + [-180,180,180,-180], latlim([1,1,2,2]));
    polygon = intersect(polygon, clip);
    [lon,lat] = boundary(polygon);
    varargout = returncoastoutputs(nargout, [lon,lat], polygon);
end

function polygon = geographicpolygon(xy, world)
% Unwrap Greenland before planar clipping at the requested longitude seam.
    lon = rad2deg(unwrap(deg2rad(xy(:,1))));
    lat = xy(:,2);
    % Centre the unwrapped ring on the requested window before replication.
    centre = mean(world.Vertices(:,1));
    lon = lon + 360*round((centre-mean(lon,'omitmissing'))/360);
    base = polyshape(lon,lat);
    polygon = union(base,translate(base,[-360,0]));
    polygon = union(polygon,translate(base,[360,0]));
    polygon = intersect(polygon,world);
end

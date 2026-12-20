%% BUFFERCOAST - Expands each GSHHS land outline on the sphere.
%
% Input arguments
%   lonlat - Vertices in degrees with columns [longitude, latitude].
%       Rows of NaNs separate the outlines.
%   width - Outward buffer width in degrees of arc.
%
% Output arguments
%   lonlat - Buffered outlines in the original geographical coordinates.

function lonlat = buffercoast(lonlat, width)
    arguments (Input)
        lonlat (:, 2) double
        width (1, 1) double
    end

    outlines = ulmo.region.geometry.splitxy(lonlat);
    for iOutline = 1:numel(outlines)
        lon = outlines{iOutline}(:, 1);
        lat = outlines{iOutline}(:, 2);
        polar = any(lat == -90);
        if polar
            % Remove the artificial closure at the South Pole and rotate
            % Antarctica away from the pole before applying the buffer.
            keep = lat ~= -90;
            [lon, lat] = rotateCoast(lon(keep), lat(keep), 45);
            if lon(1) ~= lon(end) || lat(1) ~= lat(end)
                lon = lon([1:end, 1]);
                lat = lat([1:end, 1]);
            end
        end

        [lat, lon] = bufferm(lat, lon, width, "outPlusInterior");
        if polar
            [lon, lat] = rotateCoast(lon, lat, -45);
        end
        [lat, lon] = flatearthpoly(lat, lon);
        outlines{iOutline} = [lon(:), lat(:)];
    end
    lonlat = ulmo.region.geometry.joinxy(outlines);
end

function [lon, lat] = rotateCoast(lon, lat, angle)
    % Rotate about the y-axis from positive x towards positive z.
    theta = deg2rad(angle);
    rotation = [cos(theta), 0, -sin(theta); 0, 1, 0; sin(theta), 0, cos(theta)];
    [x, y, z] = sph2cart(deg2rad(lon), deg2rad(lat), 1);
    xyz = rotation * [x(:), y(:), z(:)]';
    [lon, lat] = cart2sph(xyz(1, :)', xyz(2, :)', xyz(3, :)');
    lon = rad2deg(lon);
    lat = rad2deg(lat);
end

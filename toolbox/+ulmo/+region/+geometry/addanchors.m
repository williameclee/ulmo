%% ulmo.region.geometry.addanchors - Adds vertices to long, nearly horizontal or vertical segments.
% Interpolates a segment when one coordinate changes by more than 5 degrees
% and the other by at most 1 degree. Rows of NaNs separate segments.
%
% Syntax
%   p = ulmo.region.geometry.addanchors(p)
%   xy = ulmo.region.geometry.addanchors(xy)
%   xy = ulmo.region.geometry.addanchors(lon, lat)
%   [lon, lat] = ulmo.region.geometry.addanchors(__)
%   ulmo.region.geometry.addanchors(__)
%
% Input arguments
%   p - Polygon specified as a polyshape.
%   xy - Longitude and latitude pairs in degrees.
%       Size: (n, 2) or (2, n). Each row is a point for a 2-by-2 matrix.
%   lon, lat - Longitude and latitude vectors of equal length in degrees.
%
% Output arguments
%   p - Polygon with the additional vertices.
%   xy - Longitude and latitude pairs with the additional vertices.
%       Size: (m, 2).
%   lon, lat - Longitude and latitude columns.
%       Size: (m, 1) each.
%
% Notes
%   With no output arguments, plots the curve if vertices were added.
%   This function was originally part of the slepian_ulmo package.
%
% See also
%   ulmo.region.geometry.closecoastline, ulmo.plot.plotqdm
%
% Last modified
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function varargout = addanchors(varargin)
    isPoly = false;

    if nargin == 1

        if isa(varargin{1}, 'polyshape')
            isPoly = true;
            p = varargin{1};
            lonlat = p.Vertices;
            lonlat = ulmo.region.geometry.closecoastline(lonlat);
            lon = lonlat(:, 1);
            lat = lonlat(:, 2);
        elseif size(varargin{1}, 2) == 2
            lon = varargin{1}(:, 1);
            lat = varargin{1}(:, 2);
        elseif size(varargin{1}, 1) == 2
            lon = varargin{1}(1, :);
            lat = varargin{1}(2, :);
        else
            error('Invalid input argument');
        end

    elseif nargin == 2
        lon = varargin{1};
        lat = varargin{2};
    else
        error('Invalid number of input arguments')
    end

    lon = lon(:);
    lat = lat(:);

    maxSep = 5;
    tol = 1;

    diffLat = abs(diff(lat));
    diffLon = abs(diff(lon));

    needsAnchor = find( ...
        (diffLat > maxSep & diffLon <= tol) | ...
        (diffLon > maxSep & diffLat <= tol));
    difLength = max(diffLat(needsAnchor), diffLon(needsAnchor));

    lata = lat;
    lona = lon;

    if isempty(needsAnchor)

        if nargout == 1

            if isPoly
                varargout = {p};
            else
                varargout = {[lon, lat]};
            end

        else
            varargout = {lon, lat};
        end

        return
    end

    for i = length(needsAnchor):-1:1
        latInterp = interp1([0, 1], ...
            [lata(needsAnchor(i)), lata(needsAnchor(i) + 1)], ...
            linspace(0, 1, round(difLength(i) / tol)));
        lata = [lata(1:needsAnchor(i) - 1); latInterp'; lata(needsAnchor(i) + 1:end)];
        lonInterp = interp1([0, 1], ...
            [lona(needsAnchor(i)), lona(needsAnchor(i) + 1)], ...
            linspace(0, 1, round(difLength(i) / tol)));
        lona = [lona(1:needsAnchor(i) - 1); lonInterp'; lona(needsAnchor(i) + 1:end)];
    end

    if nargout == 0
        figName = sprintf('Polygon with more anchors (%s)', upper(mfilename));
        figure(998)
        set(gcf, 'Name', figName, 'NumberTitle', 'off')
        clf
        ulmo.plot.plotqdm(lona, lata)
        hold on
        plot(lona, lata, 'k.-')
        hold off
    elseif nargout == 1

        if isPoly
            varargout = {polyshape(lona, lata, "Simplify", false)};
        else
            varargout = {[lona, lata]};
        end

    else
        varargout = {lona, lata};
    end

end

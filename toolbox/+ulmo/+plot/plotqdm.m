%% PLOTQDM - Plots a geographical outline on Cartesian axes.
%
% Syntax
%   ulmo.plot.plotqdm(region)
%   ulmo.plot.plotqdm(lon, lat)
%   ulmo.plot.plotqdm(__, lineSpec)
%   ulmo.plot.plotqdm(__, 'Name', value)
%   ax = ulmo.plot.plotqdm(__)
%
% Input arguments
%   region - An ulmo.region.GeoRegion, a polyshape or a matrix of
%       longitude and latitude coordinates in degrees. Supply one point
%       per row (N-by-2) or per column (2-by-N). For a 2-by-2 matrix,
%       each row defines a point.
%   lon, lat - Longitude and latitude vectors of the same size in degrees.
%   lineSpec (optional) - Line style, marker and colour. Additional
%       name-value arguments are passed to plot.
%
% Output arguments
%   ax - Handle to the axes containing the outline.
%
% See also
%   ulmo.plot.formatlonticks, ulmo.plot.formatlatticks, ulmo.region.GeoRegion
%
% Last modified
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function h = plotqdm(varargin)
[lon, lat, Inputs] = parselonlatinputs(varargin{:});

lon = lon - floor(min(lon) / 360) * 360;

xLim = [min(lon), max(lon)];
if max(lon) - min(lon) ~= 360
    xLim = xLim + [-5, 5];
end

yLim = [min(lat), max(lat)] + [-5, 5];
yLim = min(max(yLim, -90), 90);

%% Plotting
plot(lon, lat, Inputs{:})
axis equal
axis tight
grid on

xlim(xLim)
ylim(yLim)

ulmo.plot.formatlonticks()
ulmo.plot.formatlatticks()

set(gca, 'Box', 'on', 'Layer', 'top')

if nargout == 0
    return
end

h = gca;
end

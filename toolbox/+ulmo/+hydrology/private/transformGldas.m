%% TRANSFORMGLDAS - Computes spherical harmonic coefficients of GLDAS surface load.
% Each native cell has constant load. Masked cells and the area south of
% 60°S contribute zero. An all-NaN grid retains NaN coefficients.
%
% Syntax
%   gldasPlmt = transformGldas(gldas, lon, lat, Lmax)
%
% Input arguments
%   gldas - Native Noah surface load in longitude, latitude, time order.
%       Size: (360, 150, nTimes).
%       Unit: kg/m^2.
%   lon - Cell centres from -179.5 to 179.5 degrees east at 1-degree intervals.
%   lat - Cell centres from -59.5 to 89.5 degrees north at 1-degree intervals.
%   Lmax - Maximum spherical harmonic degree from 0 to 179.
%
% Output arguments
%   gldasPlmt - Degree, order, cosine and sine coefficients, including degree zero.
%       Size: (nTimes, addmup(Lmax), 4).
%       Coefficient unit: kg/m^2.
%
% See also
%   ulmo.hydrology.gldas2lonlatt
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function gldasShlmcs = transformGldas(gldas, lon, lat, Lmax)

arguments (Input)
    gldas (:, :, :) double
    lon (:, 1) double
    lat (1, :) double
    Lmax (1, 1) double {mustBeInteger, mustBeNonnegative, mustBeLessThan(Lmax, 180)}
end

assert(isequal(size(gldas, [1, 2]), [360, 150]) && ...
    numel(lon) == 360 && numel(lat) == 150 && ...
    all(abs(lon - (-179.5:179.5).') < 1e-6) && all(abs(lat - (-59.5:89.5)) < 1e-6), ...
    'ULMO:transformGldas:Grid', 'Expected the native 1-degree GLDAS Noah grid.');

% Keep the degree and order labels even when an epoch has no coverage
[shOrders, ~, ~, shlmcsTemplate] = addmon(Lmax);
shlmcsTemplate(:, 3:4) = NaN;
nTimes = size(gldas, 3);
gldasShlmcs = repmat(permute(shlmcsTemplate, [3, 1, 2]), nTimes, 1, 1);

% Sample each latitude band at 0.25 degrees for Simpson integration.
samplePerDegree = 4;
latSamples = 90:-1 / samplePerDegree:-90;
cellIdxs = min(floor((0:numel(latSamples) - 1) / samplePerDegree) + 1, 180);
boundaryRows = 1 + samplePerDegree:samplePerDegree:numel(latSamples) - 1;
boundaryCells = cellIdxs(boundaryRows);

% Shift the longitude origin to 0.5°E and integrate over each 1-degree cell.
lonCorrection = exp(-1i * shOrders * deg2rad(0.5)) .* sinc(shOrders / 360);
for iTime = 1:nTimes
    field = gldas(:, :, iTime);
    masked = isnan(field);
    if all(masked, 'all')
        continue
    end
    field(masked) = 0;

    % xyz2plm expects north-to-south rows and a repeated first longitude.
    nativeCells = field([181:360, 1:181], end:-1:1).';
    globalCells = [nativeCells; zeros(30, size(nativeCells, 2))];
    samples = globalCells(cellIdxs, :);
    % Average both sides of each shared boundary, including 60°S.
    samples(boundaryRows, :) = (globalCells(boundaryCells - 1, :) + globalCells(boundaryCells, :)) / 2;

    lmcosi = xyz2plm(samples, Lmax, 'simpson', latSamples);
    corrected = complex(lmcosi(:, 3), -lmcosi(:, 4)) .* lonCorrection;
    gldasShlmcs(iTime, :, 3) = real(corrected).';
    gldasShlmcs(iTime, :, 4) = -imag(corrected).';
end
end

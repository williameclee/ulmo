%% COMPUTEGRIDKERNEL - Computes the localisation kernel by grid integration.
%
% Input arguments
%   region - Resolved concentration region from ulmo.slepian.kernelcp.
%   L - Maximum spherical harmonic degree.
%   patchParameters - Angles for a parameterised patch, otherwise empty.
%       Unit: radians.
%   rotateBack - Whether to apply the grid-specific rotation.
%
% Output arguments
%   Kernel - Localisation kernel in signed order 0, -1, 1, ... for each degree.
%       Size: ((L+1)^2, (L+1)^2).
%
% See also
%   ulmo.slepian.kernelcp
%
% Created by
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

function Kernel = computeGridKernel(region, L, patchParameters, rotateBack)
[~, ~, ~, ~, ~, mzo] = addmon(L);
dimK = (L + 1) ^ 2;
Kernel = NaN(dimK, dimK);

oversampling = 2 ^ 5;
degres = 180 / sqrt(L * (L + 1)) / oversampling;
[~, ~, mask, lon, lat] = geoboxcap(L, region, MeshSize=degres);

wbar = waitbar(0, 'KERNELCP: Loop over all degrees and orders', ...
    "Name", "KERNELCP", "CreateCancelBtn", 'setappdata(gcbf,''canceling'',1)');
cleanup = onCleanup(@() deleteWaitbar(wbar));

for l = 0:L
    if getappdata(wbar, 'canceling')
        error('ULMO:ProcessCancelledByUser', 'Kernel computation cancelled');
    end

    % Convert the harmonics to the 4-pi normalisation used by XYZ2PLM
    yPlus = ylm(l, 0:l, deg2rad(90 - lat), deg2rad(lon)) * 2 * sqrt(pi);
    yMinus = ylm(l, -1:-1:-l, deg2rad(90 - lat), deg2rad(lon)) * 2 * sqrt(pi);

    for m = 0:l
        waitbar((addmup(l) + m) / addmup(L), wbar);

        % Reorder the masked coefficients into kernel columns
        % For m > 0, the row for -m immediately precedes the row for m
        lmcosiPlus = xyz2plm((-1) ^ m * yPlus(:, :, m + 1) .* mask, L);
        posm = addmoff(l - 1) + 2 * m + 1;
        Kernel(posm, :) = lmcosiPlus(2 * size(lmcosiPlus, 1) + mzo)';

        if m > 0
            lmcosiMinus = xyz2plm((-1) ^ m * yMinus(:, :, m) .* mask, L);
            Kernel(posm - 1, :) = lmcosiMinus(2 * size(lmcosiMinus, 1) + mzo)';
        end
    end
end

if rotateBack
    disp(' ')
    disp('The input coordinates were rotated. Kernel will be unrotated,')
    disp('so its eigenfunctions will show up in the right place')
    disp(' ')
    if isa(region, 'ulmo.region.GeoRegion')
        [~, lonc, latc] = region.Lonlat;
    else
        [~, lonc, latc] = feval(ulmo.region.regionFuncName(region), patchParameters);
    end

    Kernel = klmlmp2rot(Kernel, lonc, latc);
end
end

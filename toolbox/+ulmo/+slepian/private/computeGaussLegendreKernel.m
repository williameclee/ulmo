%% COMPUTEGAUSSLEGENDREKERNEL - Computes the localisation kernel by Gauss-Legendre quadrature.
%
% Input arguments
%   region - Resolved concentration region from ulmo.slepian.kernelcp.
%   L - Maximum spherical harmonic degree.
%   patchParameters - Angles for a parameterised patch, otherwise empty.
%       Unit: radians.
%   quadratureDegree - Polynomial degree for the quadrature.
%   saveData - Whether to save the quadrature weights and nodes.
%
% Output arguments
%   Kernel - Localisation kernel in signed order 0, -1, 1, ... for each degree.
%       Size: ((L+1)^2, (L+1)^2).
%   XY - Boundary longitudes and latitudes in the integration orientation.
%       Size: (nVtx, 2).
%       Unit: degrees.
%   shDegree, shOrder - Degree and signed order of each kernel mode.
%       Size: ((L+1)^2, 1).
%   nNodes - Number of quadrature nodes.
%
% Output files
%   gausslegendrecof.mat
%   w, x, N - Quadrature weights, nodes and node count.
%
% See also
%   ulmo.slepian.kernelcp
%
% Created by
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

function [Kernel, XY, shDegree, shOrder, nNodes] = computeGaussLegendreKernel( ...
    region, L, patchParameters, quadratureDegree, saveData)

[XY, thN, thS] = resolveBoundary(region, patchParameters);

[orders, ~, ~, ~, ~, ~, shOrder, shDegree] = addmon(L);
dimK = (L + 1) ^ 2;
Kernel = NaN(dimK, dimK);

% Use the same nodes in cos(colatitude) for all pairs of modes
interval = cos([thS, thN]);
[w, x, N] = gausslegendrecof(quadratureDegree, [], interval);
nNodes = N;
if saveData
    save(fullfile(getenv('IFILES'), 'gausslegendrecof.mat'), 'w', 'x', 'N')
end

% Each degree contributes one column per nonnegative order
Xlm = NaN(length(x), length(orders));
offset = 0;
for l = 0:L
    Xlm(:, offset + 1:offset + l + 1) = ...
        (legendre(l, x(:)', 'sch') * sqrt(2 * l + 1))';
    offset = offset + l + 1;
end

% A geographical boundary can give several longitude intervals per node
if strcmp(region, 'patch')
    th0 = patchParameters(1);
    ph0 = patchParameters(2);
    thR = patchParameters(3);
    lonIntervals = dphpatch(acos(x), thR, th0, ph0);
elseif strcmp(region, 'sqpatch')
    phW = patchParameters(3);
    phE = patchParameters(4);
    lonIntervals = repmat([phW, phE], length(x), 1);
else
    lonIntervals = dphregion(acosd(x), [], XY);
    lonIntervals = deg2rad(lonIntervals);
end

% Integrate the upper triangle and assign one complete row per iteration
parfor iRow = 1:dimK
    l1 = shDegree(iRow);
    m1 = shOrder(iRow);
    iPair = 0;
    lonIntegrals = NaN(length(x), dimK - iRow + 1);
    absL1 = abs(l1);
    absM1 = abs(m1);
    pos1 = 1/2 * absL1 ^ 2 + 1/2 * absL1 + absM1 + 1;
    legendreProducts = 0;

    for iCol = iRow:dimK
        l2 = shDegree(iCol);
        m2 = shOrder(iCol);
        absL2 = abs(l2);
        absM2 = abs(m2);
        pos2 = 1/2 * absL2 ^ 2 + 1/2 * absL2 + absM2 + 1;
        iPair = iPair + 1;
        legendreProducts(1:length(x), iPair) = Xlm(:, pos1) .* Xlm(:, pos2);

        % Positive orders use sine, zero and negative orders use cosine
        if m1 > 0 && m2 > 0
            lonIntegrals(:, iPair) = sinsin(acos(x), m1, m2, lonIntervals);
        elseif m1 <= 0 && m2 <= 0
            lonIntegrals(:, iPair) = coscos(acos(x), m1, m2, lonIntervals);
        elseif m1 > 0 && m2 <= 0
            lonIntegrals(:, iPair) = sincos(acos(x), m1, m2, lonIntervals);
        elseif m1 <= 0 && m2 > 0
            lonIntegrals(:, iPair) = sincos(acos(x), m2, m1, lonIntervals);
        end
    end

    row = w(:)' * (legendreProducts .* lonIntegrals);
    Kernel(iRow, :) = [zeros(1, iRow - 1), row];
end

Kernel = Kernel + Kernel' - eye(size(Kernel)) .* Kernel;

% Check the patch area before converting it to a fraction of the sphere
if strcmp(region, 'patch') || strcmp(region, 'sqpatch')
    if strcmp(region, 'patch')
        patchArea = 2 * pi * (1 - cos(thR));
    else
        patchArea = (cos(thN) - cos(thS)) * (phE - phW);
    end
    relativeError = abs(patchArea - Kernel(1)) / patchArea;
    if relativeError * 100 > 1
        error('Something wrong with the area element: radians/degrees ?')
    end
end

Kernel = Kernel / (4 * pi);
end

%% Subfunctions
function [XY, thN, thS] = resolveBoundary(region, patchParameters)
% The boundary uses degrees and the colatitude limits use radians
if strcmp(region, 'patch')
    th0 = patchParameters(1);
    ph0 = patchParameters(2);
    thR = patchParameters(3);
    [lon, lat] = caploc(rad2deg([ph0, pi / 2 - th0]), rad2deg(thR), 100, 1);
    thN = th0 - thR;
    thS = th0 + thR;
    XY = [lon, lat];
elseif strcmp(region, 'sqpatch')
    thN = patchParameters(1);
    thS = patchParameters(2);
    phW = patchParameters(3);
    phE = patchParameters(4);
    XY = rad2deg( ...
        [phW, pi / 2 - thN; phW, pi / 2 - thS; phE, pi / 2 - thS; ...
        phE, pi / 2 - thN; phW, pi / 2 - thN]);
else
    if isnumeric(region)
        XY = region;
    else
        try
            XY = region.Lonlat;
        catch
            XY = feval(ulmo.region.regionFuncName(region.Name), region.Upscale, region.Buffer);
        end
    end

    thN = deg2rad(90 - max(XY(:, 2)));
    thS = deg2rad(90 - min(XY(:, 2)));
end
end

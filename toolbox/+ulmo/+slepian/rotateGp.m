%% ROTATEGP - Rotates Slepian modes into geographical coordinates.
%
% Syntax
%   rotatedG = ulmo.slepian.rotateGp(G, lonc, latc)
%   rotatedG = ulmo.slepian.rotateGp(__, SaveData=false)
%
% Input arguments
%   G - Real spherical harmonic coefficients in glmalpha_new row order.
%       Size: ((L + 1)^2, number of modes), where L is the maximum degree.
%   lonc - Rotation angle returned by the region function for the z axis.
%       Unit: degrees.
%   latc - Rotation angle returned by the region function for the y axis.
%       Unit: degrees.
%   SaveData (name-value) - Whether to save missing Wigner rotation matrices.
%       Default: true. When false, a missing matrix is computed in memory.
%
% Output arguments
%   rotatedG - Rotated coefficients with the same row and column order as G.
%
% Notes
%   Uses the rotateGp convention from slepian_alpha (C. Harig and F. J. Simons).
%   The Euler angles passed to plm2rot are [-lonc, latc, 0].
%
% See also
%   GLMALPHA_NEW

function rotatedG = rotateGp(G, lonc, latc, options)
    arguments (Input)
        G (:, :) double {mustBeReal}
        lonc (1, 1) double {mustBeReal, mustBeFinite}
        latc (1, 1) double {mustBeReal, mustBeFinite}
        options.SaveData (1, 1) logical = true
    end

    maxDegree = sqrt(size(G, 1)) - 1;
    if maxDegree < 0 || maxDegree ~= fix(maxDegree)
        error('ULMO:rotateGp:InvalidBasisSize', ...
            'The number of harmonic rows must equal (L + 1)^2 for a non-negative integer L.');
    end
    rotatedG = G;
    if isempty(G) || maxDegree == 0 || (lonc == 0 && latc == 0)
        return
    end

    [~, ~, ~, lmcosi, ~, ~, ~, ~, ~, rowOrder] = addmon(maxDegree);
    % Offset into the cosine and sine columns of [degree, order, cosine, sine].
    coeffIndices = 2 * size(lmcosi, 1) + rowOrder;
    cacheName = sprintf('dlmb-%03d.mat', maxDegree);
    % Only the client may create the cache before workers start reading it.
    rotatedG(:, 1) = rotateMode(G(:, 1), lmcosi, coeffIndices, lonc, latc, cacheName, options.SaveData);
    parfor iMode = 2:size(G, 2)
        rotatedG(:, iMode) = rotateMode(G(:, iMode), lmcosi, coeffIndices, lonc, latc, cacheName, false);
    end
end

function rotated = rotateMode(mode, lmcosi, coeffIndices, lonc, latc, cacheName, saveData)
    cacheFolder = fullfile(getenv('IFILES'), 'DLMB');
    if saveData && ~isfolder(cacheFolder)
        mkdir(cacheFolder);
    end
    lmcosi(coeffIndices) = mode;
    if saveData || isfile(fullfile(cacheFolder, cacheName))
        lmcosi = plm2rot(lmcosi, -lonc, latc, 0);
    else
        % Blanco changes the warning settings and prints a timing for each mode.
        warningState = warning;
        restoreWarnings = onCleanup(@() warning(warningState));
        [~, lmcosi] = evalc('plm2rot(lmcosi, -lonc, latc, 0, ''blanco'')');
    end
    rotated = lmcosi(coeffIndices);
end

%% ROTATEGP - Rotates Slepian modes into geographical coordinates.
%
% Syntax
%   rotatedG = ulmo.slepian.rotateGp(G, lonc, latc)
%
% Input arguments
%   G - Real spherical harmonic coefficients in glmalpha_new row order.
%       Size: ((L + 1)^2, number of modes), where L is the maximum degree.
%   lonc - Rotation angle returned by the region function for the z axis.
%       Unit: degrees.
%   latc - Rotation angle returned by the region function for the y axis.
%       Unit: degrees.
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

function rotatedG = rotateGp(G, lonc, latc)
    arguments (Input)
        G (:, :) double {mustBeReal}
        lonc (1, 1) double {mustBeReal, mustBeFinite}
        latc (1, 1) double {mustBeReal, mustBeFinite}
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
    % Run the first mode on the client, as in the upstream rotateGp.
    rotatedG(:, 1) = rotateMode(G(:, 1), lmcosi, coeffIndices, lonc, latc);
    parfor iMode = 2:size(G, 2)
        rotatedG(:, iMode) = rotateMode(G(:, iMode), lmcosi, coeffIndices, lonc, latc);
    end
end

function rotated = rotateMode(mode, lmcosi, coeffIndices, lonc, latc)
    lmcosi(coeffIndices) = mode;
    lmcosi = plm2rot(lmcosi, -lonc, latc, 0);
    rotated = lmcosi(coeffIndices);
end

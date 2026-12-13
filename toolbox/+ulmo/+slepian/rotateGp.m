%% ROTATEGP - Rotates Slepian modes into geographical coordinates.
%
% Syntax
%   Grot = ulmo.slepian.rotateGp(G, lonc, latc)
%   Grot = ulmo.slepian.rotateGp(__, SaveData=false)
%
% Input arguments
%   G - Slepian basis matrix.
%   lonc - Rotation angle for the z axis.
%       Unit: degrees.
%   latc - Rotation angle for the y axis.
%       Unit: degrees.
%   SaveData (name-value) - Whether to save missing Wigner rotation matrices.
%       Default option: true. 
%
% Output arguments
%   Grot - Rotated Slepian basis matrix.
%
% Notes
%   The Euler angles passed to plm2rot are [-lonc, latc, 0].
%
% See also
%   GLMALPHA_NEW
%
% Last modified
%   2026/12/13, En-Chi Lee (williameclee@gmail.com)
%   2016/06/24, Chris Harig (charig@princeton.edu)
%   2012/07/13, FJ Simons (fjsimons@alum.mit.edu)

function Grot = rotateGp(G, lonc, latc, options)

    arguments (Input)
        G (:, :) double {mustBeReal}
        lonc (1, 1) double {mustBeReal, mustBeFinite}
        latc (1, 1) double {mustBeReal, mustBeFinite}
        options.SaveData (1, 1) logical = true
    end

    arguments (Output)
        Grot (:, :) double {mustBeReal}
    end

    maxDegree = sqrt(size(G, 1)) - 1;

    if maxDegree < 0 || maxDegree ~= fix(maxDegree)
        error('ULMO:rotateGp:InvalidBasisSize', ...
        'The number of harmonic rows must equal (L + 1)^2 for a non-negative integer L.');
    end

    Grot = G;

    if isempty(G) || maxDegree == 0 || (lonc == 0 && latc == 0)
        return
    end

    [~, ~, ~, lmcosi, ~, ~, ~, ~, ~, rowOrder] = addmon(maxDegree);
    % Offset into the cosine and sine columns of [degree, order, cosine, sine].
    coeffIdxs = 2 * size(lmcosi, 1) + rowOrder;
    cacheName = sprintf('dlmb-%03d.mat', maxDegree);
    % Only the client may create the cache before workers start reading it.
    Grot(:, 1) = rotateMode(G(:, 1), lmcosi, coeffIdxs, lonc, latc, cacheName, options.SaveData);

    parfor iMode = 2:size(G, 2)
        Grot(:, iMode) = rotateMode(G(:, iMode), lmcosi, coeffIdxs, lonc, latc, cacheName, false);
    end

end

function rotated = rotateMode(mode, lmcosi, coeffIdxs, lonc, latc, cacheName, saveData)
    dataFolder = fullfile(getenv('IFILES'), 'DLMB');

    if saveData && ~isfolder(dataFolder)
        mkdir(dataFolder);
    end

    lmcosi(coeffIdxs) = mode;

    if saveData || isfile(fullfile(dataFolder, cacheName))
        lmcosi = plm2rot(lmcosi, -lonc, latc, 0);
    else
        % Blanco changes the process warning settings.
        warningState = warning;
        restoreWarnings = onCleanup(@() warning(warningState));
        lmcosi = plm2rot(lmcosi, -lonc, latc, 0, 'blanco');
    end

    rotated = lmcosi(coeffIdxs);
end

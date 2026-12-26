%% ROTATEGP - Rotates the spherical harmonic coefficients of Slepian modes.
%
% Syntax
%   Grot = ulmo.slepian.rotateGp(G, [alpha, beta, gamma])
%   Grot = ulmo.slepian.rotateGp(__, SaveData=false)
%
% Input arguments
%   G - Slepian basis to rotate.
%       Each column represents one mode of a full or truncated basis.
%       Size: ((L+1)^2, nModes).
%   angles - Euler angles for the rotation.
%       Supply [alpha, beta, gamma] for active rotations about the fixed
%       z, y and z axes, in that order.
%       The signs follow PLM2ROT.
%       Size: (1, 3).
%       Unit: degrees.
%   SaveData (name-value) - Whether to save missing Wigner rotation matrices.
%       Default option: true.
%
% Output arguments
%   Grot - Rotated Slepian basis.
%       Size: same as G.
%
% See also
%   ulmo.slepian.glmalpha
%
% Last modified
%   2026/12/16, En-Chi Lee (williameclee@gmail.com)
%   2016/06/24, Chris Harig (charig@princeton.edu)
%   2012/07/13, FJ Simons (fjsimons@alum.mit.edu)

function Grot = rotateGp(G, angles, options)

    arguments (Input)
        G (:, :) double {mustBeReal}
        angles (1, :) {mustBeNumeric, mustBeReal, mustBeFinite}
        options.SaveData (1, 1) logical = true
    end

    arguments (Output)
        Grot (:, :) double {mustBeReal}
    end

    % A fixed (1, 3) argument size would expand a scalar to three angles.
    if numel(angles) ~= 3
        error('ULMO:rotateGp:InvalidAngles', ...
        'Supply the three Euler angles [alpha, beta, gamma] in degrees.');
    end

    angles = double(angles);
    maxDegree = sqrt(size(G, 1)) - 1;

    if maxDegree < 0 || maxDegree ~= fix(maxDegree)
        error('ULMO:rotateGp:InvalidBasisSize', ...
        'The number of harmonic rows must equal (L + 1)^2 for a non-negative integer L.');
    end

    Grot = G;

    if isempty(G) || maxDegree == 0 || all(angles == 0)
        return
    end

    [~, ~, ~, lmcosi, ~, ~, ~, ~, ~, rowOrder] = addmon(maxDegree);
    % Offset into the cosine and sine columns of [degree, order, cosine, sine].
    coeffIdxs = 2 * size(lmcosi, 1) + rowOrder;
    cacheName = sprintf('dlmb-%03d.mat', maxDegree);
    % Only the client may create the cache before workers start reading it.
    Grot(:, 1) = rotateMode(G(:, 1), lmcosi, coeffIdxs, angles, cacheName, options.SaveData);

    parfor iMode = 2:size(G, 2)
        Grot(:, iMode) = rotateMode(G(:, iMode), lmcosi, coeffIdxs, angles, cacheName, false);
    end

end

function rotated = rotateMode(mode, lmcosi, coeffIdxs, angles, cacheName, saveData)
    dataFolder = fullfile(getenv('IFILES'), 'DLMB');

    if saveData && ~isfolder(dataFolder)
        mkdir(dataFolder);
    end

    lmcosi(coeffIdxs) = mode;

    if saveData || isfile(fullfile(dataFolder, cacheName))
        lmcosi = plm2rot(lmcosi, angles(1), angles(2), angles(3));
    else
        % Blanco changes the process warning settings.
        warningState = warning;
        restoreWarnings = onCleanup(@() warning(warningState));
        lmcosi = plm2rot(lmcosi, angles(1), angles(2), angles(3), 'blanco');
    end

    rotated = lmcosi(coeffIdxs);
end

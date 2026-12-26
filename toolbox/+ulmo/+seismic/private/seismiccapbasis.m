%% SEISMICCAPBASIS - Constructs a retained Slepian basis for an epicentral cap.
%
% Syntax
%   GVN = seismiccapbasis(epicentre, radius, L)
%   GVN = seismiccapbasis(epicentre, radius, L, Truncation=4, SaveData=false)
%
% Input arguments
%   epicentre - [longitude, latitude] in degrees.
%   radius - Cap radius in degrees, including both land and ocean.
%   L - Maximum harmonic degree, at least 2. The basis uses degrees 2:L.
%   Truncation (name-value) - Positive integer number of Slepian modes to retain.
%       Default count: max(1, round(N)), bounded by the cap basis size.
%   SaveData (name-value) - Whether to save the polar basis and rotation matrices.
%       Default flag: true.
%
% Output arguments
%   GVN - {G, V, N}, with G in ADDMOUT order and descending concentrations.
%       Only retained columns are rotated; their order and signs are kept.
%
% See also
%   prepareslepianbasis, ulmo.slepian.glmalpha, ulmo.slepian.rotateGp
%
% Created by
%   2026/12/16, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/26, En-Chi Lee (williameclee@gmail.com)

function GVN = seismiccapbasis(epicentre, radius, L, options)

    arguments (Input)
        epicentre (1, 2) double {mustBeFinite, mustBeReal}
        radius (1, 1) double {mustBePositive, mustBeLessThanOrEqual(radius, 180)}
        L (1, 1) double {mustBeFinite, mustBeInteger, mustBeGreaterThanOrEqual(L, 2)}
        options.Truncation (1, 1) double {mustBeInteger, mustBePositive, mustBeFinite}
        options.SaveData (1, 1) logical = true
    end

    [G, V, ~, ~, N] = ulmo.slepian.glmalpha(...
        radius, [2, L], SaveData = options.SaveData, BeQuiet = true);
    [V, order] = sort(V(:), 'descend');

    if ~isfield(options, 'Truncation')
        options.Truncation = min(size(G, 2), max(1, round(N)));
    end

    GVN = prepareslepianbasis(radius, L, options.Truncation, {G(:, order), V, N});
    GVN{1} = ulmo.slepian.rotateGp(GVN{1}, [0, epicentre(2) - 90, -epicentre(1)], SaveData = options.SaveData);
end

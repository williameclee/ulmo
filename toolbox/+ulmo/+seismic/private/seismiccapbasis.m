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
%   Truncation (name-value) - Number of leading Slepian modes to retain.
%       Specify a positive integer, "all" or "Shannon". The latter rounds
%       the Shannon number for degrees 2 to L and retains at least one mode.
%       Default selection: "Shannon".
%   SaveData (name-value) - Whether to save the polar basis and rotation matrices.
%       Default flag: true.
%
% Output arguments
%   GVN - {G, V, N}, with G in ADDMOUT order and descending concentrations.
%       Only retained columns are rotated; their order and signs are kept.
%
% See also
%   ulmo.slepian.glmalpha, ulmo.slepian.rotateGp
%
% Created by
%   2026/12/16, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

function GVN = seismiccapbasis(epicentre, radius, L, options)

    arguments (Input)
        epicentre (1, 2) double {mustBeFinite, mustBeReal}
        radius (1, 1) double {mustBePositive, mustBeLessThanOrEqual(radius, 180)}
        L (1, 1) double {mustBeFinite, mustBeInteger, mustBeGreaterThanOrEqual(L, 2)}
        options.Truncation {ulmo.slepian.mustBeTruncation} = "Shannon"
        options.SaveData (1, 1) logical = true
    end

    [G, V, ~, ~, N] = ulmo.slepian.glmalpha(radius, [2, L], ...
        Truncation = options.Truncation, SaveData = options.SaveData, BeQuiet = true);
    G = ulmo.slepian.rotateGp(G, [0, epicentre(2) - 90, -epicentre(1)], SaveData = options.SaveData);
    GVN = {G, V(:), N};
end

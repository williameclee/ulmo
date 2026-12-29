%% PREPARECAPBASIS - Constructs a retained Slepian basis for an epicentral cap.
%
% Syntax
%   GVN = ulmo.seismic.processing.prepareCapBasis(epicentre, radius, L)
%   GVN = ulmo.seismic.processing.prepareCapBasis(epicentre, radius, L, ...
%       Truncation = 4, SaveData = false)
%
% Input arguments
%   epicentre - Centre of the cap in [longitude, latitude] order.
%       Size: (1, 2).
%       Unit: degree.
%   radius - Radius of the cap, which includes both land and ocean.
%       Unit: degree.
%   L - Maximum spherical harmonic degree. The basis uses degrees 2 through L.
%   Truncation (name-value) - Number of leading Slepian modes to retain.
%       Specify a positive integer, "all" or "Shannon". The latter rounds
%       the Shannon number for degrees 2 to L and retains at least one mode.
%       Default selection: "Shannon".
%   SaveData (name-value) - Whether to save the polar basis and rotation matrices.
%       Default flag: true.
%
% Output arguments
%   GVN - Cell array {G, V, N}.
%       Each column of G gives the spherical harmonic coefficients of one
%       retained Slepian mode. Rows follow ADDMOUT order. Degrees 0 and 1 are zero.
%       Size of G: ((L+1)^2, nModes).
%       V contains the corresponding concentration eigenvalues in descending order.
%       Size of V: (nModes, 1).
%       N is the Shannon number for all modes of degrees 2 through L.
%
% Notes
%   Only retained modes are rotated. Rotation preserves their order and signs.
%
% See also
%   ulmo.seismic.grace2seismic, ulmo.slepian.glmalpha, ulmo.slepian.rotateGp
%
% Created by
%   2026/12/16, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

function GVN = prepareCapBasis(epicentre, radius, L, options)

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

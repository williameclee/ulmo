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
%       Specify a positive integer, "all", "Shannon" or "Shannon+ties".
%       "Shannon+ties" includes all modes tied at the rounded Shannon cutoff.
%       Default selection: "Shannon+ties".
%   SaveData (name-value) - Whether to save the cap basis and rotation matrices.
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
% See also
%   ulmo.seismic.grace2seismic, ulmo.slepian.glmalpha
%
% Created by
%   2026/12/16, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

function GVN = prepareCapBasis(epicentre, radius, L, options)

    arguments (Input)
        epicentre (1, 2) double {mustBeFinite, mustBeReal}
        radius (1, 1) double {mustBePositive, mustBeLessThanOrEqual(radius, 180)}
        L (1, 1) double {mustBeFinite, mustBeInteger, mustBeGreaterThanOrEqual(L, 2)}
        options.Truncation {ulmo.slepian.mustBeTruncation} = "Shannon+ties"
        options.SaveData (1, 1) logical = true
    end

    [G, V, N] = ulmo.slepian.glmalpha(radius, [2, L], CapCentre = epicentre, ...
        Truncation = options.Truncation, SaveData = options.SaveData, BeQuiet = true);
    GVN = {G, V(:), N};
end

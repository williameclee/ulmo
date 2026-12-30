%% PREPARESLEPIANBASIS - Selects harmonic Slepian basis columns for a fit.
%
% Syntax
%   GVN = PREPARESLEPIANBASIS(region, L)
%   [GVN, truncation, basisHash] = PREPARESLEPIANBASIS(region, L, J, GVN, SaveData=false)
%   [~, truncation, basisHash] = PREPARESLEPIANBASIS(region, L, J, {}, ReadMetadataOnly=true)
%
% Input arguments
%   region - Concentration region accepted by ulmo.slepian.glmalpha.
%   L - Maximum harmonic degree.
%   J (optional) - Number of leading modes to retain.
%       Specify a positive integer, "all", "Shannon" or "Shannon+ties".
%       If the requested count exceeds a supplied subset, retain the
%       entire subset and issue a warning.
%       Default selection: "Shannon".
%   GVN (optional) - Supplied basis {G, V, N}.
%       G is the harmonic coefficient matrix, V contains one concentration
%       per column, and N is the full Shannon number.
%       Default basis: {} (loaded by this function).
%   RequireOrthonormal (name-value) - Whether to check the retained
%       columns for orthonormality using the input precision of G.
%       Default flag: false.
%   SaveData (name-value) - Whether to save computed basis and kernel caches.
%       Default flag: true.
%   ReadMetadataOnly (name-value) - Whether to return only the mode count and saved hash.
%       All outputs are empty for a cache miss or a supplied basis.
%       Default flag: false.
%
% Output arguments
%   GVN - Retained basis {G, V, N}. G is double and N is unchanged.
%       Computed columns are sorted by descending concentration. Supplied
%       columns retain their input order and signs.
%       Size: G is ((L+1)^2, J), V is (J, 1), and N is scalar.
%   truncation - Number of retained modes.
%       Size: scalar when available.
%   basisHash - Identifier of the full stored basis before selection.
%       Size: scalar string when available. Empty for a supplied basis.
%
% See also
%   ulmo.slepian.glmalpha, mustBeGVN, xyzs2slep, fitgriddedslepian
%
% Created by
%   2026/11/08, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

function [GVN, truncation, basisHash] = prepareslepianbasis(region, L, J, GVN, options)
    arguments (Input)
        region
        L (1, 1) double {mustBeFinite, mustBeInteger, mustBeNonnegative}
        J {ulmo.slepian.mustBeTruncation} = "Shannon"
        GVN cell = {}
        options.RequireOrthonormal (1, 1) logical = false
        options.SaveData (1, 1) logical = true
        options.ReadMetadataOnly (1, 1) logical = false
    end

    basisHash = strings(0, 0);
    if options.ReadMetadataOnly
        truncation = [];
        if isempty(GVN)
            [~, ~, ~, truncation, basisHash] = ulmo.slepian.glmalpha( ...
                region, L, Truncation=J, ReadMetadataOnly=true, BeQuiet=true);
        end
        GVN = {};
        return
    end

    if isempty(GVN)
        args = {'Truncation', J, 'SaveData', options.SaveData, 'BeQuiet', true};
        if nargout >= 3
            [G, V, N, truncation, basisHash] = ulmo.slepian.glmalpha(region, L, args{:});
        else
            [G, V, N, truncation] = ulmo.slepian.glmalpha(region, L, args{:});
        end
    else
        mustBeGVN(GVN, L);
        [G, V, N] = GVN{:};
        [truncation, idxs] = ulmo.slepian.resolveSlepianModeCount(J, size(G, 2), N, ...
            Eigenvalues = V, SuppliedBasis = true);
        if truncation < size(G, 2)
            G = G(:, idxs);
            V = V(idxs);
        end
    end

    precision = double(eps(class(G)));
    G = double(G);
    if options.RequireOrthonormal
        % Each inner product includes input rounding and double-precision summation.
        tol = 100 * max(precision, size(G, 1) * eps('double'));
        % For an orthogonal matrix, G^T * G is the identity
        assert(max(abs(G.' * G - eye(truncation)), [], 'all') <= tol, ...
            'ULMO:prepareslepianbasis:Basis', 'The retained harmonic basis must be orthonormal.');
    end

    GVN = {G, V(:), N};
end

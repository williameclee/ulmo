%% PREPARESLEPIANBASIS - Selects harmonic Slepian basis columns for a fit.
%
% Syntax
%   GVN = PREPARESLEPIANBASIS(region, L)
%   [GVN, slepBasisHash, truncation] = PREPARESLEPIANBASIS(region, L, J, GVN, SaveData=false)
%   [~, slepBasisHash, truncation] = PREPARESLEPIANBASIS(region, L, J, {}, ReadMetadataOnly=true)
%
% Input arguments
%   region - Concentration region accepted by ulmo.slepian.glmalpha.
%   L - Maximum harmonic degree.
%   J (optional) - Number of leading modes to retain.
%       Specify a positive integer, "all" or "Shannon". The latter uses
%       the rounded full Shannon number, with a minimum of one mode.
%       If the requested count exceeds a supplied subset, retain the
%       entire subset and issue a warning.
%       Default selection: "Shannon".
%   GVN (optional) - Supplied basis {G, V, N}, or {} to compute the basis.
%       G is the harmonic coefficient matrix, V contains one concentration
%       per column, and N is the full Shannon number.
%       Default basis: {}.
%   RequireOrthonormal (name-value) - Whether to check the retained
%       columns for orthonormality using the input precision of G.
%       Default flag: false.
%   SaveData (name-value) - Whether to save computed basis and kernel caches.
%       Default flag: true.
%   ReadMetadataOnly (name-value) - Whether to return only the saved hash and mode count.
%       All outputs are empty for a cache miss or a supplied basis.
%       Default flag: false.
%
% Output arguments
%   GVN - Retained basis {G, V, N}. G is double and N is unchanged.
%       Computed columns are sorted by descending concentration. Supplied
%       columns retain their input order and signs.
%       Size: G is ((L+1)^2, J), V is (J, 1), and N is scalar.
%   slepBasisHash - Identifier of the full stored basis before selection.
%       Size: scalar string when available. Empty for a supplied basis.
%   truncation - Number of retained modes.
%       Size: scalar when available.
%
% See also
%   ulmo.slepian.glmalpha, mustBeGVN, xyzs2slep, fitgriddedslepian
%
% Created by
%   2026/11/08, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

function [GVN, basisHash, truncation] = prepareslepianbasis(region, L, J, GVN, options)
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
            [~, ~, ~, ~, N, ~, ~, ~, basisHash] = ulmo.slepian.glmalpha( ...
                region, L, ReadMetadataOnly=true, BeQuiet=true);
            if ~isempty(N)
                truncation = ulmo.slepian.resolveSlepianModeCount(J, (L + 1)^2, N);
            end
        end
        GVN = {};
        return
    end

    if isempty(GVN)
        args = {'Truncation', J, 'SaveData', options.SaveData, 'BeQuiet', true};
        if nargout >= 2
            [G, V, ~, ~, N, ~, ~, ~, basisHash] = ulmo.slepian.glmalpha(region, L, args{:});
        else
            [G, V, ~, ~, N] = ulmo.slepian.glmalpha(region, L, args{:});
        end
    else
        mustBeGVN(GVN, L);
        [G, V, N] = GVN{:};
        J = ulmo.slepian.resolveSlepianModeCount(J, size(G, 2), N, SuppliedBasis = true);
        if J < size(G, 2)
            G = G(:, 1:J);
            V = V(1:J);
        end
    end

    precision = double(eps(class(G)));
    G = double(G);
    if options.RequireOrthonormal
        J = size(G, 2);
        % Each inner product includes input rounding and double-precision summation.
        tol = 100 * max(precision, size(G, 1) * eps('double'));
        % For an orthogonal matrix, G^T * G is the identity
        assert(max(abs(G.' * G - eye(J)), [], 'all') <= tol, ...
            'ULMO:prepareslepianbasis:Basis', 'The retained harmonic basis must be orthonormal.');
    end

    GVN = {G, V(:), N};
    truncation = size(G, 2);
end

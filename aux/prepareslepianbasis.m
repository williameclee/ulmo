%% PREPARESLEPIANBASIS - Selects harmonic Slepian basis columns for a fit.
%
% Syntax
%   GVN = PREPARESLEPIANBASIS(region, L)
%   GVN = PREPARESLEPIANBASIS(region, L, J, GVN, SaveData=false)
%
% Input arguments
%   region - Concentration region accepted by ulmo.slepian.glmalpha.
%   L - Maximum harmonic degree.
%   J (optional) - Number of leading modes to retain.
%       Specify a positive integer, "all", "Shannon" or "Shannon+ties".
%       "Shannon" rounds the full Shannon number and retains at least one mode.
%       "Shannon+ties" also retains all modes tied exactly at the cutoff.
%       If the requested count exceeds a supplied subset, retain the
%       entire subset and issue a warning.
%       Default selection: "Shannon".
%   GVN (optional) - Supplied basis {G, V, N}, or {} to compute the basis.
%       G is the harmonic coefficient matrix, V contains one concentration
%       per column, and N is the full Shannon number. "Shannon+ties" selects
%       by concentration. Other requests take the leading columns.
%       Default basis: {}.
%   SaveData (name-value) - Whether to save computed basis and kernel caches.
%       Default flag: true.
%   RequireOrthonormal (name-value) - Whether to check the retained
%       columns for orthonormality using the input precision of G.
%       Default flag: false.
%
% Output arguments
%   GVN - Retained basis {G, V, N}. G is double and N is unchanged.
%       Computed columns are sorted by descending concentration. Supplied
%       columns retain their input order and signs.
%       Size: G is ((L+1)^2, J), V is (J, 1), and N is scalar.
%
% See also
%   ulmo.slepian.glmalpha, mustBeGVN, xyzs2slep, fitgriddedslepian
%
% Created by
%   2026/11/08, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

function GVN = prepareslepianbasis(region, L, J, GVN, options)
    arguments (Input)
        region
        L (1, 1) double {mustBeFinite, mustBeInteger, mustBeNonnegative}
        J {ulmo.slepian.mustBeTruncation} = "Shannon"
        GVN cell = {}
        options.SaveData (1, 1) logical = true
        options.RequireOrthonormal (1, 1) logical = false
    end

    if isempty(GVN)
        [G, V, N] = ulmo.slepian.glmalpha(region, L, Truncation = J, ...
            SaveData = options.SaveData, BeQuiet = true);
    else
        mustBeGVN(GVN, L);
        [G, V, N] = GVN{:};
        [J, idxs] = ulmo.slepian.resolveSlepianModeCount(J, size(G, 2), N, ...
            Eigenvalues = V, SuppliedBasis = true);
        if J < size(G, 2)
            G = G(:, idxs);
            V = V(idxs);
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
end

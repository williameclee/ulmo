%% COMPUTEGEOGRAPHICBASIS - Computes the Slepian basis for a geographical region.
%
% Input arguments
%   L - Maximum spherical harmonic degree or degree range [Lmin, Lmax].
%   region - The concentration region
%       - A ulmo.GeoRegion object.
%       - A lonlat matrix.
%   isComplement - Whether to concentrate in the complement of the region
%   ldim - The dimension of the kernel
%   bp - is a band-pass L
%   saveData (optional) - Whether to save kernel, quadrature and rotation cache files.
%       Default flag: true.
%
% Output arguments
%   G - Spherical harmonic coefficients of the Slepian modes.
%       Size: ((Lmax+1)^2, ldim).
%   V - Concentration eigenvalues in descending order.
%       Size: (ldim, 1).
%   N - Shannon number.
%       Size: scalar.
%   kernelHash - Identifier of the full source localisation kernel before
%       taking a complement or selecting a degree range.
%       Size: scalar string when saveData is true, empty otherwise.
%
% See also
%   ulmo.slepian.glmalpha, ulmo.slepian.kernelcp, ulmo.slepian.rotateGp
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

function [G, V, N, kernelHash] = computeGeographicBasis( ...
        L, region, isComplement, ldim, isBp, EL, EM, ...
        forceNew, saveData, beQuiet, callChain)

    %% Computing the kernel
    maxL = L(end);
    mesg = NaN;
    % Use the same region and cache handling on the client and on workers.
    % Record the source matrix before taking a complement or selecting degrees.
    args = {'ForceNew', forceNew, 'SaveData', saveData, 'BeQuiet', beQuiet, 'CallChain', callChain};
    if saveData
        [Kernel, kernelHash] = ulmo.slepian.kernelcp(region, maxL, args{:});
    else
        Kernel = ulmo.slepian.kernelcp(region, maxL, args{:});
        kernelHash = strings(0, 0);
    end

    if isComplement
        % Get the complementary region
        Kernel = eye(size(Kernel)) - Kernel;
    end

    % The degree-zero diagonal element is the fractional area of the region.
    areaFraction = Kernel(1, 1);
    if isBp && L(1) > 0
        bandRows = (L(1) ^ 2 + 1):(maxL + 1) ^ 2;
        Kernel = Kernel(bandRows, bandRows);
        [bandG, V] = eig(Kernel);
        G = zeros((maxL + 1) ^ 2, ldim, 'like', bandG);
        G(bandRows, :) = bandG;
    else
        [G, V] = eig(Kernel);
    end

    % Sort the eigenfunctions/eigenvalues
    [V, isrt] = sort(sum(real(V), 1));
    V = fliplr(V);
    V = V(:);
    G = G(:, fliplr(isrt));

    [~, ~, ~, ~, ~, ~, ems, els, R1] = addmon(maxL);
    % This indexes the orders of G back as 0 -101 -2-1012 etc
    G = G(R1, :);
    % Check indexing
    difer(els(R1) - EL, [], [], mesg)
    difer(ems(R1) - EM, [], [], mesg)

    % Calculate Shannon number and compare this with the theory
    N = sum(V);

    difer(ldim * areaFraction - N, [], [], mesg)

    % Named regions specify their own rotation. Outlines are already in place.
    if isnumeric(region)
        return
    end

    try
        rotateBack = feval(ulmo.region.regionFuncName(region.Name), 'rotated');
    catch
        rotateBack = false;
    end

    % Now do the rotation
    if isscalar(rotateBack) && rotateBack
        [~, lonc, latc] = region.Lonlat;
        G = ulmo.slepian.rotateGp(G, [-lonc, latc, 0], SaveData=saveData);
    end
end

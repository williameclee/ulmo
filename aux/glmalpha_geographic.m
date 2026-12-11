%% GLMALPHA_GEOGRAPHIC
% Finds G, V, and N for the given concentration region.
% This is an auxiliary function separated from GLMALPHA.
%
% Input arguments
%   L - Maximum spherical harmonic degree or degree range [Lmin, Lmax].
%   region - The concentration region
%       - A ulmo.GeoRegion object.
%       - A lonlat matrix.
%   upscale - How many times to upscale the data
%       This corresponds to the argument SORD in GLMALPHA.
%   isComplement - Whether to concentrate in the complement of the region
%   rotb - Whether to rotate back the region
%       This is only available for an ulmo.GeoRegion object, where the region
%       function supports the argument 'rotated'.
%   ldim - The dimension of the kernel
%   bp - is a band-pass L
%   saveData (optional) - Whether to save kernel and quadrature cache files.
%       Default flag: true.
%
% See also
%   GLMALPHA, KERNELC, KERNELCP, LOCALIZATION
%
% Last modified
%   2026/12/11, En-Chi Lee (williameclee@gmail.com)

function [G, V, N] = glmalpha_geographic( ...
        L, region, upscale, isComplement, rotateBack, ldim, isBp, ...
        EL, EM, xver, forceNew, saveData, beQuiet, mesg, callChain)

    %% Computing the kernel
    maxL = L(end);
    % See if we can run this calculation in parallel
    canRunParallel = license('test', 'distrib_computing_toolbox') && ...
        (verLessThan('matlab', '8.2') && ...
        parpool('processes').NumWorkers > 0 || ...
        ~verLessThan('matlab', '8.2'));
    % Actually computing the kernel
    if canRunParallel || ~saveData
        Kernel = kernelcp_new(maxL, region, upscale, ...
            "ForceNew", forceNew, "SaveData", saveData, "BeQuiet", beQuiet, "CallChain", callChain);
    else
        Kernel = kernelc(maxL, region, upscale);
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

    [~, ~, ~, lmcosi, ~, ~, ems, els, R1, R2] = addmon(maxL);
    % This indexes the orders of G back as 0 -101 -2-1012 etc
    G = G(R1, :);
    % Check indexing
    difer(els(R1) - EL, [], [], mesg)
    difer(ems(R1) - EM, [], [], mesg)

    % Calculate Shannon number and compare this with the theory
    N = sum(V);

    difer(ldim * areaFraction - N, [], [], mesg)

    % Check if the expansion of a basis function is indeed either 1 or 0
    if ~isBp && xver == 1
        disp('Excessive verification')
        % Is the area right? Don't be too demanding
        difer(Kernel(1) - abs(isComplement - spharea(region)), 4, [], mesg)
        % This is a bit double up... but it's only for excessive verification
        [V1, C, ~, ~, ~, ~, GG] = localization(L, region, upscale);
        difer(V(:) - V1(:), [], [], mesg)
        % A test by expansion and orthogonality
        for index = 1:length(C)
            salpha = G' * C{index}(R2);
            % Only one of these functions should get "hit"
            difer(sum(abs(salpha) > 1e-8) - 1, [], [], mesg)
        end

        % Yet another way, see LOCALIZATION
        [~, ~, ~, ~, ~, ~, ~, ~, R1, ~] = addmon(L);
        % It's only a matter of indexing and ordering
        difer(GG(R1, :) - G)
    end

    %% Rotation checking
    % This is only available for an ulmo.GeoRegion object and not a lonlat
    % matrix.
    if isnumeric(region)

        if rotateBack
            warning('Rotation is not supported for lonlat matrices')
        end

        return
    end

    try
        rotateBack = feval(ulmo.region.regionFuncName(region.Name), 'rotated');
    catch
        rotateBack = false;
    end

    % Now do the rotation
    if isscalar(rotateBack) && islogical(rotateBack) && rotateBack
        % Get the rotation parameters to rotate G. Note, the region
        % rotation angles that we return from the functions (lonc, latc)
        % are the same regardless of if we did a buffer, as they pertain
        % to the original region
        try
            [~, lonc, latc] = feval(ulmo.region.regionFuncName(region.Name));
            if size(G, 2) == size(G, 1)
                G = rotateGp(G, lonc, latc);
                return
            end
        catch
            return
        end

        % rotateGp infers the degree from a square basis. Each band-pass
        % column still has the full harmonic row layout through maxL.
        method = 'dlmb';
        rotationFolder = fullfile(getenv('IFILES'), 'DLMB');
        if saveData
            if ~isfolder(rotationFolder)
                mkdir(rotationFolder);
            end
        elseif ~isfile(fullfile(rotationFolder, sprintf('dlmb-%3.3i.mat', maxL)))
            % Use in-memory Wigner matrices when a rotation cache is unavailable.
            method = 'blanco';
        end
        for iMode = 1:size(G, 2)
            cosi = lmcosi(:, 3:4);
            cosi(R2) = G(:, iMode);
            rotated = plm2rot([lmcosi(:, 1:2), cosi], -lonc, latc, 0, method);
            cosi = rotated(:, 3:4);
            G(:, iMode) = cosi(R2);
        end

    end

end

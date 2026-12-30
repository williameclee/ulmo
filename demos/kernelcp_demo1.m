%% KERNELCP_DEMO1 - Displays the two stages of the Antarctic kernel rotation.
%
% Syntax
%   kernelcp_demo1()
%   kernelcp_demo1(CheckRotation=true)
%
% Input arguments
%   CheckRotation (name-value) - Whether to run the optional rotation check in klmlmp2rot.
%       Default flag: false.
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

function kernelcp_demo1(options)
    arguments (Input)
        options.CheckRotation (1, 1) logical = false
    end

    L = 12;
    region = ulmo.GeoRegion("antarctica", Upscale = 10);
    K0 = ulmo.slepian.kernelcp(region, L);
    [~, lonc, latc] = region.Lonlat;

    % Rotate the rows and then the columns. The optional third rotation
    % checks whether the intermediate kernel recovers the original one.
    if options.CheckRotation
        [K2, K1, K] = klmlmp2rot(K0, lonc, latc);
        fprintf('Relative rotation check error: %.3g\n', norm(K - K0, 'fro') / norm(K0, 'fro'));
    else
        [K2, K1] = klmlmp2rot(K0, lonc, latc);
    end

    % Some installations store the imagefnan colour table with the coastlines.
    coasts = getenv('COASTS');
    if isempty(which('kelim.mat')) && isfile(fullfile(coasts, 'kelim.mat'))
        originalPath = addpath(coasts, '-end');
        restorePath = onCleanup(@() path(originalPath));
    end

    % Compare the kernels visually
    clf
    strx = 'rank | degree and order';
    stry1 = 'degree | degree and order';
    stry2 = 'degree | degree and order';
    stry3 = 'order | degree and order';
    [ah, ~, ~] = krijetem(subnum(1, 3));

    c11 = [1 1];
    cmn = [(L + 1) ^ 2 (L + 1) ^ 2];

    axes(ah(1))
    % Regular view, degrees indicated
    imagefnan(c11, cmn, K0)
    axis ij
    xlabel(strx)
    % xl(1) = xlabel(strx);
    ylabel(stry1)
    % yl(1) = ylabel(stry1);
    title('The original kernel')
    % t(1) = title('The original kernel');

    axes(ah(2))
    % Regular view, degrees indicated
    % Should look "zonal", almost all on m=0
    imagefnan(c11, cmn, K1); axis ij
    xlabel(strx)
    % xl(2) = xlabel(strx);
    ylabel(stry2)
    % yl(2) = ylabel(stry2);
    title('Once rotated')
    % t(2) = title('Once rotated');

    axes(ah(3))
    % Sort orders and degrees from KERNELC to ADDMOUT
    [~, ~, ~, ~, ~, ~, Km, ~, rinm] = addmon(L);
    % Now [Kl(rinm) Km(rinm)] is like ADDMOUT
    [~, ~, ~, blkm, ~] = addmout(L);
    % Now [Kl(rinm(blkm)),Km(rinm(blkm))] is block sorted
    imagefnan(c11, cmn, K2(rinm(blkm), rinm(blkm))); axis ij
    % blox = Km(rinm(blkm));
    ordshew = [1; find(diff(Km(rinm(blkm)))) + 1];
    % xl(3) = xlabel(strx);
    xlabel(strx)
    % yl(3) = ylabel(stry3);
    ylabel(stry3)
    % t(3) = title('Fully rotated');
    title('Fully rotated')

    % Cosmetics
    longticks(ah)
    set(ah(1:2), 'ytick', addmoff((0:L) - 1) + 1, 'yticklabel', 0:L)
    set(ah(3), 'ytick', ordshew, 'yticklabel', num2cell(Km(ordshew)))
    set(ah, 'xtick', [1 (L + 1) ^ 2], 'xticklabel', [1 (L + 1) ^ 2])
    fig2print(gcf, 'landscape')
    figdisp([], sprintf('antarctica_%i', L))
end

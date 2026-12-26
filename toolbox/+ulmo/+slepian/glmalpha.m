%% GLMALPHA - Returns the spherical harmonic coefficients of Slepian functions of a polar cap or geographical region.
% Only in the geographical case are the eigenvalues automatically sorted;
% if not, the column dimension is always block-ordered by virtue of the
% construction. The matrix G is orthogonal, G'*G is the identity. In column
% truncated form, G(:,1:J)*G(:,1:J)' is not the identity also, but rather
% a projection with eigenvalues 0 and 1.
%
% Syntax
%   [G, V, EL, EM, N] = ulmo.slepian.glmalpha(r, L)
%   [G, V, EL, EM, N] = ulmo.slepian.glmalpha(region, L)
%   [G, V, EL, EM, N] = ulmo.slepian.glmalpha(__, upscale)
%   [G, V, EL, EM, N] = ulmo.slepian.glmalpha(__, 'Name', value)
%   [G, V, EL, EM, N, GM2AL, MTAP, IMTAP] = ...
%       ulmo.slepian.glmalpha(r, L, numpoles, blox, upco, rescale, truncation, anti)
%   ulmo.slepian.glmalpha(demoId)
%
% Input arguments
%   r - The angular extent of the spherical cap radius in degrees
%   region - Concentration region. Use a scalar cap radius in degrees,
%       a boundary-function name, {name, buffer}, a constructor cell,
%       a ulmo.GeoRegion object, or an N-by-2 [longitude, latitude] outline
%       in degrees.
%   L - The bandwidth of the spherical harmonic coefficients
%       - A scalar L, denoting the maximum degree of the SH coefficients.
%       - A 1-by-2 vector [Lmin, Lmax], denoting the minimum and maximum
%           degree of the SH coefficients.
%   sord - The type of the region
%       It takes on different values depending on the type of the region.
%       - For the polar cap (i.e. the region is a scalar), it takes on the
%           following values:
%           1: Single polar cap of radius TH.
%           2: Double polar cap, each of radius TH.
%           The default value is 1.
%       - For a geographical region, it denotes the amount of upscaling
%           applied to the vertices of the region.
%           The region constructor supplies the default upscaling.
%   The following options are only for axisymmetric polar caps:
%   blox - The ordering of the spherical harmonic coefficients
%       - 0: Standard (lm) row ordering, l = 0:L, m = -l:l as ADDMOUT.
%       - 1: Block-diagonal row ordering, m = [0 -1 1 -2 2 ... -L L],
%           l = abs(m):L.
%       The default value is 0.
%   upco - The fraction of unit radius for continuation
%       - +ve fraction of unit radius for upward continuation.
%       - -ve fraction of unit radius for downward continuation.
%       The default value is 0.
%   rescale - Whether to rescale the eigenfunctions
%       - 0: Not rescaled.
%       - 1: Rescaled to have a unit integral over the unit sphere (only
%           relevant for the down/upward continued functions).
%       The default value is 0.
%   There are three more options that hold only for the geographic
%   cases
%   truncation - The number of eigenfunctions saved and returned
%   anti - Whether to compute the region or its complement.
%       - 0: Get exactly the region that you specify.
%       - 1: Get the opposite of the region you specify.
%       The default value is 0.
%   rotateBack - Whether to rotate the eigenfunctions back to the pole
%   Method (name-value) - Which computation method to use.
%       - "Simons": As implemented in the slepian_alpha package.
%       - "efficient": As described in Bates, Alice P et al. (2017).
%   ForceNew (name-value) - Force the function to recomputed the data
%   SaveData (name-value) - Save the data to a file
%   BeQuiet (name-value) - Suppress the output messages
%
% Output arguments
%   G - The unitary matrix of localisation coefficients
%       Each column is the SH expansion of the corresponding eigenfunction
%   V - The eigenvalues of the Slepian functions
%       If the region is geographic, V and G are sorted in descending order
%   EL - The vector with spherical harmonic degrees as first index of G
%   EM - The vector with spherical harmonic orders as first index of G
%   N - The Shannon number
%   GM2AL - The sum over all orders of the squared coefficients
%       The TOTAL power, NOT the power spectral density.
%   MTAP - The order of the eigentapers, if the region is axisymmetric
%   IMTAP - The rank within that particular order of the eigentapers
%
% Examples
%   >>  ulmo.slepian.glmalpha('demo1') % Illustrates the block sorting and checks
%       unitarity
%   >>  ulmo.slepian.glmalpha('demo2') % Makes a coupling kernel a la BCOUPLING
%   >>  ulmo.slepian.glmalpha('demo3') % Calculates something and uses PLOTSLEP to plot
%   These calls use the same concentration region:
%   >> region = ulmo.GeoRegion('greenland', 'Upscale', 10, 'Buffer', 1);
%   >>  G = ulmo.slepian.glmalpha(region, 20);
%   >>  region = {'greenland', 1};
%   >>  G = ulmo.slepian.glmalpha(region, 20, 10);
%
% See also
%   ulmo.slepian.kernelcp, ulmo.slepian.rotateGp
%
% Notes
%   Region functions such as ANTARCTICA have a default behavior to indicate
%   if their eigenfunctions should be rotated (e.g. back to a pole). If you
%   want eigenfunctions for the region at the equator then rotate them back
%   after the fact using ulmo.slepian.rotateGp.
%   Should be able to update this to retain the rank order per m as well as
%   the global ordering. Does this work for the whole-sphere? In that case,
%   should really want G to be the identity - all though of course,
%   anything works, too. You don't get necessarily the spherical harmonics
%   back...
%
% Last modified
%   2026/12/26, En-Chi Lee (williameclee@gmail.com)
%   2017/12/01, F J Simons (fjsimons@alum.mit.edu)
%   2016/06/27, Chris Harig (charig@princeton.edu)
%   2016/10/11, Alain Plattner (plattner@alumni.ethz.ch)

function varargout = glmalpha(varargin)
    %% Initialisation & demos
    % demos
    if nargin && (ischar(varargin{1}) || isStringScalar(varargin{1})) && ...
            any(strcmp(varargin{1}, {'demo1', 'demo2', 'demo3'}))

        switch varargin{1}
            case 'demo1'
                glmalpha_demo1;
            case 'demo2'
                glmalpha_demo2;
            case 'demo3'
                glmalpha_demo3;
        end

        return

    end

    % Parse inputs
    [region, L, sord, blox, upco, resc, truncation, anti, rotb, method, ...
         forceNew, saveData, beQuiet, callChain] = ...
        parseinputs(varargin);

    defval('mesg', 'GLMALPHA Check passed')
    % Hold all messages
    mesg = NaN;

    [lp, bp, maxL, ldim] = ldimension(L);
    truncation = conddefval(truncation, ldim);

    % Output file
    vars = {'G', 'V', 'EL', 'EM', 'N'};

    isCap = isnumeric(region) && isscalar(region);
    dataPath = ...
        getoutputfile(region, L, sord, blox, upco, resc, ...
        truncation, anti, bp);

    GM2AL = [];
    MTAP = [];
    IMTAP = [];
    xver = [];
    xver = conddefval(xver, 0);

    if isCap
        sord = conddefval(sord, 1);
        % Initialise ordering matrices
        MTAP = zeros([1, ldim]);
        IMTAP = zeros([1, ldim]);
    end

    %% Short circuting for efficient Slepian
    if strcmpi(method, "efficient")

        if anti
            error("ULMO:glmalpha:UnsupportedComputationMethod", ...
                ['Computing the Slepian kernel for the complement of the region is not supported by the efficient method.', ...
             'Change the method to "Simons".'])
        elseif ~isscalar(L)
            error("ULMO:glmalpha:UnsupportedComputationMethod", ...
                ['Computing the band-passed Slepian kernel is not supported by the efficient method.', ...
             'Change the method to "Simons".'])
        end

        [EM, EL, ~, ~] = addmout(maxL);
        [G, V, N] = glmalpha_eff(region, L, truncation, rotb, ...
            ForceNew = forceNew, SaveData = saveData, BeQuiet = beQuiet);

        varargout = {G, V, EL, EM, N, GM2AL, MTAP, IMTAP};

        if nargout == 0
            plotvweightmap(G, V, region, beQuiet, callChain)
        end

        return
    end

    %% Short circuting if precomputed
    if ~forceNew && exist(dataPath, 'file') && ...
            all(ismember(vars, who('-file', dataPath)))
        data = load(dataPath, vars{:});

        if ~beQuiet
            fprintf('[ULMO>%s] Loaded %s.\n', ...
                callchaintext(callChain), filehref(dataPath, 'projection matrix'));
        end

        varargout = {data.G, data.V, data.EL, data.EM, data.N, GM2AL, MTAP, IMTAP};

        if nargout == 0
            plotvweightmap(data.G, data.V, region, beQuiet, callChain)
        end

        return

    end

    %% Computing the localisation matrix
    % Find row indices into G belonging to the orders
    [EM, EL, ~, blkm] = addmout(maxL);

    % For geographical or lonlat regions
    if ~isCap
        upscale = sord;
        [G, V, N] = computeGeographicBasis( ...
            L, region, upscale, anti, rotb, ldim, bp, EL, EM, xver, ...
            forceNew, saveData, beQuiet, mesg, callChain);

        G = G(:, 1:truncation);
        V = V(1:truncation);

        if saveData
            if ~isfolder(fileparts(dataPath))
                mkdir(fileparts(dataPath));
            end
            try
                save(dataPath, '-v7.3', 'G', 'V', 'EL', 'EM', 'N')
            catch
                save(dataPath, 'G', 'V', 'EL', 'EM', 'N')
            end

        end

    else
        % For AXISYMMETRIC REGIONS
        [G, V, EL, EM, N, GM2AL, MTAP, IMTAP] = computeAxisymmetricBasis( ...
            region, sord, L, lp, bp, EM, EL, blkm, blox, upco, xver, resc);

        if ~strcmp(dataPath, 'neveravailable') && saveData

            if ~isfolder(fileparts(dataPath))
                mkdir(fileparts(dataPath));
            end

            save(dataPath, vars{:}, '-v7.3')
        end

        if ~beQuiet
            fprintf('[ULMO>%s] Saved %s.\n', ...
                callchaintext(callChain), filehref(dataPath, 'projection matrix'));
        end

    end

    %% Returning requested variables
    varargout = {G, V, EL, EM, N, GM2AL, MTAP, IMTAP};

    if nargout > 0
        return
    end

    %% Plot eignvalue-weighted maps
    plotvweightmap(G, V, region, beQuiet, callChain)
end

%% Subfunctions
function varargout = parseinputs(Inputs)
    dfOpt.region = 30;
    dfOpt.L = 18;
    dfOpt.sord = [];
    dfOpt.blox = 0;
    dfOpt.upco = 0;
    dfOpt.resc = 0;
    dfOpt.J = [];
    dfOpt.anti = false;
    dfOpt.RotateBack = true;
    dfOpt.Method = "Simons";

    ip = inputParser;
    addOptional(ip, 'region', dfOpt.region, ...
        @(x) isnumeric(x) || iscell(x) || isa(x, 'ulmo.region.GeoRegion') || isempty(x) || ...
        ((ischar(x) || isStringScalar(x)) && ~any(strcmpi(x, ip.Parameters))));
    addOptional(ip, 'L', dfOpt.L, ...
        @(x) isnumeric(x) || isempty(x));
    addOptional(ip, 'sord', dfOpt.sord, ...
        @(x) isnumeric(x) || iscell(x) || isempty(x));
    addOptional(ip, 'blox', dfOpt.blox, ...
        @(x) isnumeric(x) || isempty(x));
    addOptional(ip, 'upco', dfOpt.upco, ...
        @(x) isnumeric(x) || isempty(x));
    addOptional(ip, 'resc', dfOpt.resc, ...
        @(x) isnumeric(x) || isempty(x));
    addOptional(ip, 'J', dfOpt.J, ...
        @(x) isnumeric(x) || isempty(x));
    addOptional(ip, 'anti', dfOpt.anti, @(x) islogical(x) || isnumeric(x));
    addOptional(ip, 'RotateBack', dfOpt.RotateBack, ...
        @(x) isnumeric(x) || islogical(x) || isempty(x));
    addParameter(ip, 'Method', dfOpt.Method, ...
        @(x) ischar(x) || isstring(x) || any(validatestring(x, ["Simons", "efficient"])));
    addParameter(ip, 'ForceNew', false, @(x) islogical(x) || isnumeric(x));
    addParameter(ip, 'SaveData', true, @(x) islogical(x) || isnumeric(x));
    addParameter(ip, 'BeQuiet', false, @(x) islogical(x) || isnumeric(x));
    addParameter(ip, 'CallChain', {}, @iscell);
    parse(ip, Inputs{:});

    region = conddefval(ip.Results.region, dfOpt.region);
    L = conddefval(ip.Results.L, dfOpt.L);
    sord = conddefval(ip.Results.sord, dfOpt.sord);
    blox = conddefval(ip.Results.blox, dfOpt.blox);
    upco = conddefval(ip.Results.upco, dfOpt.upco);
    resc = conddefval(ip.Results.resc, dfOpt.resc);
    J = conddefval(ip.Results.J, dfOpt.J);
    anti = logical(ip.Results.anti);
    rotateBack = logical(conddefval(ip.Results.RotateBack, dfOpt.RotateBack));
    method = string(ip.Results.Method);
    forceNew = ip.Results.ForceNew;
    saveData = ip.Results.SaveData;
    beQuiet = ip.Results.BeQuiet;
    callChain = [ip.Results.CallChain, {['ulmo.slepian.', mfilename]}];

    ulmo.region.mustBeRegionSpec(region, AcceptCapRadius=true, AcceptLonLat=true, AcceptConstructorCell=true);
    region = ulmo.region.resolveRegionSpec(region, DefaultUpscale=sord);

    % Validate method
    if ~(strcmpi(method, "Simons") || strcmpi(method, "efficient"))
        error("ULMO:glmalpha:UnsupportedComputationMethod", ...
            ['The requested computation method is not supported.', ...
         'Method must be "Simons" or "efficient", but got "%s"'], ...
            method)
    elseif strcmpi(method, "efficient") && ~exist("glmalpha_eff", "file")
        error('The efficient method (%s) is not available. Please make sure you have the %s module and that it is on the path.', ...
            upper("glmalpha_eff"), upper("efficient_slepian"))
    end

    varargout = ...
        {region, L, sord, blox, upco, resc, J, anti, rotateBack, method, ...
         forceNew, saveData, beQuiet, callChain};
end

function dataPath = ...
        getoutputfile(region, L, sord, blox, upco, resc, truncation, ...
        anti, bp)

    if upco == 0 && resc == 0

        if isnumeric(region) && isscalar(region)
            regionType = 'cap';
        elseif isa(region, 'ulmo.region.GeoRegion')
            regionType = 'region';
        elseif ismatrix(region)
            regionType = 'lonlat';
        else
            error('Unrecognised region type.')
        end

        % Don't bother with Efficient Slepian's own folder because it is offloaded to glmalpha_eff
        dataFolder = fullfile(getenv('IFILES'), 'GLMALPHA');
    else
        regionType = 'pto';
        dataFolder = fullfile(getenv('IFILES'), 'GLMALPHAPTO');
    end

    switch regionType
        case 'cap'
            sord = conddefval(sord, 1);

            if ~bp
                outputFile = sprintf('glmalpha-%s-%i-%i-%i.mat', ...
                    num2filename(region), L, sord, blox);
            else
                outputFile = sprintf('glmalphabl-%s-%i-%i-%i-%i.mat', ...
                    num2filename(region), L(1), L(2), sord, blox);
            end

        case 'region'

            if ~bp
                outputFile = sprintf('glmalpha-%s-%i-%i.mat', ...
                    region.Id, L, truncation);
            else
                outputFile = sprintf('glmalphabl-%s-%i-%i-%i.mat', ...
                    region.Id, L(1), L(2), truncation);
            end

        case 'lonlat'

            if ~bp
                outputFile = sprintf('glmalpha-%s-%i-%i.mat', ...
                    hash(region, 'sha1'), L, truncation);
            else
                outputFile = sprintf('glmalphabl-%s-%i-%i-%i.mat', ...
                    hash(region, 'sha1'), L(1), L(2), truncation);
            end

        case 'pto'
            % Make a hash, who cares if it's human-readable?
            outputFile = sprintf('%s.mat', ...
                hash([region, L(:).', conddefval(sord, 1), blox, upco, resc], 'sha1'));
            % For excessive verification of the upco'd case
    end

    if anti
        outputFile = [outputFile(1:end - 4), '-anti.mat'];
    end

    dataPath = fullfile(dataFolder, outputFile);
end

function [lp, bp, maxL, ldim] = ldimension(L)
    % Figure out if it's lowpass or bandpass
    lp = isscalar(L);
    bp = length(L) == 2;

    if ~(lp || bp)
        error('The degree range is either one or two numbers')
    end

    maxL = max(L);

    % The spherical harmonic dimension
    if lp
        ldim = (L + 1) ^ 2;
    elseif bp
        ldim = (L(2) + 1) ^ 2 - L(1) ^ 2;
    end

end

function plotvweightmap(G, V, region, beQuiet, callChain)

    if ~beQuiet
        t = tic;
        templine = 'this may take a while...';
        fprintf('[ULMO>%s] Generating eigenvalue-weighted map, %s\n', ...
            callchaintext(callChain), templine);
    end

    [mesh, lon, lat] = eigwmesh(G, V, 2);
    mesh = mesh / max(mesh(:));
    figName = 'Eigenvalue-weighted map of the Slepian functions';

    if isa(region, 'ulmo.region.GeoRegion')
        lonlatd = region.Lonlat('RotateBack', true);
    elseif ismatrix(region)
        lonlatd = region;
    end

    figure(999)
    set(gcf, 'Name', sprintf('%s (%s)', figName, upper(mfilename)), ...
        'NumberTitle', 'off')
    clf
    contourf(lon, lat, mesh, 0:0.1:1, 'LineStyle', 'none')
    hold on

    try
        [latd, lond] = flatearthpoly(lonlatd(:, 2), lonlatd(:, 1), 180);
        lonlatd = [lond, latd];
        plot(lonlatd(:, 1), lonlatd(:, 2), 'k')
    catch
    end

    hold off

    axis equal
    axis tight
    grid on

    ulmo.plot.formatlonticks()
    ulmo.plot.formatlatticks()

    colorbar

    if ~beQuiet
        fprintf(repmat('\b', 1, length(templine) + 1));
        fprintf('took %.1f seconds.\n', toc(t));
    end

end

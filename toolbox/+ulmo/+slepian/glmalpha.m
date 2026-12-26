%% GLMALPHA - Computes Slepian basis for a polar cap or geographical region.
%
% Syntax
%   [G, V, EL, EM, N] = ulmo.slepian.glmalpha(region, L)
%   [G, V, EL, EM, N] = ulmo.slepian.glmalpha(region, L, sord)
%   [G, V, EL, EM, N] = ulmo.slepian.glmalpha(region, L, J=numberOfModes)
%   [G, V, EL, EM, N, GM2AL, MTAP, IMTAP] = ...
%       ulmo.slepian.glmalpha(radius, L, sord, blox, upco, resc)
%   [G, V, EL, EM, N] = ulmo.slepian.glmalpha(__, Name=value)
%   ulmo.slepian.glmalpha(demoId)
%
% Input arguments
%   region (optional) - Concentration region.
%       Supply a boundary-function name, {name, buffer}, a constructor
%       cell, a ulmo.GeoRegion object, an outline or a polar-cap radius.
%       Unit: degrees for coordinates and radii.
%       Default radius: 30 degrees.
%   L (optional) - Spherical harmonic degree limit.
%       Supply the maximum degree or the range [Lmin, Lmax].
%       Size: scalar or (1, 2).
%       Default maximum degree: 18.
%   sord (optional) - Boundary upscaling or number of polar caps.
%       For caps, use 1 for a single cap or 2 for two polar caps.
%       Double caps require a scalar L.
%       Default upscaling: set by the region constructor.
%       Default number of caps: 1.
%   blox (optional) - Row ordering for polar caps.
%       Use 0 for increasing degree and order.
%       Use 1 for blocks of signed order 0, -1, 1, -2, 2, ...
%       Default ordering: 0.
%   upco (optional) - Continuation distance for a low-pass cap.
%       Positive values continue upwards and negative values downwards.
%       Unit: fraction of the sphere radius.
%       Default distance: 0.
%   resc (optional) - Whether to rescale continued cap modes to unit energy.
%       Default flag: false.
%   J (optional) - Number of leading geographical modes to retain.
%       Default count: all modes in the degree range.
%   anti (optional) - Whether to concentrate in the complementary region.
%       Default flag: false.
%   RotateBack (optional) - Whether to restore the original orientation.
%       Named regions can specify their own rotation.
%       Default flag: true.
%   Method (name-value) - Method for computing the Slepian basis.
%       "Simons" uses the ULMO geographical or polar-cap calculation.
%       "efficient" uses the EfficientSlepian package.
%       The efficient method requires a scalar L and anti=false.
%       Default method: "Simons".
%   ForceNew (name-value) - Whether to bypass the basis and kernel caches.
%       Default flag: false.
%   SaveData (name-value) - Whether to save computed results.
%       Default flag: true.
%   BeQuiet (name-value) - Whether to suppress progress messages.
%       Default flag: false.
%   demoId - Demonstration to run.
%       Options: 'demo1', 'demo2' or 'demo3'.
%
% Output arguments
%   G - Spherical harmonic coefficients of the Slepian modes.
%       Each column represents one mode. Rows below degree Lmin are zero.
%       Size: ((Lmax+1)^2, nModes), where nModes is the number returned.
%   V - Concentration eigenvalues.
%       The entries follow the column order of G.
%       Size: (nModes, 1) for geographical regions with the Simons method.
%       Size: (1, nModes) for polar caps or EfficientSlepian.
%   EL - Spherical harmonic degree of each row of G.
%       Size: (Lmax+1)^2 elements.
%   EM - Signed spherical harmonic order of each row of G.
%       Size: (Lmax+1)^2 elements.
%   N - Shannon number.
%       The sum includes all modes in the degree range before truncation.
%       Size: scalar.
%   GM2AL - Power of each cap mode at each degree.
%       Each entry sums the squared coefficients over all orders.
%       Size: (nModes, Lmax+1) for a newly computed cap basis.
%   MTAP - Signed order of each cap mode.
%       Size: (1, nModes) for polar caps.
%   IMTAP - Rank of each cap mode within its order.
%       Size: (1, nModes) for polar caps.
%
% Output files
%   The Simons method reads or writes the following MAT files under IFILES.
%   GLMALPHA/glmalpha-<region>-<L>-<J>[-anti].mat
%   GLMALPHA/glmalphabl-<region>-<Lmin>-<Lmax>-<J>[-anti].mat
%       <region> is the region identifier or the hash of an outline.
%   GLMALPHA/glmalpha-<radius>-<L>-<sord>-<blox>.mat
%   GLMALPHA/glmalphabl-<radius>-<Lmin>-<Lmax>-<sord>-<blox>.mat
%   GLMALPHAPTO/<hash>.mat
%       Continued or rescaled polar-cap basis.
%   G, V, EL, EM, N - Basis outputs as described above.
%
% Notes
%   For geographical regions the Simons method uses ulmo.slepian.kernelcp
%   on the client and with a parallel pool.
%   Outputs 6 to 8 are empty for geographical regions. To obtain them for
%   a polar cap, use ForceNew=true. A cap cache hit returns an empty GM2AL
%   and zero-filled MTAP and IMTAP.
%   Geographical modes are sorted by decreasing concentration. Polar-cap modes
%   are grouped by signed order and sorted within each group.
%
% See also
%   ulmo.slepian.kernelcp, ulmo.slepian.rotateGp
%
% Last modified
%   2026/12/26, En-Chi Lee (williameclee@gmail.com)
%   2017/12/01, FJ Simons (fjsimons@alum.mit.edu)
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

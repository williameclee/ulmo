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
%   J (optional) - Number of leading geographical modes to return.
%       The Simons method caches all modes. A smaller J reads only the
%       requested columns and their eigenvalues from a cached basis.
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
%       Size: ((Lmax+1)^2, 1).
%   EM - Signed spherical harmonic order of each row of G.
%       Size: ((Lmax+1)^2, 1).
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
% Input files
%   The Simons method reads netCDF-4 files under IFILES. It ignores MAT files.
%   GLMALPHA/GLMALPHA-<regionId>-L<degrees>[-anti].nc
%       Use the region ID or Outline followed by the hash of the vertices.
%       Use Lmax or Lmin_Lmax for degrees. All J values share this file.
%   GLMALPHA/GLMALPHA-<capId>-L<degrees>.nc
%   GLMALPHAPTO/GLMALPHA-<capId>-L<degrees>.nc
%       Cap or DoubleCap precedes the radius in degrees. Append _blocks
%       for block ordering. Continued caps use GLMALPHAPTO and append
%       _up<distance> or _down<distance>, then _rescaled if requested.
%   sh_mode, sh_degree, sh_order - Row indices, degrees and signed orders.
%       netCDF size: (sh_mode).
%   slep_mode, slep_eigval - Mode indices and concentration eigenvalues.
%       netCDF size: (slep_mode).
%   slep_basis - Coefficients of all modes, including zero rows.
%       netCDF size: (slep_mode, sh_mode).
%   min_sh_degree, max_sh_degree - Limits of the concentration problem.
%   max_slep_mode - Full mode count (Lmax+1)^2 - Lmin^2.
%   shannon_number - Shannon number before truncation.
%       netCDF size: scalar for each of the four variables.
%
% Output files
%   With SaveData=true, writes the files above with global attributes
%   region_id and date_created. A complete basis is independent of its kernel.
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
%   2026/12/27, En-Chi Lee (williameclee@gmail.com)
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

    isCap = isnumeric(region) && isscalar(region);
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

    %% Delegate to EfficientSlepian before looking up the Simons basis.
    if strcmpi(method, "efficient")
        assert(~anti, "ULMO:glmalpha:UnsupportedComputationMethod", ...
            ['Computing the Slepian kernel for the complement of the region is not supported by the efficient method.', ...
             'Change the method to "Simons".'])
        assert(isscalar(L), "ULMO:glmalpha:UnsupportedComputationMethod", ...
            ['Computing the band-passed Slepian kernel is not supported by the efficient method.', ...
             'Change the method to "Simons".'])

        [shOrder, shDegree, ~, ~] = addmout(maxL);
        [G, V, N] = glmalpha_eff(region, L, truncation, rotb, ...
            ForceNew = forceNew, SaveData = saveData, BeQuiet = beQuiet);

        varargout = {G, V, shDegree, shOrder, N, GM2AL, MTAP, IMTAP};

        if nargout == 0
            plotvweightmap(G, V, region, beQuiet, callChain)
        end

        return
    end

    %% Reuse a complete basis, even if its kernel has been removed.
    if ~isCap
        assert(isscalar(truncation) && isreal(truncation) && truncation >= 1 && ...
            truncation <= ldim && truncation == fix(truncation), ...
            'ULMO:glmalpha:InvalidTruncation', 'J must be an integer from 1 to %d.', ldim);
    end
    [dataPath, regionId] = locateBasisFile(region, L, sord, blox, upco, resc, anti);

    reqVars = ["sh_mode", "sh_degree", "sh_order", "slep_mode", "slep_eigval", ...
        "slep_basis", "min_sh_degree", "max_sh_degree", "max_slep_mode", "shannon_number"];
    if ~forceNew && ulmo.nc.hasVariables(dataPath, reqVars)
        [G, V, shDegree, shOrder, N] = readBasis(dataPath, isCap, truncation, nargout);

        if ~beQuiet
            fprintf('[ULMO>%s] Loaded %s.\n', ...
                callchaintext(callChain), filehref(dataPath, 'projection matrix'));
        end

        varargout = {G, V, shDegree, shOrder, N, GM2AL, MTAP, IMTAP};

        if nargout == 0
            plotvweightmap(G, V, region, beQuiet, callChain)
        end

        return
    end

    %% Computing the localisation matrix
    % Find row indices into G belonging to the orders
    [shOrder, shDegree, ~, blkm] = addmout(maxL);

    if ~isCap
        upscale = sord;
        [G, V, N] = computeGeographicBasis( ...
            L, region, upscale, anti, rotb, ldim, bp, shDegree, shOrder, xver, ...
            forceNew, saveData, beQuiet, mesg, callChain);
    else
        [G, V, shDegree, shOrder, N, GM2AL, MTAP, IMTAP] = computeAxisymmetricBasis( ...
            region, sord, L, lp, bp, shOrder, shDegree, blkm, blox, upco, xver, resc);
    end

    if saveData
        minDegree = bp * L(1);
        writeBasis(dataPath, regionId, isCap, minDegree, G, V, shDegree, shOrder, N);
        if ~beQuiet
            fprintf('[ULMO>%s] Saved %s.\n', ...
                callchaintext(callChain), filehref(dataPath, 'projection matrix'));
        end
    end

    % Save the full eigensystem before selecting the requested geographical modes.
    if ~isCap && truncation < ldim
        G = G(:, 1:truncation);
        V = V(1:truncation);
    end

    %% Returning requested variables
    varargout = {G, V, shDegree, shOrder, N, GM2AL, MTAP, IMTAP};

    if nargout > 0
        return
    end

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

function [path, regionId] = locateBasisFile(region, L, sord, blox, upco, resc, anti)
    folder = 'GLMALPHA';
    degrees = join(string(L(:)), "_");
    suffix = "";
    if isnumeric(region) && isscalar(region)
        regionId = "Cap" + num2filename(region);
        if sord == 2
            regionId = "Double" + regionId;
        end
        if blox
            regionId = regionId + "_blocks";
        end
        if upco ~= 0
            folder = 'GLMALPHAPTO';
            if upco > 0
                regionId = regionId + "_up" + num2filename(upco);
            else
                regionId = regionId + "_down" + num2filename(-upco);
            end
            if resc == 1
                regionId = regionId + "_rescaled";
            end
        end
    else
        if isnumeric(region)
            regionId = "Outline" + hash(region, 'sha1');
        else
            regionId = string(region.Id);
        end
        if anti
            suffix = "-anti";
        end
    end
    path = fullfile(getenv('IFILES'), folder, "GLMALPHA-" + regionId + "-L" + degrees + suffix + ".nc");
end

function [G, V, EL, EM, N] = readBasis(path, isCap, truncation, nOutputs)
% Cap modes are grouped by signed order and cannot be truncated
% Only geographical modes are stored in decreasing order of concentration
if isCap, truncation = Inf; end
G = ncread(path, 'slep_basis', [1, 1], [Inf, double(truncation)]);

[V, EL, EM, N] = deal([]);

if nOutputs ~= 1 % A call without outputs plots the eigenvalue-weighted basis
    V = ncread(path, 'slep_eigval', 1, double(truncation));
    if isCap
        V = V.';
    end
end

if nOutputs >= 3
    EL = double(ncread(path, 'sh_degree'));
end
if nOutputs >= 4
    EM = double(ncread(path, 'sh_order'));
end
if nOutputs >= 5
    N = ncread(path, 'shannon_number');
end
end

function writeBasis(path, regionId, isCap, minDegree, G, V, shDegree, shOrder, N)
folder = fileparts(path);
if ~isfolder(folder), mkdir(folder); end

tmp = string(tempname(folder)) + ".nc";
cleanup = onCleanup(@() deletefileifpresent(tmp));

ulmo.nc.writeShCoordinate(tmp, shDegree, shOrder);
nModes = size(G, 2);
ulmo.nc.writeCoordinate(tmp, 'slep_mode', int32(1:nModes), 'real Slepian basis mode index');
ulmo.nc.writeVariable(tmp, 'slep_eigval', V, Dimensions = {'slep_mode'}, ...
    Attributes = {'long_name', 'Slepian concentration eigenvalue'});
ulmo.nc.writeVariable(tmp, 'min_sh_degree', int32(minDegree), ...
    Attributes = {'long_name', 'minimum spherical harmonic degree of the concentration problem'});
ulmo.nc.writeVariable(tmp, 'max_slep_mode', int32(nModes), ...
    Attributes = {'long_name', 'maximum retained Slepian mode index'});
ulmo.nc.writeVariable(tmp, 'shannon_number', N, ...
    Attributes = {'long_name', 'Shannon number before truncation'});

% Keep runs of zeros together in cap bases
% Target 1 MiB per chunk
storage = {};
if isCap
    columns = min(nModes, max(1, floor(131072 / size(G, 1))));
    storage = {'ChunkSize', [size(G, 1), columns], 'DeflateLevel', 4};
end
ulmo.nc.writeVariable(tmp, 'slep_basis', G, storage{:}, ...
    Dimensions = {'sh_mode', 'slep_mode'}, ...
    Attributes = {'long_name', 'Slepian basis matrix', 'coordinates', 'sh_degree sh_order'});
ncwriteatt(tmp, '/', 'region_id', char(regionId));
ulmo.nc.writeCreationTime(tmp);

assert(~isfolder(path), 'ULMO:glmalpha:InvalidDestination', ...
    'Cannot replace the directory %s with a basis file.', path);
movefile(tmp, path, 'f');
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

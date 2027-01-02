%% GLMALPHA - Computes a Slepian basis for a circular cap or geographical region.
%
% Syntax
%   G = ulmo.slepian.glmalpha()
%   G = ulmo.slepian.glmalpha(radius, L, CapCentre=[lon, lat])
%   [G, V, N] = ulmo.slepian.glmalpha(region, L)
%   [G, V] = ulmo.slepian.glmalpha(region, L, Truncation="Shannon")
%   [G, V, N] = ...
%       ulmo.slepian.glmalpha(radius, L, NumberOfCaps=2, BlockOrdering=true)
%   [G, V, N, J, basisHash] = ...
%       ulmo.slepian.glmalpha(__, Name=value)
%   [~, ~, N, J, basisHash] = ...
%       ulmo.slepian.glmalpha(region, L, ReadMetadataOnly=true)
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
%   Upscale (name-value) - Default boundary upscaling for a named region.
%       An explicit constructor setting takes precedence.
%       Default upscaling: set by the region constructor.
%   CapCentre (name-value) - Centre [longitude, latitude] of a circular cap.
%       Supply a radius with Method="Simons", NumberOfCaps=1 and
%       BlockOrdering=false. Continuation and rescaling remain available
%       for scalar L. Latitude must lie between -90 and 90 inclusive.
%       Size: (1, 2).
%       Unit: degrees.
%       Default centre: north pole [0, 90].
%   NumberOfCaps (name-value) - One or two polar caps.
%       Double caps require a scalar L.
%       Default count: 1.
%   BlockOrdering (name-value) - Whether to group polar-cap harmonic rows
%       by signed order 0, -1, 1, -2, 2, ... instead of by degree.
%       Default flag: false.
%   ContinuationDistance (name-value) - Continuation distance for a polar cap.
%       Positive values continue upwards and negative values downwards.
%       A nonzero distance requires a scalar L.
%       Unit: sphere radii.
%       Default distance: 0.
%   Rescale (name-value) - Whether to rescale continued cap modes to unit energy.
%       Requires a nonzero continuation distance when true.
%       Default flag: false.
%   Truncation (name-value) - Number of leading modes to return.
%       Specify a positive integer, "all", "Shannon" or "Shannon+ties".
%       Default selection: "all".
%   SortByConcentration (name-value) - Whether to rank polar-cap modes
%       by decreasing concentration. Ties retain their original order.
%       Use false with a full count to keep signed-order groups.
%       Geographical modes already have decreasing concentration.
%       Default flag: true.
%   Complement (name-value) - Whether to concentrate in the geographical complement.
%       Default flag: false.
%   RotateBack (name-value) - Whether to restore the original orientation
%       with the efficient method.
%       The Simons method automatically restores the orientation of named
%       regions that specify a rotation.
%       Default flag for the efficient method: true.
%   Method (name-value) - Method for computing the Slepian basis.
%       "Simons" uses the ULMO geographical or polar-cap calculation.
%       "efficient" uses the EfficientSlepian package.
%       The efficient method requires a scalar L and Complement=false.
%       Default method: "Simons".
%   ForceNew (name-value) - Whether to bypass the basis and kernel caches.
%       Default flag: false.
%   SaveData (name-value) - Whether to save computed results.
%       Default flag: true.
%   ReadMetadataOnly (name-value) - Whether to return N, J and the saved hash without G or V.
%       Requesting J with "Shannon+ties" also reads the eigenvalues.
%       A missing or incomplete cache, missing hash or efficient method gives
%       empty outputs.
%       Default flag: false.
%   BeQuiet (name-value) - Whether to suppress progress messages.
%       Default flag: false.
%
% Output arguments
%   G - Spherical harmonic coefficients of the Slepian modes.
%       Each column represents one mode. Rows below degree Lmin are zero.
%       Size: ((Lmax+1)^2, nModes), where nModes is the number returned.
%   V - Concentration eigenvalues.
%       The entries follow the column order of G.
%       Size: (1, nModes).
%   N - Shannon number.
%       The sum includes all modes in the degree range.
%       Size: scalar when available.
%   J - Number of retained modes after resolving Truncation.
%       Size: scalar when available.
%   basisHash - Identifier of the full basis before mode selection.
%       Size: scalar string when available. Empty for the efficient method.
%
% Output files
%   GLMALPHA/GLMALPHA-<regionId>-L<degrees>[-anti].nc
%       Use the region ID or Outline followed by the hash of the vertices.
%       Use Lmax or Lmin_Lmax for degrees. All truncations share this file.
%   GLMALPHA/GLMALPHA-<capId>-L<degrees>.nc
%   GLMALPHAPTO/GLMALPHA-<capId>-L<degrees>.nc
%       Use Cap<radius> or DoubleCap<radius> for polar caps. Append
%       _blocks for block ordering. For a rotated cap, use
%       Cap<radius>X<longitude>Y<latitude>.
%       Continued caps use GLMALPHAPTO and append
%       _up<distance> or _down<distance>, then _rescaled if requested.
%   sh_mode, sh_degree, sh_order - Row indices, degrees and signed orders.
%       netCDF size: (sh_mode).
%   slep_mode, slep_eigval - Mode indices and concentration eigenvalues.
%       netCDF size: (slep_mode).
%   slep_basis - Coefficients of all modes, including zero rows.
%       netCDF size: (slep_mode, sh_mode).
%   min_sh_degree, max_sh_degree - Limits of the concentration problem.
%   max_slep_mode - Full mode count (Lmax+1)^2 - Lmin^2.
%   shannon_number - Shannon number.
%       netCDF size: scalar for each of the four variables.
%   Global attributes: region_id, date_created, slep_basis_hash and, for a
%   geographical basis with known source, kernel_hash.
%
% Examples
%   outline = [0 -60; 120 -60; 120 60; 0 60; 0 -60];
%   [G, V, N] = ulmo.slepian.glmalpha(outline, 6, ...
%       Truncation="Shannon", SaveData=false);
%   Gcap = ulmo.slepian.glmalpha(30, 6, NumberOfCaps=2, ...
%       BlockOrdering=true, ContinuationDistance=0.01, Rescale=true, SaveData=false);
%
% Notes
%   For geographical regions the Simons method uses ulmo.slepian.kernelcp
%   on the client and with a parallel pool.
%   The Simons method saves the full basis before selection.
%   Cap caches retain signed-order groups.
%   BlockOrdering controls only the harmonic rows.
%   For standard row ordering, [shOrder, shDegree] = addmout(L(end)).
%   For block ordering, apply the fourth output of addmout to both vectors.
%   A missing kernel permits reuse. Different saved kernel hashes cause
%   a warning. Use ForceNew=true to compute a new basis and kernel.
%
% See also
%   ulmo.slepian.kernelcp, ulmo.slepian.rotateGp
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)
%   2017/12/01, FJ Simons (fjsimons@alum.mit.edu)
%   2016/06/27, Chris Harig (charig@princeton.edu)
%   2016/10/11, Alain Plattner (plattner@alumni.ethz.ch)

function [G, V, N, J, basisHash] = glmalpha(region, L, options)

    arguments (Input)
        region {mustBeNonempty, ...
            ulmo.region.mustBeRegionSpec(region, AcceptCapRadius=1, AcceptLonLat=1, AcceptConstructorCell=1)} = 30
        L (1, :) {mustBeNumeric, mustBeReal, mustBeFinite, mustBeInteger, ...
            mustBeNonnegative, mustBeDegreeRange} = 18
        options.Upscale (1, 1) {mustBeNumeric, mustBeInteger, mustBeNonnegative}
        options.Method (1, 1) string {mustBeMember(options.Method, ["Simons", "efficient"])} = "Simons"
        options.Truncation {ulmo.slepian.mustBeTruncation} = "all"
        options.SortByConcentration (1, 1) logical = true
        options.Complement (1, 1) logical = false
        options.RotateBack (1, 1) logical
        options.CapCentre (1, :) {mustBeNumeric, mustBeReal, mustBeFinite}
        options.NumberOfCaps (1, 1) {mustBeNumeric, mustBeMember(options.NumberOfCaps, [1 2])}
        options.BlockOrdering (1, 1) logical
        options.ContinuationDistance (1, 1) {mustBeNumeric, mustBeReal, mustBeFinite}
        options.Rescale (1, 1) logical
        options.ForceNew (1, 1) logical = false
        options.SaveData (1, 1) logical = true
        options.ReadMetadataOnly (1, 1) logical = false
        options.BeQuiet (1, 1) {mustBeNumericOrLogical} = false
        options.CallChain {mustBeA(options.CallChain, 'cell')} = {}
    end

    arguments (Output)
        G (:, :)
        V (1, :)
        N {mustBeScalarOrEmpty}
        J {mustBeScalarOrEmpty}
        basisHash string
    end

    isCap = isnumeric(region) && isscalar(region);
    L = double(L);
    lp = isscalar(L);
    bp = ~lp;
    maxL = L(end);
    minDegree = bp * L(1);
    ldim = (maxL + 1) ^ 2 - minDegree ^ 2;
    truncation = options.Truncation;
    inclTruncationTies = strcmpi(truncation, "Shannon+ties");
    callChain = [options.CallChain, {['ulmo.slepian.', mfilename]}];
    [G, V, N, J] = deal([]);
    basisHash = strings(0, 0);
    kernelHash = strings(0, 0);

    if isCap
        options = resolveCapOptions(options, L);
    else
        capOptions = {'CapCentre', 'NumberOfCaps', 'BlockOrdering', 'ContinuationDistance', 'Rescale'};
        assert(~any(isfield(options, capOptions)), ...
            'ULMO:glmalpha:UnexpectedCapOptions', 'Specify polar-cap options only for a cap radius.');
        if isfield(options, 'Upscale')
            region = ulmo.region.resolveRegionSpec(region, DefaultUpscale=options.Upscale);
        else
            region = ulmo.region.resolveRegionSpec(region);
        end
    end

    %% Delegate to EfficientSlepian before looking up the Simons basis.
    if options.Method == "efficient"
        assert(~options.Complement && lp, 'ULMO:glmalpha:UnsupportedComputationMethod', ...
            'The efficient method requires a scalar degree and Complement=false.');
        if options.ReadMetadataOnly, return; end
        assert(exist('glmalpha_eff', 'file') ~= 0, 'ULMO:glmalpha:MissingEfficientSlepian', ...
            'Add EfficientSlepian to the MATLAB path to use the efficient method.');
        if ~isfield(options, 'RotateBack')
            options.RotateBack = true;
        end
        % The efficient solver needs to return the full spectrum to resolve ties.
        effTruncation = truncation;
        if inclTruncationTies, effTruncation = "all"; end
        [G, V, N] = glmalpha_eff(region, L, effTruncation, options.RotateBack, ...
            ForceNew=options.ForceNew, SaveData=options.SaveData, BeQuiet=options.BeQuiet);
        if inclTruncationTies
            [~, idxs] = ulmo.slepian.resolveSlepianModeCount(truncation, numel(V), N, Eigenvalues = V);
            G = G(:, idxs);
            V = V(idxs);
        end
        J = size(G, 2);
        if nargout == 0
            plotvweightmap(G, V, region, options.BeQuiet, callChain)
        end
        return
    end

    assert(~isfield(options, 'RotateBack'), 'ULMO:glmalpha:UnexpectedRotateBack', ...
        'Specify RotateBack only with the efficient method.');

    % Reject invalid counts before reading or computing a basis
    useShannon = inclTruncationTies || strcmpi(truncation, "Shannon");
    if ~useShannon
        J = ulmo.slepian.resolveSlepianModeCount(truncation, ldim);
    end
    if isCap
        assert(options.SortByConcentration || (~useShannon && J == ldim), ...
            'ULMO:glmalpha:UnsortedCapTruncation', ...
            'With SortByConcentration=false, request all %d cap modes.', ldim);
    end

    %% Reuse a complete basis, even if its kernel has been removed
    [dataPath, regionId] = locateBasisFile(region, L, options);
    [fileId, closeFile] = openBasis(dataPath, options.ForceNew); %#ok<ASGLU>

    cacheHit = ~isempty(fileId);
    needHash = options.SaveData || nargout >= 5;
    if cacheHit
        if options.ReadMetadataOnly || needHash
            basisHash = ulmo.nc.readTextAttribute(fileId, 'slep_basis_hash', AttributeMustExist=false);
        end
        if options.ReadMetadataOnly && isempty(basisHash)
            J = [];
            return
        end
        if ~isCap
            checkKernelHash(fileId, region, maxL);
        end
        N = netcdf.getVar(fileId, netcdf.inqVarID(fileId, 'shannon_number'));
        if options.ReadMetadataOnly
            if nargout >= 4 && useShannon
                values = [];
                if inclTruncationTies
                    values = netcdf.getVar(fileId, netcdf.inqVarID(fileId, 'slep_eigval'));
                end
                J = ulmo.slepian.resolveSlepianModeCount(truncation, ldim, N, Eigenvalues=values);
            end
            return
        end
        V = netcdf.getVar(fileId, netcdf.inqVarID(fileId, 'slep_eigval'));
        addHash = needHash && isempty(basisHash);
        if addHash
            % Reuse the full read below instead of reading selected columns twice.
            G = netcdf.getVar(fileId, netcdf.inqVarID(fileId, 'slep_basis'));
            basisHash = hashBasis(G, V);
        end
    elseif options.ReadMetadataOnly
        J = [];
        return
    else
        [shOrder, shDegree, ~, blkm] = addmout(maxL);
        if isCap
            % Each signed order has one mode per supported degree.
            widths = maxL - max(minDegree, [0, repelem(1:maxL, 2)]) + 1;
            edges = [1, 1 + cumsum(widths)];
            [G, V, shDegree, shOrder, N] = computeAxisymmetricBasis( ...
                region, options.NumberOfCaps, L, lp, bp, shOrder, shDegree, blkm, options.BlockOrdering, ...
                options.ContinuationDistance, false, options.Rescale, edges);
            if isfield(options, 'CapCentre')
                centre = double(options.CapCentre);
                G = ulmo.slepian.rotateGp(G, [0, centre(2) - 90, -centre(1)], SaveData = options.SaveData);
            end
        else
            [G, V, N, kernelHash] = computeGeographicBasis( ...
                L, region, options.Complement, ldim, bp, shDegree, shOrder, ...
                options.ForceNew, options.SaveData, options.BeQuiet, callChain);
        end

        if needHash, basisHash = hashBasis(G, V); end

        if options.SaveData
            writeBasis(dataPath, regionId, isCap, minDegree, G, V, shDegree, shOrder, N, ...
                basisHash, kernelHash);
            if ~options.BeQuiet
                fprintf('[ULMO>%s] Saved %s.\n', ...
                    ulmo.util.formatCallChain(callChain), ulmo.util.formatFileLink(dataPath, 'projection matrix'));
            end
        end
    end

    %% Select modes only after saving the complete eigensystem
    if useShannon
        [J, idxs] = ulmo.slepian.resolveSlepianModeCount(truncation, ldim, N, Eigenvalues = V);
    else
        idxs = ulmo.slepian.selectSlepianModes(V, J, SortByConcentration = isCap && options.SortByConcentration);
    end
    V = reshape(V(idxs), 1, []);

    if cacheHit
        if ~addHash
            G = readBasisColumns(fileId, idxs, (maxL + 1) ^ 2, ldim);
        end
        clear closeFile
        if addHash && options.SaveData
            ncwriteatt(dataPath, '/', 'slep_basis_hash', char(basisHash));
        end
        if ~options.BeQuiet
            fprintf('[ULMO>%s] Loaded %s.\n', ...
                ulmo.util.formatCallChain(callChain), ulmo.util.formatFileLink(dataPath, 'projection matrix'));
        end
    end
    if (~cacheHit || addHash) && (J < ldim || ~issorted(idxs))
        G = G(:, idxs);
    end

    if nargout == 0
        plotvweightmap(G, V, region, options.BeQuiet, callChain)
    end
end

%% Subfunctions
function mustBeDegreeRange(L)
    assert(isscalar(L) || (numel(L) == 2 && L(1) <= L(2)), ...
        'ULMO:glmalpha:InvalidDegreeRange', 'Specify a degree or an ordered pair [Lmin, Lmax].');
end

function options = resolveCapOptions(options, L)
    % Apply defaults here so that explicit cap options can be rejected for other regions.
    assert(~isfield(options, 'Upscale'), 'ULMO:glmalpha:CapUpscale', ...
        'Omit Upscale for polar caps.');
    if ~isfield(options, 'NumberOfCaps')
        options.NumberOfCaps = 1;
    end
    if ~isfield(options, 'BlockOrdering')
        options.BlockOrdering = false;
    end
    if ~isfield(options, 'ContinuationDistance')
        options.ContinuationDistance = 0;
    end
    if ~isfield(options, 'Rescale')
        options.Rescale = false;
    end
    if isfield(options, 'CapCentre')
        assert(numel(options.CapCentre) == 2 && abs(double(options.CapCentre(2))) <= 90, ...
            'ULMO:glmalpha:InvalidCapCentre', ...
            'Specify [longitude, latitude] in degrees with latitude in [-90, 90].');
        assert(options.Method == "Simons" && options.NumberOfCaps == 1 && ~options.BlockOrdering, ...
            'ULMO:glmalpha:UnsupportedCapCentre', ...
            'CapCentre requires Method="Simons", NumberOfCaps=1 and BlockOrdering=false.');
        if isequal(options.CapCentre, [0, 90])
            options = rmfield(options, 'CapCentre');
        end
    end
    assert(isscalar(L) || (options.NumberOfCaps == 1 && options.ContinuationDistance == 0), ...
        'ULMO:glmalpha:InvalidCapDegreeRange', ...
        'Double caps and continuation require a scalar degree.');
    assert(~options.Rescale || options.ContinuationDistance ~= 0, ...
        'ULMO:glmalpha:RescaleWithoutContinuation', ...
        'Specify a nonzero ContinuationDistance to rescale cap modes.');
end

function [path, regionId] = locateBasisFile(region, L, options)
    folder = 'GLMALPHA';
    degrees = join(string(L(:)), "_");
    suffix = "";
    if isnumeric(region) && isscalar(region)
        if isfield(options, 'CapCentre')
            regionId = formatCapId(region, options.CapCentre);
        elseif options.NumberOfCaps == 2
            regionId = "DoubleCap" + num2filename(region);
        else
            regionId = "Cap" + num2filename(region);
        end
        if options.BlockOrdering
            regionId = regionId + "_blocks";
        end
        if options.ContinuationDistance ~= 0
            folder = 'GLMALPHAPTO';
            if options.ContinuationDistance > 0
                regionId = regionId + "_up" + num2filename(options.ContinuationDistance);
            else
                regionId = regionId + "_down" + num2filename(-options.ContinuationDistance);
            end
            if options.Rescale
                regionId = regionId + "_rescaled";
            end
        end
    else
        if isnumeric(region)
            regionId = "Outline" + hash(region, 'sha1');
        else
            regionId = string(region.Id);
        end
        if options.Complement
            suffix = "-anti";
        end
    end
    path = fullfile(getenv('IFILES'), folder, "GLMALPHA-" + regionId + "-L" + degrees + suffix + ".nc");
end

function [fileId, closeFile] = openBasis(path, forceNew)
% Check completeness on the same handle used for all subsequent reads.
fileId = [];
closeFile = [];
if forceNew || ~isfile(path)
    return
end

fileId = netcdf.open(path, 'NOWRITE');
closeFile = onCleanup(@() netcdf.close(fileId));
reqVars = ["sh_mode", "sh_degree", "sh_order", "slep_mode", "slep_eigval", ...
    "slep_basis", "min_sh_degree", "max_sh_degree", "max_slep_mode", "shannon_number"];
if ~ulmo.nc.hasVariables(fileId, reqVars)
    % Release an incomplete cache before replacing it.
    closeFile = [];
    fileId = [];
end
end

function G = readBasisColumns(fileId, idxs, nRows, nModes)
basisId = netcdf.inqVarID(fileId, 'slep_basis');
J = numel(idxs);
% Read a full basis or a leading geographical subset in one call.
if J == nModes || isequal(idxs, 1:J)
    G = netcdf.getVar(fileId, basisId, [0, 0], [nRows, J]);
    if ~issorted(idxs)
        G = G(:, idxs);
    end
    return
end

% Read adjacent file columns together and place them in concentration order.
[fileCols, outCols] = sort(idxs);
starts = [1, find(diff(fileCols) > 1) + 1];
counts = diff([starts, J + 1]);
G = zeros(nRows, J);
for iRun = 1:numel(starts)
    first = starts(iRun);
    count = counts(iRun);
    cols = outCols(first:first + count - 1);
    G(:, cols) = netcdf.getVar(fileId, basisId, [0, fileCols(first) - 1], [nRows, count]);
end
end

function digest = hashBasis(G, V)
gHash = ulmo.util.hashArray(G);
vHash = ulmo.util.hashArray(V(:));
digest = ulmo.util.hashArray(uint8(char(gHash + vHash)));
end

function checkKernelHash(fileId, region, maxL)
storedHash = ulmo.nc.readTextAttribute(fileId, 'kernel_hash', AttributeMustExist=false);
% Relaxed check: if the cache does not store its source kernel's hash, assume it is valid
% although it is probably not
if isempty(storedHash)
    warning('ULMO:glmalpha:MissingKernelHash', ...
        'The saved freshness of the cached Slepian basis cannot be checked because the "kernel_hash" attribute is missing.');
    return
end
[~, currentHash] = ulmo.slepian.kernelcp(region, maxL, ReadMetadataOnly=true);
if ~isempty(currentHash) && currentHash ~= storedHash
    warning('ULMO:glmalpha:KernelHashMismatch', ...
        ['The saved localisation kernel differs from the source of the cached basis. ', ...
        'Reusing the basis. Use ForceNew=true to recompute both.']);
end
end

function writeBasis(path, regionId, isCap, Lmin, G, V, shDegree, shOrder, N, ...
    basisHash, kernelHash)
folder = fileparts(path);
if ~isfolder(folder), mkdir(folder); end

tmp = string(tempname(folder)) + ".nc";
cleanup = onCleanup(@() ulmo.util.deleteFileIfPresent(tmp));

ulmo.nc.writeShCoordinate(tmp, shDegree, shOrder); % this also handles max_sh_degree
nModes = size(G, 2);
ulmo.nc.writeCoordinate(tmp, 'slep_mode', int32(1:nModes), 'real Slepian basis mode index');
ulmo.nc.writeVariable(tmp, 'slep_eigval', V, Dimensions = {'slep_mode'}, ...
    Attributes = {'long_name', 'Slepian concentration eigenvalue'});
ulmo.nc.writeVariable(tmp, 'min_sh_degree', int32(Lmin), ...
    Attributes = {'long_name', 'minimum spherical harmonic degree of the concentration problem'});
ulmo.nc.writeVariable(tmp, 'max_slep_mode', int32(nModes), ...
    Attributes = {'long_name', 'maximum retained Slepian mode index'});
ulmo.nc.writeVariable(tmp, 'shannon_number', N, ...
    Attributes = {'long_name', 'Shannon number'});

% Keep runs of zeros together in cap bases
% Target 1 MiB per chunk
storageArgs = {};
if isCap
    columns = min(nModes, max(1, floor(131072 / size(G, 1))));
    storageArgs = {'ChunkSize', [size(G, 1), columns], 'DeflateLevel', 4};
end
ulmo.nc.writeVariable(tmp, 'slep_basis', G, storageArgs{:}, ...
    Dimensions = {'sh_mode', 'slep_mode'}, ...
    Attributes = {'long_name', 'Slepian basis matrix', 'coordinates', 'sh_degree sh_order'});
ncwriteatt(tmp, '/', 'region_id', char(regionId));
ncwriteatt(tmp, '/', 'slep_basis_hash', char(basisHash));
if ~isempty(kernelHash), ncwriteatt(tmp, '/', 'kernel_hash', char(kernelHash)); end
ulmo.nc.writeCreationTime(tmp);

assert(~isfolder(path), 'ULMO:glmalpha:InvalidDestination', ...
    'Cannot replace the directory %s with a basis file.', path);
movefile(tmp, path, 'f');
end

function plotvweightmap(G, V, region, beQuiet, callChain)
    if ~beQuiet
        t = tic;
        templine = 'this may take a while...';
        fprintf('[ULMO>%s] Generating eigenvalue-weighted map, %s\n', ...
            ulmo.util.formatCallChain(callChain), templine);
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

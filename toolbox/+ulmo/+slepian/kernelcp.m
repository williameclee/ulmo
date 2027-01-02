%% KERNELCP - Computes the localisation kernel for a concentration region.
%
% Syntax
%   Kernel = ulmo.slepian.kernelcp(region)
%   Kernel = ulmo.slepian.kernelcp(region, L)
%   [Kernel, kernelHash] = ulmo.slepian.kernelcp(region, L, Name=value)
%
% Input arguments
%   region - Concentration region.
%       Supply a boundary-function name, {name, buffer}, a constructor
%       cell, a ulmo.GeoRegion object or a boundary outline.
%       Use 'patch' or 'sqpatch' for a parameterised patch.
%       Outline size: (nVtx, 2) for [longitude, latitude].
%       Coordinate unit: degrees.
%   L (optional) - Maximum spherical harmonic degree.
%       Nonnegative integer.
%       Default degree: 12.
%   Upscale (name-value) - Default boundary upscaling for a named region.
%       An explicit constructor setting takes precedence.
%       Default upscaling: set by the region constructor.
%   PatchParameters (name-value) - Angles for a parameterised patch.
%       For 'patch', supply [centre colatitude, centre longitude, radius].
%       For 'sqpatch', supply [north colatitude, south colatitude,
%       west longitude, east longitude].
%       Unit: radians.
%       Default 'patch' angles: deg2rad([90, 75, 30]).
%       Default 'sqpatch' angles: deg2rad([30, 90, 10, 90]).
%   IntegrationMethod (name-value) - Method of integration.
%       Use "GaussLegendre" or "Grid". The serial grid method bypasses
%       the kernel cache.
%       Default method: "GaussLegendre".
%   QuadratureDegree (name-value) - Gauss-Legendre quadrature degree.
%       The calculation uses at least 2*L. Omit for grid integration.
%       Default degree: 200.
%   RotateBack (name-value) - Whether to restore the original kernel orientation.
%       Applies to 'antarctica' and 'contshelves'.
%       Default flag: false.
%   ForceNew (name-value) - Whether to bypass the kernel cache.
%       Default flag: false.
%   SaveData (name-value) - Whether to save kernel and quadrature files.
%       Setting SaveData=false still permits cache reads.
%       Default flag: true.
%   ReadMetadataOnly (name-value) - Whether to return only the saved kernel hash.
%       All outputs are empty on a miss. Never compute or write in this mode.
%       Default flag: false.
%   BeQuiet (name-value) - Whether to suppress progress and cache messages.
%       Use 0.5 to report cache reads and writes only.
%       Default message level: 0.5.
%
% Output arguments
%   Kernel - Localisation kernel.
%       Each degree l starts with order 0, followed by pairs (-m, m)
%       for m = 1 to l.
%       The first diagonal entry is the fractional area of the region.
%       Size: ((L+1)^2, (L+1)^2).
%   kernelHash - Identifier of the complete returned kernel, after any rotation.
%       Size: scalar string when available.
%
% Output files
%   KERNELC/KERNELC-<regionId>-L<L>-G<N>[-rotb].nc
%       N is the node count. Append -rotb only for rotation back.
%       Use the region ID or Outline followed by the hash of the vertices.
%       Cap<radius>X<longitude>Y<latitude> uses degrees rounded to six
%       decimal places. The calculation uses the original angles in radians.
%       SqPatch<north>_<south>_<west>_<east> uses the supplied radians.
%   sh_mode_i, sh_degree_i, sh_order_i - Indices, degrees and signed orders.
%       Axis 1 indexes MATLAB rows and axis 2 indexes columns.
%       netCDF size: (sh_mode_i), for i = 1, 2.
%   max_sh_degree - Maximum spherical harmonic degree.
%       netCDF size: scalar.
%   localisation_kernel - Returned kernel.
%       netCDF size: (sh_mode_2, sh_mode_1).
%   lon, lat - Boundary in the integration orientation.
%       netCDF size: (vertex).
%       Unit: degrees.
%   rotation_z, rotation_y - Optional applied angles -lonc and latc.
%       netCDF size: scalar.
%       Unit: degrees.
%   Global attributes: region_id, quadrature_degree, quadrature_node_count, rotated_back,
%   kernel_hash and date_created.
%   gausslegendrecof.mat
%
% Examples
%   Kernel = ulmo.slepian.kernelcp("greenland", 8, SaveData=false);
%   angles = deg2rad([30, 90, 10, 90]);
%   K = ulmo.slepian.kernelcp("sqpatch", 4, PatchParameters=angles, SaveData=false);
%   kernelcp_demo5
%
% See also
%   ulmo.slepian.glmalpha
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)
%   2023/11/11, FJ Simons (fjsimons@alum.mit.edu)
%   2017/05/26, Alain Plattner (plattner@alumni.ethz.ch)
%   2016/09/23, Chris Harig (charig@princeton.edu)

function [Kernel, kernelHash] = kernelcp(region, L, options)
    arguments (Input)
        region {mustBeNonempty}
        L (1, 1) {mustBeNumeric, mustBeInteger, mustBeNonnegative} = 12
        options.Upscale (1, 1) {mustBeNumeric, mustBeInteger, mustBeNonnegative}
        options.PatchParameters (1, :) {mustBeNumeric, mustBeReal, mustBeFinite, mustBeNonempty}
        options.IntegrationMethod (1, 1) string ...
            {mustBeMember(options.IntegrationMethod, ["GaussLegendre", "Grid"])} = "GaussLegendre"
        options.QuadratureDegree (1, 1) {mustBeNumeric, mustBeInteger, mustBeNonnegative}
        options.RotateBack (1, 1) logical = false
        options.ForceNew (1, 1) logical = false
        options.SaveData (1, 1) logical = true
        options.ReadMetadataOnly (1, 1) logical = false
        options.BeQuiet (1, 1) {mustBeNumericOrLogical} = 0.5
        options.CallChain {mustBeA(options.CallChain, 'cell')} = {}
    end

    arguments (Output)
        Kernel (:, :)
        kernelHash string
    end

    Kernel = [];
    kernelHash = strings(0, 0);

    useGrid = options.IntegrationMethod == "Grid";
    needHash = (~useGrid && options.SaveData) || nargout >= 2;
    assert(~useGrid || ~isfield(options, 'QuadratureDegree'), ...
        'ULMO:kernelcp:GridQuadratureDegree', ...
        'Specify QuadratureDegree only for Gauss-Legendre integration.');
    [region, patchParameters] = resolveKernelRegion(region, options);
    L = double(L);
    beQuiet = uint8(double(options.BeQuiet) * 2);
    callChain = [options.CallChain, {['ulmo.slepian.', mfilename]}];
    rotatedBack = options.RotateBack && isa(region, 'ulmo.region.GeoRegion') && ...
        ismember(region.Name, {'antarctica', 'contshelves'});

    if ~useGrid
        if ~isfield(options, 'QuadratureDegree')
            options.QuadratureDegree = 200;
        end
        nGL = max(double(options.QuadratureDegree), 2 * L);
        nNodes = ceil((nGL + 1) / 2);
        [outputPath, regionId] = locateKernelFile(L, region, patchParameters, nNodes, rotatedBack);
        cacheHit = false;
        if ~options.ForceNew
            [cacheHit, kernelHash] = inspectKernel(outputPath, needHash || options.ReadMetadataOnly);
        end
        if cacheHit && ~options.ReadMetadataOnly
            Kernel = ncread(outputPath, 'localisation_kernel');
            if needHash && isempty(kernelHash)
                kernelHash = ulmo.util.hashArray(Kernel);
                if options.SaveData
                    ncwriteatt(outputPath, '/', 'kernel_hash', char(kernelHash));
                end
            end
            if beQuiet <= 1
                fprintf('[ULMO>%s] Loaded %s.\n', ...
                    ulmo.util.formatCallChain(callChain), ulmo.util.formatFileLink(outputPath, 'localisation kernel'));
            end
            return
        end
    end

    if options.ReadMetadataOnly, return; end

    %% Computing the kernel matrix
    if beQuiet == 0
        t = tic;
        templine = 'this may take a while...';
        fprintf('[ULMO>%s] Computing localisation kernel, %s\n', ...
            ulmo.util.formatCallChain(callChain), templine);
    end

    if useGrid
        Kernel = kernelcpGrid(region, L, patchParameters, options.RotateBack);
    else
        [Kernel, XY, shDegree, shOrder, nNodes] = kernelcpGaussLegendre( ...
            region, L, patchParameters, nGL, options.SaveData);
    end

    if beQuiet == 0
        fprintf(repmat('\b', 1, length(templine) + 1));
        fprintf('took %.1f seconds.\n', toc(t));
    end

    % Restore the geographical orientation for the requested polar regions
    if rotatedBack
        [XY, lonc, latc] = feval(ulmo.region.regionFuncName(region.Name), ...
            "Upscale", region.Upscale, "Buffer", region.Buffer);

        Kernel = klmlmp2rot(Kernel, lonc, latc);
    else
        [lonc, latc] = deal(0);
    end

    %% Save the kernel
    if needHash, kernelHash = ulmo.util.hashArray(Kernel); end
    if useGrid || ~options.SaveData, return; end

    writeKernel(outputPath, regionId, nGL, nNodes, shDegree, shOrder, XY, Kernel, kernelHash, ...
        rotatedBack, -lonc, latc);

    if beQuiet <= 1
        fprintf('[ULMO>%s] Saved %s.\n', ...
            ulmo.util.formatCallChain(callChain), ulmo.util.formatFileLink(outputPath, 'localisation kernel'));
    end
end

%% Subfunctions
function [region, angles] = resolveKernelRegion(region, options)
    angles = [];
    if (ischar(region) || isStringScalar(region)) && any(strcmp(region, {'patch', 'sqpatch'}))
        assert(~isfield(options, 'Upscale'), 'ULMO:kernelcp:PatchUpscale', ...
            'Omit Upscale for a parameterised patch.');
        if strcmp(region, 'patch')
            angles = deg2rad([90, 75, 30]);
        else
            angles = deg2rad([30, 90, 10, 90]);
        end
        if isfield(options, 'PatchParameters')
            assert(numel(options.PatchParameters) == numel(angles), ...
                'ULMO:kernelcp:InvalidPatchParameters', ...
                'Supply %d angles for %s.', numel(angles), region);
            angles = options.PatchParameters;
        end
        if strcmp(region, 'patch')
            assert(angles(1) ~= 0 && angles(3) <= angles(1), ...
                'ULMO:kernelcp:PolarPatch', ...
                'The centre colatitude must be nonzero and at least the patch radius.');
        end
        return
    end

    assert(~isfield(options, 'PatchParameters'), 'ULMO:kernelcp:UnexpectedPatchParameters', ...
        'Specify PatchParameters only for "patch" or "sqpatch".');
    ulmo.region.mustBeRegionSpec(region, AcceptLonLat=true, AcceptConstructorCell=true);
    if isfield(options, 'Upscale')
        region = ulmo.region.resolveRegionSpec(region, DefaultUpscale=options.Upscale);
    else
        region = ulmo.region.resolveRegionSpec(region);
    end
end

function [path, regionId] = locateKernelFile(L, region, patchParameters, nNodes, rotatedBack)
if isnumeric(region)
    regionId = "Outline" + hash(region, 'sha1');
elseif isa(region, 'ulmo.region.GeoRegion')
    regionId = string(region.Id);
elseif strcmp(region, 'sqpatch')
    angles = arrayfun(@num2filename, patchParameters(:), UniformOutput = false);
    regionId = "SqPatch" + strjoin(angles, '_');
else
    angles = rad2deg(patchParameters);
    regionId = formatCapId(angles(3), [angles(2), 90 - angles(1)]);
end

name = "KERNELC-" + regionId + "-L" + L + "-G" + nNodes;
if rotatedBack
    name = name + "-rotb";
end

path = fullfile(getenv('IFILES'), "KERNELC", name + ".nc");
end

function [complete, kernelHash] = inspectKernel(path, needHash)
complete = false;
kernelHash = strings(0, 0);
if ~isfile(path), return; end

fileId = netcdf.open(path, 'NOWRITE');
closeFile = onCleanup(@() netcdf.close(fileId));
reqVars = ["sh_mode_1", "sh_degree_1", "sh_order_1", ...
    "sh_mode_2", "sh_degree_2", "sh_order_2", "max_sh_degree", ...
    "localisation_kernel", "lon", "lat"];
complete = ulmo.nc.hasVariables(fileId, reqVars);
if complete && needHash
    kernelHash = ulmo.nc.readTextAttribute(fileId, 'kernel_hash', AttributeMustExist=false);
end
end

function writeKernel(path, regionId, nGL, nNodes, degrees, orders, XY, kernel, kernelHash, ...
        rotatedBack, rotationZ, rotationY)
folder = fileparts(path);
if ~isfolder(folder), mkdir(folder); end
tmp = string(tempname(folder)) + ".nc";
cleanup = onCleanup(@() ulmo.util.deleteFileIfPresent(tmp));

ulmo.nc.writeShCoordinate(tmp, degrees, orders, Alias = 1);
ulmo.nc.writeShCoordinate(tmp, degrees, orders, Alias = 2);
ulmo.nc.writeVariable(tmp, 'lon', XY(:, 1), Dimensions = {'vertex'}, ...
    Attributes = {'long_name', 'boundary longitude in integration orientation', 'units', 'degrees_east'});
ulmo.nc.writeVariable(tmp, 'lat', XY(:, 2), Dimensions = {'vertex'}, ...
    Attributes = {'long_name', 'boundary latitude in integration orientation', 'units', 'degrees_north'});
ulmo.nc.writeVariable(tmp, 'localisation_kernel', kernel, Dimensions = {'sh_mode_1', 'sh_mode_2'}, ...
    Attributes = {'long_name', 'localisation kernel', 'coordinates', 'sh_degree_1 sh_order_1 sh_degree_2 sh_order_2'});

if rotatedBack
    comment = ['Active rotation from integration to geographical position following plm2rot. ', ...
        'First rotate about fixed z (positive from +y towards +x), ', ...
        'then about fixed y (positive from +x towards +z).'];
    ulmo.nc.writeVariable(tmp, 'rotation_z', double(rotationZ), ...
        Attributes = {'long_name', 'rotation back about fixed z', 'units', 'degrees', 'comment', comment});
    ulmo.nc.writeVariable(tmp, 'rotation_y', double(rotationY), ...
        Attributes = {'long_name', 'rotation back about fixed y', 'units', 'degrees', 'comment', comment});
end

ncwriteatt(tmp, '/', 'region_id', char(regionId));
ncwriteatt(tmp, '/', 'kernel_hash', char(kernelHash));
ncwriteatt(tmp, '/', 'quadrature_degree', int32(nGL));
ncwriteatt(tmp, '/', 'quadrature_node_count', int32(nNodes));
ncwriteatt(tmp, '/', 'rotated_back', uint8(rotatedBack));
ulmo.nc.writeCreationTime(tmp);

assert(~isfolder(path), 'ULMO:kernelcp:InvalidDestination', ...
    'Cannot replace the directory %s with a kernel file.', path);
movefile(tmp, path, 'f');
end

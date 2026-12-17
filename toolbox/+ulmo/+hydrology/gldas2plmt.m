%% GLDAS2PLMT - Computes spherical harmonic coefficients from native GLDAS grids.
%
% Syntax
%   [gldas, time] = ulmo.hydrology.gldas2plmt()
%   [gldas, time] = ulmo.hydrology.gldas2plmt(product, Lmax)
%   [gldas, time] = ulmo.hydrology.gldas2plmt(product, Lmax, timeRange)
%   [gldas, time] = ulmo.hydrology.gldas2plmt(__, "Name", value)
%
% Input arguments
%   product (optional) - GLDAS product identifier, "NOAH21" for monthly 1-degree Noah 2.1.
%       Default product: "NOAH21".
%   Lmax (optional) - Maximum spherical harmonic degree, an integer from 0 to 179.
%       Default degree: 60.
%   timeRange (optional) - Inclusive datetime or datenum limits on output midpoints.
%       Default range: [] (full record).
%   TimeStep (name-value) - "GRACE" for CSR RL06 degree-60 epochs including
%       synthetic gaps, [] or "midmonth" for native months, or a positive
%       number of days or duration for fixed steps.
%       Default schedule: "GRACE".
%   Interpolation (name-value) - "linear" or "mean" for fixed steps.
%       Default method: "linear".
%   Component (name-value) - "soil", "canopy", "snow" or "total" for their sum.
%       Default component: "total".
%   Quantity (name-value) - "SD" for surface load in kg/m^2, "POT" for
%       geoid height in metres or "GRAV" for dimensionless Stokes coefficients.
%       Default quantity: "SD".
%   RemoveDegreeZero (name-value) - Whether to set the degree-zero coefficients
%       to zero for covered epochs.
%       Default flag: false.
%   LoveNumSource (name-value) - Source of loading Love numbers for conversion.
%       Default source: "ISSM".
%   EquatorRadius (name-value) - Reference equatorial radius for Stokes coefficients.
%       Unit: m.
%       Default radius: 6371e3.
%   OutputFormat (name-value) - "timefirst" or "traditional".
%       Default layout: "timefirst".
%   ForceNew (name-value) - Whether to recompute both grids and coefficients.
%       Default flag: false.
%   SaveData (name-value) - Whether to save grids and coefficients.
%       Cache reads remain available when saving is disabled.
%       Default flag: true.
%   BeQuiet (name-value) - Whether to suppress messages. Use
%       false for all messages, 0.5 for cache reads and writes, or true for none.
%       Default level: 0.5.
%   CallChain (name-value) - Calling function names for diagnostic messages.
%       Default chain: {}.
%
% Output arguments
%   gldas - Spherical harmonic coefficients for the requested quantity.
%       At each time, the columns [l, m, C, S] give the degree, order,
%       cosine coefficient and sine coefficient, respectively.
%       Size: (nTimes, addmup(Lmax), 4) for "timefirst" or
%       (addmup(Lmax), 4, nTimes) for "traditional".
%       Units of C and S: kg/m^2 for surface load, m for geoid height or
%       dimensionless for Stokes coefficients.
%   time - Epoch midpoints or interpolation times as datetime values.
%       Size: (nTimes, 1).
%
% Output file content
%   IFILES/GLDAS/<product>/SH/<product>-<component>[-<timeConfig>]-L<Lmax>.nc
%   The filename omits -<timeConfig> for native monthly means
%   (TimeStep = [] or TimeStep = "midmonth").
%   gldas_load - Surface load in kg/m^2 for the full record, including degree zero.
%       Size: (time, sh_mode) in netCDF, one real coefficient per mode.
%   sh_mode, sh_degree, sh_order - One-based mode index, degree and signed order.
%       Negative orders identify cosine coefficients and positive orders identify
%       sine coefficients. Order zero identifies the zonal coefficient.
%   max_sh_degree - Maximum degree of the expansion.
%   time, time_bounds - Midpoints and bounds of means, or sample times alone
%       for linear interpolation, in seconds since 2000-01-01 00:00:00.
%   creation_time - UTC creation time in seconds since 1970-01-01 00:00:00.
%
% Notes
%   Masked cells and latitudes south of 60°S contribute zero. An all-NaN
%   epoch retains its time, degree and order labels, and NaN coefficients.
%
% See also
%   ulmo.hydrology.gldas2lonlatt, convertgravity
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function [gldas, time] = gldas2plmt(product, Lmax, timeRange, options)

arguments (Input)
    product (1, 1) ulmo.hydrology.GLDASProduct = "NOAH21"
    Lmax (1, 1) double {mustBeInteger, mustBeNonnegative, mustBeLessThan(Lmax, 180)} = 60
    timeRange {mustBeTimeRange} = []
    options.TimeStep {mustBeTimeStep} = "GRACE"
    options.Interpolation (1, 1) string ...
        {mustBeMember(options.Interpolation, ["linear", "mean"])} = "linear"
    options.Component (1, 1) string ...
        {mustBeMember(options.Component, ["total", "soil", "canopy", "snow"])} = "total"
    options.Quantity (1, 1) string {mustBeMember(options.Quantity, ["GRAV", "POT", "SD"])} = "SD"
    options.RemoveDegreeZero (1, 1) logical = false
    options.LoveNumSource (1, 1) string = "ISSM"
    options.EquatorRadius (1, 1) double {mustBeFinite, mustBePositive} = 6371e3
    options.OutputFormat (1, 1) string ...
        {mustBeMember(options.OutputFormat, ["timefirst", "traditional"])} = "timefirst"
    options.ForceNew (1, 1) logical = false
    options.SaveData (1, 1) logical = true
    options.BeQuiet (1, 1) {mustBeNumericOrLogical} = 0.5
    options.CallChain cell = {}
end

callChain = [options.CallChain, {'ulmo.hydrology.gldas2plmt'}];
path = locateGldasOutputPath(product, options.Component, options.TimeStep, options.Interpolation, Lmax = Lmax);
if ~options.ForceNew && isfile(path) && hasHarmonicVariables(path)
    if options.BeQuiet <= 0.5
        fprintf('[ULMO>%s] Loading %s\n', callchaintext(callChain), filehref(path, char(product)));
    end
    [gldas, time] = readHarmonicCache(path, timeRange);
else
    % A saved transform covers the full record, even for a subset request.
    gridArgs = {'TimeStep', options.TimeStep, 'Interpolation', options.Interpolation, ...
        'Component', options.Component, 'OutputFormat', 'ndgrid', 'ForceNew', options.ForceNew, ...
        'SaveData', options.SaveData, 'BeQuiet', options.BeQuiet, 'CallChain', callChain};
    if options.SaveData
        [gldasGrid, ~, time, lon, lat, timeBound] = ulmo.hydrology.gldas2lonlatt(product, [], gridArgs{:});
    else
        [gldasGrid, ~, time, lon, lat] = ulmo.hydrology.gldas2lonlatt(product, timeRange, gridArgs{:});
    end
    gldas = gldasXyz2plmt(gldasGrid, lon, lat, Lmax);

    if options.SaveData
        saveHarmonicCache(path, gldas, time, timeBound, Lmax, product, options.Component);
        if options.BeQuiet <= 0.5
            fprintf('[ULMO>%s] Saved %s\n', callchaintext(callChain), filehref(path, char(product)));
        end
        if ~isempty(timeRange)
            [time, idxs] = selectTimeRange(time, timeRange);
            gldas = gldas(idxs, :, :);
        end
    end
end

covered = ~isnan(gldas(:, 1, 3));
if options.RemoveDegreeZero
    gldas(covered, 1, 3:4) = 0;
end

if options.Quantity ~= "SD" && any(covered)
    % Use four columns so lovenumber receives a single vector of degrees.
    shlmcs = convertgravity(reshape(gldas, [], 4), "SD", options.Quantity, ...
        LoveNumSource = options.LoveNumSource, EquatorRadius = options.EquatorRadius);
    gldas = reshape(shlmcs, size(gldas));
end

if options.OutputFormat == "traditional"
    gldas = permute(gldas, [2, 3, 1]);
end
end

%% GLDASXYZ2PLMT - Computes spherical harmonic coefficients of GLDAS surface load.
function gldasShlmcs = gldasXyz2plmt(gldasGrid, lon, lat, Lmax)

arguments (Input)
    gldasGrid (:, :, :) double
    lon (:, 1) double
    lat (1, :) double
    Lmax (1, 1) double {mustBeInteger, mustBeNonnegative, mustBeLessThan(Lmax, 180)}
end

assert(isequal(size(gldasGrid, [1, 2]), [360, 150]) && ...
    numel(lon) == 360 && numel(lat) == 150 && ...
    all(abs(lon - (-179.5:179.5).') < 1e-6) && all(abs(lat - (-59.5:89.5)) < 1e-6), ...
    'ULMO:gldas2plmt:InvalidGrid', 'Expected the native 1-degree GLDAS Noah grid.');

% Keep the degree and order labels even when an epoch has no coverage
[shOrders, ~, ~, shlmcsTemplate] = addmon(Lmax);
shlmcsTemplate(:, 3:4) = NaN;
nTimes = size(gldasGrid, 3);
gldasShlmcs = repmat(permute(shlmcsTemplate, [3, 1, 2]), nTimes, 1, 1);

% Sample each latitude band at 0.25 degrees for Simpson integration.
samplePerDegree = 4;
latSamples = 90:-1 / samplePerDegree:-90;
cellIdxs = min(floor((0:numel(latSamples) - 1) / samplePerDegree) + 1, 180);
boundaryRows = 1 + samplePerDegree:samplePerDegree:numel(latSamples) - 1;
boundaryCells = cellIdxs(boundaryRows);

% Shift the longitude origin to 0.5°E and integrate over each 1-degree cell.
lonCorrection = exp(-1i * shOrders * deg2rad(0.5)) .* sinc(shOrders / 360);
for iTime = 1:nTimes
    gldasGridSlice = gldasGrid(:, :, iTime);

    masked = isnan(gldasGridSlice);
    if all(masked, 'all')
        continue
    end
    gldasGridSlice(masked) = 0;

    % xyz2plm expects north-to-south rows and a repeated first longitude.
    nativeCells = gldasGridSlice([181:360, 1:181], end:-1:1).';
    globalCells = [nativeCells; zeros(30, size(nativeCells, 2))];
    samples = globalCells(cellIdxs, :);
    % Average both sides of each shared boundary, including 60°S.
    samples(boundaryRows, :) = (globalCells(boundaryCells - 1, :) + globalCells(boundaryCells, :)) / 2;

    lmcosi = xyz2plm(samples, Lmax, 'simpson', latSamples);
    corrected = complex(lmcosi(:, 3), -lmcosi(:, 4)) .* lonCorrection;
    gldasShlmcs(iTime, :, 3) = real(corrected);
    gldasShlmcs(iTime, :, 4) = -imag(corrected);
end
end

%% Subfunctions
function complete = hasHarmonicVariables(path)
info = ncinfo(path);
required = {'time', 'sh_degree', 'sh_order', 'gldas_load'};
complete = all(ismember(required, {info.Variables.Name}));
end

function [landLoadShlmcs, time] = readHarmonicCache(path, timeRange)
time = datetime(2000, 1, 1) + seconds(ncread(path, 'time'));
[time, idxs] = selectTimeRange(time, timeRange);
shDegree = double(ncread(path, 'sh_degree'));
shOrder = double(ncread(path, 'sh_order'));

% Nonnegative orders give the [l, m] row labels in degree-major order.
rows = find(shOrder >= 0);
landLoadShlmcs = zeros(numel(idxs), numel(rows), 4);
if isempty(idxs)
    return
end
landLoadShmode = ncread(path, 'gldas_load', [1, idxs(1)], [numel(shOrder), numel(idxs)]);
landLoadShlmcs(:, :, 1) = repmat(shDegree(rows).', numel(idxs), 1);
landLoadShlmcs(:, :, 2) = repmat(shOrder(rows).', numel(idxs), 1);

% Within each degree, cosine and sine modes lie at equal offsets from order zero.
cosine = rows - 2 * shOrder(rows);
sine = shOrder(rows) > 0;
landLoadShlmcs(:, :, 3) = landLoadShmode(cosine, :).';
landLoadShlmcs(:, sine, 4) = landLoadShmode(rows(sine), :).';
% Zonal sine coefficients are implicit zeros only for covered epochs.
landLoadShlmcs(isnan(landLoadShmode(1, :)), :, 4) = NaN;
end

function saveHarmonicCache(path, landLoadShlmcs, time, timeBound, Lmax, product, component)
folder = fileparts(path);
if ~isfolder(folder)
    mkdir(folder);
end
tmpPath = [tempname(folder), '.nc'];
cleanup = onCleanup(@() deletefileifpresent(tmpPath));

ulmo.nc.writeTimeAxis(tmpPath, time, timeBound);
ulmo.nc.writeShAxis(tmpPath, Lmax);
ncwriteatt(tmpPath, '/', 'product', char(product));
ncwriteatt(tmpPath, '/', 'component', char(component));

% Pack [C, S] in Slepian basis row order, omitting the zonal sine coefficients.
[~, ~, ~, ~, ~, ~, ~, ~, ~, indices] = addmon(Lmax);
landLoadShcs = reshape(landLoadShlmcs(:, :, 3:4), numel(time), []);
landLoadShmode = landLoadShcs(:, indices).';
nModes = numel(indices);
nccreate(tmpPath, 'gldas_load', Dimensions = {'sh_mode', nModes, 'time', numel(time)}, ...
    Datatype = 'double', FillValue = NaN, ChunkSize = [nModes, 1], DeflateLevel = 4, Shuffle = true);
ncwriteatt(tmpPath, 'gldas_load', 'long_name', 'water mass per unit area over land');
ncwriteatt(tmpPath, 'gldas_load', 'units', 'kg m-2');
ncwriteatt(tmpPath, 'gldas_load', 'coordinates', 'sh_degree sh_order');
if ~isempty(timeBound)
    ncwriteatt(tmpPath, 'gldas_load', 'cell_methods', 'time: mean');
end
ncwrite(tmpPath, 'gldas_load', landLoadShmode);

ulmo.nc.writeCreationTime(tmpPath);
movefile(tmpPath, path, 'f');
end

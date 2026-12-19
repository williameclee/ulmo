%% ESM2PLMT - Loads native or temporally resampled ESAESM2 fields.
% Reads signed-order Stokes coefficients. Use PREPAREESM to import GFC files.
%
% Syntax
%   [esm, time] = esm2plmt(comp)
%   [esm, time] = esm2plmt(comp, timeRange, timeStep)
%   [esm, time] = esm2plmt("H", timeRange, "GRACE", Quantity="GRAV", Loutput=60)
%   [esm, time] = esm2plmt("O", [], days(1), Interpolation="mean")
%
% Input arguments
%   comp - ESAESM2 component identifier.
%       Options: 'A', 'O', 'H', 'I', 'S', 'AOHIS'.
%   timeRange (optional) - Inclusive time range applied to returned timestamps.
%       Two-element datetime or datenum vector. Empty returns all dates.
%       Default range: [].
%   timeStep (optional) - Temporal sampling interval or averaging schedule.
%       [] or "" returns native six-hour samples. "midmonth" averages calendar
%       months. "GRACE" uses CSR RL06 degree-60 epochs with synthetic gaps.
%       Supply a positive number of days or a duration for a fixed step.
%       Default step: [].
%   Interpolation (name-value) - INTERP1 method or "mean" for fixed steps.
%       Fixed steps start at the first native timestamp. Means use half-open
%       windows and return their midpoints. Named schedules always use means.
%       Default method: "linear".
%   Quantity (name-value) - Physical quantity represented by the coefficients.
%       'GRAV' returns dimensionless Stokes coefficients.
%       'POT' returns geoid height in metres.
%       'SD' returns surface load in kg/m^2, equivalent to mm of fresh water.
%       Default quantity: 'SD'.
%   Loutput (name-value) - Maximum output degree, an integer from 0 to 180.
%       Default degree: 180 (native six-hour ESAESM2 degree).
%   OutputFormat (name-value) - 'timefirst' or 'traditional'.
%       Default format: 'timefirst'.
%   TimeFormat (name-value) - 'datenum' or 'datetime'.
%       Default format: 'datetime'.
%   ForceNew (name-value) - Whether to rebuild resampled caches from the prepared NetCDF file.
%       Default option: false.
%   SaveData (name-value) - Whether to save resampled NetCDF caches.
%       Default option: true.
%   BeQuiet (name-value) - Whether to suppress cache progress messages.
%       Default option: 0.5 (report cache reads and writes).
%
% Input file content
%   $IFILES/ESM/ESAESM2/ESAESM2_COMPONENT.nc, written by PREPAREESM:
%   esm_stokes - Dimensionless Stokes coefficients in signed order.
%       Size in file: (time, sh_mode).
%   time - Timestamps.
%   equator_radius - Equatorial reference radius in metres.
%
% Output arguments
%   esm - Degree, order, cosine, sine coefficient columns.
%       Size: (N, M, 4), or (M, 4, N) for 'traditional'.
%       M = (Loutput + 1) * (Loutput + 2) / 2.
%   time - Sample timestamps or epoch midpoints, size (N, 1), in TimeFormat.
%
% Output file content
%   $IFILES/ESM/ESAESM2/ESAESM2_COMPONENT-T*.nc stores resampled Stokes
%   coefficients for the full record at native degree, with the same layout
%   and reference radius as the prepared input.
%   time_bounds - Start and exclusive end of each epoch, for means only.
%   creation_time - Cache creation time.
%
% Data sources
%   ESAESM2. https://isdc-data.gfz.de/future_missions/esaesm/ESAESM2/
%
% See also
%   PREPAREESM, PROCESSFIELDTIME, NORMALISETIMECONFIG, CONVERTGRAVITY
%
% Created by
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

function [esm, time] = esm2plmt(comp, timeRange, timeStep, options)

arguments (Input)
    comp (1, 1) string {mustBeMember(comp, ["A", "O", "H", "I", "S", "AOHIS"])}
    timeRange {mustBeTimeRange} = []
    timeStep = []
    options.Interpolation (1, 1) string = "linear"
    options.Quantity (1, 1) string {mustBeMember(options.Quantity, ["GRAV", "POT", "SD"])} = "SD"
    options.Loutput (1, 1) double ...
        {mustBeInteger, mustBeNonnegative, mustBeLessThanOrEqual(options.Loutput, 180)} = 180
    options.OutputFormat (1, 1) string ...
        {mustBeMember(options.OutputFormat, ["timefirst", "traditional"])} = "timefirst"
    options.TimeFormat DateFormat = "datetime"
    options.ForceNew (1, 1) logical = false
    options.SaveData (1, 1) logical = true
    options.BeQuiet (1, 1) {mustBeNumericOrLogical} = 0.5
end

% Normalise selection limits before cache lookup or native-data reads.
if ~isempty(timeRange)

    if isnumeric(timeRange)
        timeRange = datetime(timeRange, 'ConvertFrom', 'datenum');
    end

    assert(~any(isnat(timeRange) | isinf(timeRange)) && isempty(timeRange.TimeZone), ...
        'ULMO:esm2plmt:InvalidTimeRange', 'Use finite, unzoned UTC time limits.');
end

[timeStep, method, ~, timeConfig] = normalisetimeconfig(timeStep, options.Interpolation);

% Resolve prepared inputs and derived products under the configured data root
dataFolder = fullfile(getenv('IFILES'), 'ESM', 'ESAESM2');
product = fullfile(dataFolder, "ESAESM2_" + comp);
inPath = product + ".nc";
outPath = product + "-" + timeConfig + ".nc";
required = ["time", "esm_stokes", "equator_radius"];
useCache = ~isempty(timeStep) && ~options.ForceNew && ulmo.nc.hasVariables(outPath, required);
needsResampling = ~isempty(timeStep) && ~useCache;

if useCache
    inPath = outPath;
else
    assert(isfile(inPath), 'ULMO:esm2plmt:MissingPreparedData', ...
        'Prepared ESM file is missing: %s. Import the source folder with prepareesm first.', inPath);
    assert(ulmo.nc.hasVariables(inPath, required), 'ULMO:esm2plmt:InvalidPreparedData', ...
        'Required ESM variables are missing from %s. Convert the file or reimport with prepareesm.', inPath);
end

if needsResampling
    inTime = ulmo.nc.readTimeAxis(inPath);
    assert(all(mod(hours(inTime - datetime(2000, 1, 1)), 6) == 0), ...
        'ULMO:esm2plmt:InvalidPreparedData', 'Prepared samples must lie on the six-hour grid.');

    % Process the full native record with time along the third dimension.
    data.esm = ulmo.nc.readShmodeVariable(inPath, "esm_stokes");
    nModes = size(data.esm, 1);
    data.esm = reshape(data.esm, nModes, 1, []);
    [data, time, timeBound] = processfieldtime(data, inTime, timeStep, method);
    esmShmode = reshape(data.esm, nModes, []);
else
    [esm, time] = readSelected(inPath, timeRange, options.Loutput);
    if useCache
        reportcache('Loaded', outPath, options.BeQuiet);
    end
end

% Read the reference radius only for conversion or a new temporal cache.
saveCache = needsResampling && options.SaveData && ~isempty(time);
equatorRadius = [];
if saveCache || (options.Quantity ~= "GRAV" && ~isempty(time))
    equatorRadius = ncread(inPath, 'equator_radius');
    validateattributes(equatorRadius, {'double'}, {'scalar', 'positive', 'finite'});
end
if saveCache
    saveTemporalCache(outPath, esmShmode, time, timeBound, equatorRadius);
    reportcache('Saved', outPath, options.BeQuiet);
end

if needsResampling
    % Select the requested times and degrees before restoring [l, m, C, S].
    if ~isempty(timeRange)
        keep = time >= timeRange(1) & time <= timeRange(2);
        esmShmode = esmShmode(:, keep);
        time = time(keep);
    end
    nOutputModes = (options.Loutput + 1)^2;
    if nOutputModes < nModes
        esmShmode = esmShmode(1:nOutputModes, :);
    end
    esm = ulmo.sh.shmode2shlmcs(esmShmode);
end

[esm, time] = formatOutput(esm, time, equatorRadius, options);
end

%% Subfunctions
% Read the same signed-order layout for prepared samples and cached means.
function [esm, time] = readSelected(path, timeRange, Loutput)
time = ulmo.nc.readTimeAxis(path);
timeSlice = [1, numel(time)];
if ~isempty(timeRange)
    idxs = find(time >= timeRange(1) & time <= timeRange(2));
    time = time(idxs, :);
    if isempty(idxs)
        timeSlice = [1, 0];
    else
        timeSlice = [idxs(1), numel(idxs)];
    end
end

esm = ulmo.nc.readShmodeVariable(path, "esm_stokes", TimeSlice = timeSlice, ...
    Lmax = Loutput, ShFormat = "lmcs", DimensionOrder = "timefirst");
end

% Replace the cache only after writing the complete native Stokes record.
function saveTemporalCache(path, esmShmode, time, timeBound, equatorRadius)
tmpPath = string(tempname(fileparts(path))) + ".nc";
cleanup = onCleanup(@() deletefileifpresent(tmpPath));
[nModes, nTimes] = size(esmShmode);
ulmo.nc.writeTimeAxis(tmpPath, time, timeBound);
ulmo.nc.writeShAxis(tmpPath, sqrt(nModes) - 1);
ulmo.nc.writeVariable(tmpPath, "equator_radius", equatorRadius, ...
    Attributes = {'long_name', 'equatorial reference radius', 'units', 'm'});
ulmo.nc.writeShmodeVariable(tmpPath, "esm_stokes", esmShmode, ...
    LongName = "ESAESM2 Stokes coefficients", Units = "1", ...
    ChunkSize = [min(nModes, 1024), min(nTimes, 8)], DeflateLevel = 4, Shuffle = true);
if ~isempty(timeBound)
    ncwriteatt(tmpPath, 'esm_stokes', 'cell_methods', 'time: mean');
end
ulmo.nc.writeCreationTime(tmpPath);
movefile(tmpPath, path, 'f');
end

% Report cache activity for both verbose and default intermediate verbosity.
function reportcache(action, path, beQuiet)

if beQuiet < 1
    fprintf('[ULMO>esm2plmt] %s %s.\n', action, path);
end

end

function [esmShlmcs, time] = formatOutput(esmShlmcs, time, equatorRadius, options)
if options.Quantity ~= "GRAV" && ~isempty(time)
    esmShlmcs = convertgravity(esmShlmcs, "GRAV", options.Quantity, ...
        EquatorRadius=equatorRadius, LoveNumSource="ISSM");
end

% Apply date and array-layout conventions only after constructing the output.
if options.TimeFormat == DateFormat.datenum
    time = datenum(time); %#ok<DATNM>
end

time = time(:);

if options.OutputFormat == "traditional"
    esmShlmcs = permute(esmShlmcs, [2, 3, 1]);
end

end

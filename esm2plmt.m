%% ESM2PLMT - Loads cached six-hour or monthly ESAESM2 fields.
% Reads signed-order Stokes coefficients. Use PREPAREESM to import GFC files.
%
% Syntax
%   [esm, time] = esm2plmt(comp)
%   [esm, time] = esm2plmt(comp, timeRange, timeStep)
%   [esm, time] = esm2plmt("H", timeRange, "midmonth", ...
%       Quantity="GRAV", Loutput=60)
%
% Input arguments
%   comp - ESAESM2 component identifier.
%       Options: 'A', 'O', 'H', 'I', 'S', 'AOHIS'.
%   timeRange (optional) - Inclusive time range applied to returned timestamps.
%       Two-element datetime or datenum vector. Empty returns all dates.
%       Default range: [].
%   timeStep (optional) - Temporal averaging step as char or string scalar.
%       '' returns six-hour fields; 'midmonth' returns calendar-month means.
%       Default step: ''.
%   Quantity (name-value) - Physical quantity represented by the coefficients.
%       'GRAV' returns dimensionless Stokes coefficients.
%       'POT' returns geoid height in metres.
%       'SD' returns surface load in kg/m^2, equivalent to mm of fresh water.
%       Default quantity: 'SD'.
%   Loutput (name-value) - Maximum output degree. Empty keeps source degree.
%       Larger values pad coefficient columns with NaN. Default degree: [].
%   OutputFormat (name-value) - 'timefirst' or 'traditional'.
%       Default format: 'timefirst'.
%   TimeFormat (name-value) - 'datenum' or 'datetime'.
%       Default format: 'datetime'.
%   ForceNew (name-value) - Whether to rebuild averaged caches from the prepared NetCDF file.
%       Default option: false.
%   SaveData (name-value) - Whether to save averaged NetCDF caches.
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
%   $IFILES/ESM/ESAESM2/ESAESM2_COMPONENT-Tmidmonth.nc stores monthly
%   Stokes coefficients at native degree with the same layout and reference
%   radius as the prepared input, plus the cache creation time (creation_time).
%
% Data sources
%   ESAESM2. https://isdc-data.gfz.de/future_missions/esaesm/ESAESM2/
%
% See also
%   PREPAREESM, CONVERTGRAVITY
%
% Created by
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

function [esm, time] = esm2plmt(comp, timeRange, timeStep, options)

arguments (Input)
    comp (1, 1) string {mustBeMember(comp, ["A", "O", "H", "I", "S", "AOHIS"])}
    timeRange {mustBeTimeRange} = []
    timeStep (1, 1) string {mustBeMember(timeStep, ["", "midmonth"])} = ""
    options.Quantity (1, 1) string {mustBeMember(options.Quantity, ["GRAV", "POT", "SD"])} = "SD"
    options.Loutput double = []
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

if ~isempty(options.Loutput)
    validateattributes(options.Loutput, {'double'}, {'scalar', 'integer', 'nonnegative', 'finite'});
end

% Resolve prepared inputs and derived products under the configured data root.
dataRoot = getenv('IFILES');
assert(~isempty(dataRoot), 'ULMO:esm2plmt:MissingDataRoot', 'Set IFILES before reading ESM fields.');
dataFolder = fullfile(dataRoot, 'ESM', 'ESAESM2');
product = fullfile(dataFolder, "ESAESM2_" + comp);
sourcePath = product + ".nc";
cachePath = product + "-T" + timeStep + ".nc";
required = ["time", "esm_stokes"];
if options.Quantity ~= "GRAV"
    required(end + 1) = "equator_radius";
end
useCache = timeStep ~= "" && ~options.ForceNew && ulmo.nc.hasVariables(cachePath, required);
computeMeans = timeStep ~= "" && ~useCache;

if useCache
    sourcePath = cachePath;
else
    assert(isfile(sourcePath), 'ULMO:esm2plmt:MissingPreparedData', ...
        'Prepared ESM file is missing: %s. Import the source folder with prepareesm first.', sourcePath);
    if computeMeans && options.SaveData && options.Quantity == "GRAV"
        required(end + 1) = "equator_radius";
    end
    assert(ulmo.nc.hasVariables(sourcePath, required), 'ULMO:esm2plmt:InvalidPreparedData', ...
        'Required ESM variables are missing from %s. Convert the file or reimport with prepareesm.', sourcePath);
end

if computeMeans
    inTime = ulmo.nc.readTimeAxis(sourcePath);
    timeBound = ulmo.time.buildEpochBounds(inTime, timeStep, []);
    [coeffs, time, labels] = averagefile(sourcePath, timeBound);
else
    [esm, time] = readSelected(sourcePath, timeRange, options.Loutput);
    if useCache
        reportcache('Loaded', cachePath, options.BeQuiet);
    end
end

% Read the reference radius only for conversion or a new monthly cache.
saveCache = computeMeans && options.SaveData && ~isempty(time);
equatorRadius = [];
if saveCache || (options.Quantity ~= "GRAV" && ~isempty(time))
    equatorRadius = ncread(sourcePath, 'equator_radius');
    validateattributes(equatorRadius, {'double'}, {'scalar', 'positive', 'finite'});
end
if saveCache
    writeshnc(cachePath, coeffs, [], time, "GRAV", Labels=labels, Attributes={'equatorRadius', equatorRadius});
    reportcache('Saved', cachePath, options.BeQuiet);
end

if computeMeans
    % Newly computed means cover the full record at native degree.
    if ~isempty(timeRange)
        keep = time >= timeRange(1) & time <= timeRange(2);
        coeffs = coeffs(:, :, keep);
        time = time(keep);
    end
    esm = cat(3, repmat(reshape(labels, 1, [], 2), numel(time), 1, 1), permute(coeffs, [3, 1, 2]));
end

[esm, time] = formatoutput(esm, time, equatorRadius, options);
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

% Read one half-open window at a time to bound memory use.
function [coeffs, dates, labels] = averagefile(path, timeBound)
labels = [double(ncread(path, 'degree')), double(ncread(path, 'order'))];
dates = mean(timeBound, 2);
coeffs = nan(size(labels, 1), 2, size(timeBound, 1));

for iEpoch = 1:size(timeBound, 1)
    bound = timeBound(iEpoch, :);
    [raw, rawTime] = readnative(path, bound, [], true);
    if ~isempty(rawTime)
        coeffs(:, :, iEpoch) = ulmo.time.averageTemporal(rawTime, raw, bound);
    end
end
end

% Read compact native Stokes coefficients and validate the ESAESM2 cadence.
function [coeffs, dates, labels] = readnative(path, timeRange, degree, exclusive)
[coeffs, ~, dates, labels] = readshnc(path, timeRange, degree, ...
    'OutputFormat', 'compact', 'EndExclusive', exclusive);
assert(all(mod(hours(dates - datetime(2000, 1, 1)), 6) == 0), ...
    'ULMO:esm2plmt:InvalidPreparedData', 'Prepared samples must lie on the six-hour grid.');
end

% Report cache activity for both verbose and default intermediate verbosity.
function reportcache(action, path, beQuiet)

if beQuiet < 1
    fprintf('[ULMO>esm2plmt] %s %s.\n', action, path);
end

end

function [esmShlmcs, time] = formatoutput(esmShlmcs, time, equatorRadius, options)
% Limit newly computed means to the requested degree before conversion.
nRows = size(esmShlmcs, 2);
if ~isempty(options.Loutput)
    nRows = (options.Loutput + 1) * (options.Loutput + 2) / 2;
    if nRows < size(esmShlmcs, 2)
        esmShlmcs = esmShlmcs(:, 1:nRows, :);
    end
end

if options.Quantity ~= "GRAV" && ~isempty(time)
    esmShlmcs = convertgravity(esmShlmcs, "GRAV", options.Quantity, ...
        EquatorRadius=equatorRadius, LoveNumSource="ISSM");
end

% Keep degree and order labels for padded rows even when coefficients are missing.
if nRows > size(esmShlmcs, 2)
    labels = harmoniclabels(options.Loutput);
    extra = size(esmShlmcs, 2) + 1:nRows;
    padding = nan(numel(time), numel(extra), 4);
    padding(:, :, 1:2) = repmat(reshape(labels(extra, :), 1, [], 2), numel(time), 1, 1);
    esmShlmcs = cat(2, esmShlmcs, padding);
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

% Enumerate degree-major (l,m) pairs using triangular row offsets.
function labels = harmoniclabels(degree)
labels = zeros((degree + 1) * (degree + 2) / 2, 2);

for l = 0:degree
    rows = l * (l + 1) / 2 + (1:l + 1);
    labels(rows, :) = [repmat(l, l + 1, 1), (0:l)'];
end

end

%% ESM2PLMT - Loads cached six-hour or monthly ESAESM2 fields.
% Loads a prepared compact harmonic NetCDF file; use PREPAREESM to import GFC files.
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
%   degree, order - uint16 vectors, stored once on the lm dimension.
%   coefficients - Native-degree dimensionless Stokes values. Size: (M, 2, N).
%       Dimensions: lm, cs (cosine then sine), time. Precision: double.
%   time - Double seconds since 2000-01-01 00:00:00 UTC. Size: (N, 1).
%   equatorRadius (global attribute) - Constant reference radius, metres.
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
% Notes
%   Quantity conversion applies only to the selected times and degrees.
%   A month is included when its midpoint falls between the first and last
%   native timestamps, inclusive. Each mean uses the available samples in
%   [month start, next month start). Empty months retain NaN coefficients.
%   If the record spans no monthly midpoint, no monthly cache is written.
%   No WGS84 subtraction, demeaning, low-degree replacement, de-aliasing,
%   GIA correction or filtering is applied. C00 and degree 1 are preserved.
%
% Data sources
%   ESAESM2. https://isdc-data.gfz.de/future_missions/esaesm/ESAESM2/
%
% See also
%   PREPAREESM, ulmo.time.buildEpochBounds, ulmo.time.averageTemporal, CONVERTGRAVITY
%
% Created by
%   2026/10/31, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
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
    useCache = timeStep ~= "" && ~options.ForceNew && ...
        ulmo.nc.hasVariables(cachePath, ["time", "degree", "order", "coefficients"]);

    % Read only the selected Stokes coefficients, except when computing new means.
    computeMeans = timeStep ~= "" && ~useCache;
    if useCache
        sourcePath = cachePath;
        [esm, ~, time, labels] = readshnc(sourcePath, timeRange, options.Loutput, OutputFormat="compact");
        reportcache('Loaded', cachePath, options.BeQuiet);
    else
        assert(isfile(sourcePath), 'ULMO:esm2plmt:MissingPreparedData', ...
            'Prepared ESM file is missing: %s. Import the source folder with prepareesm first.', sourcePath);
        if computeMeans
            inTime = ulmo.nc.readTimeAxis(sourcePath);
            timeBound = ulmo.time.buildEpochBounds(inTime, timeStep, []);
            [esm, time, labels] = averagefile(sourcePath, timeBound);
        else
            [esm, time, labels] = readnative(sourcePath, timeRange, options.Loutput, false);
        end
    end

    % Keep the cache usable for conversion even without the prepared file.
    saveCache = computeMeans && options.SaveData && ~isempty(time);
    radius = [];
    if saveCache || (options.Quantity ~= "GRAV" && ~isempty(time))
        radius = ncreadatt(sourcePath, '/', 'equatorRadius');
        validateattributes(radius, {'double'}, {'scalar', 'positive', 'finite'});
    end

    if saveCache
        writeshnc(cachePath, esm, [], time, "GRAV", Labels=labels, Attributes={'equatorRadius', radius});
        reportcache('Saved', cachePath, options.BeQuiet);
    end

    % Newly computed means still cover the full record at native degree.
    if computeMeans && ~isempty(timeRange)
        keep = time >= timeRange(1) & time <= timeRange(2);
        esm = esm(:, :, keep);
        time = time(keep);
    end

    [esm, time] = formatoutput(esm, labels, time, radius, options);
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

function [esmShlmcs, time] = formatoutput(esmShcs, labels, time, radius, options)
    % Apply degree selection while compact, then expand labels for lmcosi.
    nRows = size(labels, 1);

    if ~isempty(options.Loutput)
        labels = harmoniclabels(options.Loutput);
        nRows = min(nRows, size(labels, 1));
    end

    % Convert only the available modes before padding to the requested degree.
    if nRows < size(esmShcs, 1)
        esmShcs = esmShcs(1:nRows, :, :);
    end

    if options.Quantity ~= "GRAV" && ~isempty(time)
        factors = convertgravity([labels(1:nRows, :), ones(nRows, 2)], "GRAV", options.Quantity, ...
            EquatorRadius=radius, LoveNumSource="ISSM");
        esmShcs = esmShcs .* factors(:, 3:4);
    end

    esmShlmcs = nan(numel(time), size(labels, 1), 4);
    esmShlmcs(:, :, 1:2) = repmat(reshape(labels, 1, [], 2), numel(time), 1, 1);
    esmShlmcs(:, 1:nRows, 3:4) = permute(esmShcs, [3, 1, 2]);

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

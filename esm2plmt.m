%% ESM2PLMT - Loads cached six-hour or monthly ESAESM2 fields.
% Loads a prepared compact harmonic NetCDF file; use PREPAREESM to import GFC files.
%
% Syntax
%   [esm, time] = esm2plmt()
%   [esm, time] = esm2plmt(comp, timeRange, timeStep)
%   [esm, time] = esm2plmt("H", timeRange, "midmonth", ...
%       "Unit", "GRAV", "Loutput", 60)
%
% Input arguments
%   comp (optional) - Individual component identifier.
%       Options: 'A', 'O', 'H', 'I', 'S', 'AOHIS'.
%       Default component: 'O'.
%   timeRange (optional) - Inclusive time range applied to returned timestamps.
%       Two-element datetime or datenum vector. Empty returns all dates.
%       Default range: [].
%   timeStep (optional) - Temporal averaging step as char or string scalar.
%       '' returns six-hour fields; 'midmonth' returns calendar-month means.
%       Default step: ''.
%   Unit (name-value) - Output coefficient unit.
%       'GRAV': dimensionless Stokes; 'POT': radius times Stokes, following
%       CONVERTGRAVITY; 'SD': kg/m^2, equivalent to mm of fresh water.
%       Default unit: 'SD'.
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
% Notes
%   Conversion is in memory; no unit-specific raw copies are saved.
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

function [esm, time] = esm2plmt(comp, varargin)
    % Consume the component before parsing optional/name-value arguments:
    % MATLAB otherwise interprets 'O' as an abbreviation of OutputFormat.
    if nargin == 0
        comp = 'O';
    end

    [esm, time] = loadesm(comp, varargin{:});
end

% Parse options and choose a cached, native, or newly averaged product.
function [esm, time] = loadesm(comp, timeRange, timeStep, options)

    arguments (Input)
        comp (1, 1) string {mustBeMember(comp, ["A", "O", "H", "I", "S", "AOHIS"])}
        timeRange {mustBeTimeRange} = []
        timeStep (1, 1) string {mustBeMember(timeStep, ["", "midmonth"])} = ""
        options.Unit (1, 1) string {mustBeMember(options.Unit, ["GRAV", "POT", "SD"])} = "SD"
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
    inPath = fullfile(dataFolder, "ESAESM2_" + string(comp) + ".nc");

    % An averaged cache already has the requested units; read only the selected
    % time/degree slab and skip native conversion and averaging on a cache hit.
    if strlength(timeStep) > 0
        outPath = getoutputpath(dataFolder, comp, options.Unit, timeStep);

        if ~options.ForceNew && ulmo.nc.hasVariables(outPath, ["time", "degree", "order", "coefficients"])
            [esm, ~, time, labels] = readshnc(outPath, timeRange, options.Loutput, ...
                'OutputFormat', 'compact');
            reportcache('Loaded', outPath, options.BeQuiet);
            [esm, time] = formatoutput(esm, labels, ...
                time, options.Loutput, options.OutputFormat, options.TimeFormat);
            return
        end

    end

    assert(isfile(inPath), 'ULMO:esm2plmt:MissingPreparedData', ...
        'Prepared ESM file is missing: %s. Import the source folder with prepareesm first.', inPath);

    % Native requests convert only the requested six-hour samples and degree rows.
    if strlength(timeStep) == 0
        [esm, time, labels] = readnative(inPath, timeRange, ...
            options.Loutput, options.Unit, false);
        [esm, time] = formatoutput(esm, labels, time, ...
            options.Loutput, options.OutputFormat, options.TimeFormat);
        return
    end

    % On a cache miss, average the entire record at native degree so later
    % requests can reuse the cache regardless of their time or degree limits.
    inTime = ulmo.nc.readTimeAxis(inPath);
    timeBound = ulmo.time.buildEpochBounds(inTime, timeStep, []);
    [esm, time, labels] = averagefile(inPath, timeBound, options.Unit);

    if options.SaveData && ~isempty(time)
        writeshnc(outPath, esm, [], time, options.Unit, 'Labels', labels);
        reportcache('Saved', outPath, options.BeQuiet);
    end

    % Build the complete epoch product before selecting the returned range.
    if ~isempty(timeRange)
        keep = time >= timeRange(1) & time <= timeRange(2);
        esm = esm(:, :, keep);
        time = time(keep);
    end

    [esm, time] = formatoutput(esm, labels, time, ...
        options.Loutput, options.OutputFormat, options.TimeFormat);
end

% Read one half-open window at a time to bound memory use.
function [coeffs, dates, labels] = averagefile(path, timeBound, unit)
    labels = [double(ncread(path, 'degree')), double(ncread(path, 'order'))];
    dates = mean(timeBound, 2);
    coeffs = nan(size(labels, 1), 2, size(timeBound, 1));

    for iEpoch = 1:size(timeBound, 1)
        bound = timeBound(iEpoch, :);
        [raw, rawTime] = readnative(path, bound, [], unit, true);
        if ~isempty(rawTime)
            coeffs(:, :, iEpoch) = ulmo.time.averageTemporal(rawTime, raw, bound);
        end
    end
end

% Read compact native Stokes coefficients and validate the ESAESM2 cadence.
function [coeffs, dates, labels] = readnative(path, timeRange, degree, unit, exclusive)
    [coeffs, ~, dates, labels] = readshnc(path, timeRange, degree, ...
        'OutputFormat', 'compact', 'EndExclusive', exclusive);
    assert(all(mod(hours(dates - datetime(2000, 1, 1)), 6) == 0), ...
        'ULMO:esm2plmt:InvalidPreparedData', 'Prepared samples must lie on the six-hour grid.');

    % Convert a unit coefficient to obtain each harmonic's scale factor.
    if ~strcmp(unit, 'GRAV') && ~isempty(dates)
        radius = ncreadatt(path, '/', 'equatorRadius');
        validateattributes(radius, {'double'}, {'scalar', 'positive', 'finite'});
        factors = convertgravity([labels, ones(size(labels))], 'GRAV', unit, ...
            'EquatorRadius', radius, 'LoveNumSource', 'ISSM');
        coeffs = coeffs .* factors(:, 3:4);
    end

end

% Identify derived caches by component, unit and averaging step.
function path = getoutputpath(folder, component, unit, timestep)
    product = "ESAESM2_" + string(component) + "-" + string(unit);

    path = fullfile(folder, product + "-T" + string(timestep) + ".nc");
end

% Report cache activity for both verbose and default intermediate verbosity.
function reportcache(action, path, beQuiet)

    if beQuiet < 1
        fprintf('[ULMO>esm2plmt] %s %s.\n', action, path);
    end

end

function [esmPlmt, dates] = formatoutput(coeffs, labels, dates, degree, outFmt, timeFmt)
    % Apply degree selection while compact, then expand labels for lmcosi.
    nRows = size(labels, 1);

    if ~isempty(degree)
        labels = harmoniclabels(degree);
        nRows = min(nRows, size(labels, 1));
    end

    % Copy only available rows; requested degrees above the source retain NaNs.
    esmPlmt = nan(numel(dates), size(labels, 1), 4);
    esmPlmt(:, :, 1:2) = repmat(reshape(labels, 1, [], 2), numel(dates), 1, 1);
    esmPlmt(:, 1:nRows, 3:4) = permute(coeffs(1:nRows, :, :), [3, 1, 2]);

    % Apply date and array-layout conventions only after constructing the output.
    if strcmp(timeFmt, 'datenum')
        dates = datenum(dates); %#ok<DATNM>
    end

    dates = dates(:);

    if strcmp(outFmt, 'traditional')
        esmPlmt = permute(esmPlmt, [2, 3, 1]);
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

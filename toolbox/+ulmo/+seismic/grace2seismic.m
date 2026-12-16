%% GRACE2SEISMIC - Estimates independent earthquake corrections from GRACE.
% Fits each event in its own cap using dimensionless Stokes coefficients.
%
% Syntax
%   [seisPlmt, seisStdPlmt, times, eventPlm] = ...
%       ulmo.seismic.grace2seismic(product, eqs, radius, eqTimes, L)
%   [__] = ulmo.seismic.grace2seismic(product, eqs, radius)
%   [__] = ulmo.seismic.grace2seismic(product, eqs, radius, [], L)
%   [__] = ulmo.seismic.grace2seismic(__, RemoveGLDAS=true, SaveData=false)
%
% Input arguments
%   product - GRACE {centre, release, degree} cell, as in GRACE2PLMT_NEW.
%       Supported releases are "RL05" and "RL06".
%   eqs - Name, name vector, (nEvents, 2) [longitude, latitude]
%       matrix, or cell vector mixing scalar names and coordinate pairs.
%       Unit: degrees.
%   radius - Positive cap radius, at most 180 degrees; scalar or event vector.
%   eqTimes (optional) - Datetime vector, one time per event.
%       Omit eqTimes or pass [] to use all catalogue dates.
%       Use NaT for individual catalogue dates.
%       Supply a date for each epicentre that has no catalogue match.
%       Times are rounded to the nearest UTC midnight. Noon rounds to the next day.
%       Supplied dates are authoritative even for named events.
%   L (optional) - Maximum localisation/output degree, from 2 to the product degree.
%       Default degree: product{3}.
%       The Slepian basis uses degrees 2:L; degrees 0 and 1 are excluded.
%   Quantity (name-value) - Output coefficient Quantity: SD, POT or GRAV.
%       Default quantity: SD (kg/m^2).
%   OutputFormat (name-value) - timefirst or traditional.
%       Default format: timefirst.
%   TimeFormat (name-value) - datetime or datenum for returned dates.
%       Default format: datenum, as in GRACE2PLMT_NEW.
%   TimeRange (name-value) - Inclusive range of GRACE midpoints to return.
%       Specify two datetimes. The fit is unchanged.
%       Default range: all available GRACE observations.
%   RemoveGLDAS (name-value) - Whether to subtract Noah 2.1 monthly storage
%       before fitting, using overlap averages over actual GRACE windows.
%       Default flag: false.
%   Truncation (name-value) - Positive integer number of Slepian modes to retain.
%       Default count: max(1, round(N)), bounded by the cap basis size.
%   polynomialDegree (name-value) - Nonnegative polynomial degree.
%       Default degree: 2.
%   Periods (name-value) - Harmonic periods for the background in the fit.
%       Use years([]) to omit harmonics.
%       Default periods: years([1, 0.5]).
%   FitRange (name-value) - Inclusive range of GRACE midpoints to fit.
%       Specify two datetimes.
%       Default range: all available GRACE observations.
%   LoveNumSource (name-value) - Load Love-number source for output conversion and GLDAS.
%       Default source: ISSM.
%   Deg1Correction (name-value) - Whether to apply the degree-1 replacement.
%       Omit this option to use the GRACE loader default for the release.
%   C2030Correction (name-value) - SLR series for both C20 and C30.
%       Accepts "TN14", "TN11e" or "none". RL06 defaults to "TN14".
%       RL05 supports only "none".
%   RecomputeDegree1 (name-value) - GRACE low-degree recomputation options.
%       Accepts a logical flag, a GIA model name as a character vector
%       or a nonempty cell array of solver arguments.
%       Default option: false.
%   ForceNew (name-value) - Whether to bypass event and processed GRACE caches.
%       Default flag: false. Does not refresh reusable geometric caches.
%   SaveData (name-value) - Whether to save event and supported upstream caches.
%       Default flag: true.
%   BeQuiet (name-value) - Whether to suppress progress messages.
%       Default flag: false.
%
% Output arguments
%   seisPlmt, seisStdPlmt - Combined correction and standard deviation in
%       lmcosi layout, with degree/order labels in both arrays.
%       Size: (nDates, addmup(L), 4), or (addmup(L), 4, nDates) for traditional.
%       Unit: selected Unit for coefficient columns.
%       Degrees 0 and 1 have zero coefficients and standard deviations.
%   times - Actual GRACE interval midpoints. Size: (nDates, 1).
%   eventPlm - Static jumps in input event order and the same Unit.
%       Size: (nEvents, addmup(L), 4), or (addmup(L), 4, nEvents).
%
% Output file content
%   degree, order, cs, time, coefficients, uncertainty - Standard WRITESHNC
%       variables. Time has one entry, the rounded event day. Coefficients
%       and their standard deviations are dimensionless (GRAV).
%       Attributes record epicentre, radius,
%       retainedModeCount, shannonNumber, background, fit dates and GLDAS.
%
% Notes
%   Supply datetimes in UTC without a time zone.
%   Specifying Truncation, FitRange or nondefault Periods requires
%   ForceNew=true and SaveData=false.
%   Errors assume independent Slepian modes and events; GLDAS is
%   fixed.
%
% See also
%   ulmo.seismic.slept2seismic, grace2plmt_new, graceepochs, convertgravity
%
% Created by
%   2026/12/16, En-Chi Lee (williameclee@gmail.com)

function [seisPlmt, seisStdPlmt, times, eventPlm] = grace2seismic( ...
    product, eqs, radius, eqTimes, L, options)

arguments (Input)
    product {mustBeGraceSHProduct}
    eqs
    radius double {mustBeReal, mustBeFinite, mustBePositive, mustBeLessThanOrEqual(radius, 180)}
    eqTimes = []
    L (1, 1) double {mustBeFinite, mustBeInteger, mustBeGreaterThanOrEqual(L, 2)} = product{3}
    options.Quantity (1, 1) string {mustBeMember(options.Quantity, ["SD", "POT", "GRAV"])} = "SD"
    options.OutputFormat (1, 1) string {mustBeMember(options.OutputFormat, ["timefirst", "traditional"])} = "timefirst"
    options.TimeFormat (1, 1) string {mustBeMember(options.TimeFormat, ["datetime", "datenum"])} = "datenum"
    options.TimeRange (1, 2) datetime {mustBeNonempty, mustBeTimeRange}
    options.RemoveGLDAS (1, 1) logical = false
    options.Truncation (1, 1) double {mustBeInteger, mustBePositive, mustBeFinite}
    options.polynomialDegree (1, 1) double {mustBeInteger, mustBeNonnegative, mustBeFinite} = 2
    options.Periods (:, 1) duration {mustBeReal, mustBeFinite, mustBePositive} = years([1, 0.5])
    options.FitRange (1, 2) datetime {mustBeNonempty, mustBeTimeRange}
    options.LoveNumSource (1, 1) string = "ISSM"
    options.Deg1Correction (1, 1) logical
    options.C2030Correction (1, 1) string {mustBeMember(options.C2030Correction, ["TN14", "TN11e", "none"])}
    options.RecomputeDegree1 {mustBeGraceRecomputation} = false
    options.ForceNew (1, 1) logical = false
    options.SaveData (1, 1) logical = true
    options.BeQuiet (1, 1) logical = false
end

product = resolveGraceSHProduct(product);
assert(L <= product{3}, 'ULMO:grace2seismic:Bandwidth', 'L must not exceed the GRACE product degree.');

% MATLAB cannot convert the [] placeholder to datetime during argument validation.
if isnumeric(eqTimes) && isempty(eqTimes)
    eqTimes = NaT(0, 1);
end
[eqCoords, eqNames, eqTimes, isCanonical] = resolveEarthquakeSpecs(eqs, eqTimes, MustHaveTime = true);
nEvents = size(eqCoords, 1);

assert(isvector(radius) && (isscalar(radius) || numel(radius) == nEvents), ...
    'ULMO:grace2seismic:EventCount', 'Supply one radius per event or a shared scalar radius.');
if isscalar(radius)
    radius = repmat(radius, nEvents, 1);
end

periodYears = years(options.Periods);

corrections = gracecorrections(product{2}, options);
defaultCorrections = gracecorrections(product{2}, struct());
hasTruncation = isfield(options, 'Truncation');
hasFitRange = isfield(options, 'FitRange');
nondefault = hasTruncation || hasFitRange || options.polynomialDegree ~= 2 || ...
    ~isequal(periodYears(:).', [1, 0.5]) || ...
    ~strcmpi(options.LoveNumSource, 'ISSM') || ...
    ~isequal(corrections, defaultCorrections) || ...
    ~isequal(options.RecomputeDegree1, false);
assert(~nondefault || (options.ForceNew && ~options.SaveData), ...
    'ULMO:grace2seismic:NondefaultCache', ...
    'Nondefault fit, truncation or correction settings require ForceNew=true and SaveData=false.');

basisArgs = {'SaveData', options.SaveData};
if hasTruncation
    basisArgs = [basisArgs, {'Truncation', options.Truncation}];
end

fitArgs = {'polynomialDegree', options.polynomialDegree, 'periods', options.Periods};
if hasFitRange
    fitArgs = [fitArgs, {'FitRange', options.FitRange}];
end

[timeBounds, synthetic, equatorRadius] = graceepochs(product);
timeBounds = timeBounds(~synthetic, :);
times = mean(timeBounds, 2);
assert(all(diff(times) > seconds(0)) && all(timeBounds(:, 2) > timeBounds(:, 1)), ...
    'ULMO:grace2seismic:InvalidWindows', ...
    'GRACE windows must have unique midpoints and positive duration.');
[~, ~, ~, template, ~, ~, ~, ~, ~, mapping] = addmon(L);
[~, degrees] = addmout(L);
nHarmonics = (L + 1) ^ 2;
amplitudes = zeros(nEvents, nHarmonics);
variances = zeros(nEvents, nHarmonics);
source = [];
callChain = {['ulmo.seismic.', mfilename]};

for iEvent = 1:nEvents
    cache = getOutputPath(product, eqNames(iEvent), radius(iEvent), eqTimes(iEvent), ...
        isCanonical(iEvent), L, options.RemoveGLDAS, options.LoveNumSource, options.SaveData);
    requiredVars = {'degree', 'order', 'cs', 'time', 'coefficients', 'uncertainty'};
    complete = false;

    if ~options.ForceNew && isfile(cache)
        info = ncinfo(cache);
        complete = all(ismember(requiredVars, {info.Variables.Name}));
    end

    if complete
        [field, sigma] = readshnc(cache);
        assert(isequal(size(field), [size(template, 1), 4]), ...
            'ULMO:grace2seismic:CacheShape', 'The cache must contain one degree-L event field.');

        if ~options.BeQuiet
            fprintf('[ULMO>%s] Loaded %s.\n', callchaintext(callChain), ...
                filehref(cache, sprintf('%s correction', eqNames(iEvent))));
        end

    else

        if isempty(source)
            [stokesShlmcosi, ~, expTimes] = grace2plmt_new(product, "GRAV", ...
                OutputFormat = "timefirst", TimeFormat = "datetime", ...
                Deg1Correction = corrections.Deg1Correction, ...
                C2030Correction = corrections.C2030Correction, ...
                RecomputeDegree1 = options.RecomputeDegree1, ...
                ForceNew = options.ForceNew, SaveData = options.SaveData, ...
                BeQuiet = options.BeQuiet, CallChain = callChain);
            [matched, locations] = ismember(times, expTimes);
            assert(all(matched) && numel(expTimes) == numel(times), ...
                'ULMO:grace2seismic:Dates', 'GRACE coefficients must match every actual solution window.');
            assert(size(stokesShlmcosi, 2) >= size(template, 1), ...
                'ULMO:grace2seismic:Bandwidth', 'The loaded GRACE record does not cover L.');
            stokesShlmcosi = stokesShlmcosi(locations, 1:size(template, 1), :);
            source = reshape(stokesShlmcosi(:, :, 3:4), numel(times), []);
            source = source(:, mapping);

            if options.RemoveGLDAS
                storage = seismicgldas(timeBounds, L, "GRAV", options.LoveNumSource, equatorRadius);
                storage = reshape(storage(:, :, 3:4), numel(times), []);
                source = source - storage(:, mapping);
            end

            source(:, degrees < 2) = 0;
            assert(all(isfinite(source), 'all'), 'ULMO:grace2seismic:MissingCoefficients', ...
                'GRACE degrees 2:L must be finite at every observation.');
        end

        GVN = seismiccapbasis(eqCoords(iEvent, :), radius(iEvent), L, basisArgs{:});
        G = GVN{1};
        [step, stepStd] = ulmo.seismic.slept2seismic(source * G, times, eqTimes(iEvent), [], fitArgs{:});
        field = packfield(step * G.', template, mapping);
        sigma = packfield(sqrt(stepStd .^ 2 * (G .^ 2).'), template, mapping);

        if options.SaveData

            if options.RemoveGLDAS
                gldasDesc = 'GLDAS_NOAH10_M.2.1; four soil layers + canopy + snow; monthly overlap means';
            else
                gldasDesc = 'none';
            end

            attributes = {'epicentre', eqCoords(iEvent, :), 'radius', radius(iEvent), ...
                'max_slep_mode', size(G, 2), 'shannon_number', GVN{3}, ...
                'polynomial_degree', options.polynomialDegree, 'periods_years', periodYears, ...
                'fit_start', char(string(times(1), 'yyyy-MM-dd HH:mm:ss')), ...
                'fit_end', char(string(times(end), 'yyyy-MM-dd HH:mm:ss')), ...
                'love_number_source', char(options.LoveNumSource), ...
                'gldas_removed', double(options.RemoveGLDAS), 'gldas_product', gldasDesc, ...
                'description', 'Static independent event jump; uncertainty is standard deviation'};

            writeshnc(cache, field, sigma, eqTimes(iEvent), 'GRAV', Attributes = attributes);

            if ~options.BeQuiet
                fprintf('[ULMO>%s] Saved %s.\n', callchaintext(callChain), ...
                    filehref(cache, sprintf('%s correction', eqNames(iEvent))));
            end

        end

    end

    % Convert the static jump and its standard deviation only after cache I/O.
    if options.Quantity ~= "GRAV"
        conversionArgs = {'EquatorRadius', equatorRadius, 'LoveNumSource', options.LoveNumSource};
        field = convertgravity(field, 'GRAV', options.Quantity, conversionArgs{:});
        sigma = convertgravity(sigma, 'GRAV', options.Quantity, conversionArgs{:});
    end

    fitCoeffs = field(:, 3:4);
    fitCoeffUncs = sigma(:, 3:4);
    amplitudes(iEvent, :) = fitCoeffs(mapping);
    variances(iEvent, :) = fitCoeffUncs(mapping) .^ 2;
end

weights = max(0, seconds(timeBounds(:, 2) - max(timeBounds(:, 1), eqTimes.'))) ./ ...
    seconds(timeBounds(:, 2) - timeBounds(:, 1));
keep = true(numel(times), 1);

if isfield(options, 'TimeRange')
    keep = times >= options.TimeRange(1) & times <= options.TimeRange(2);
end

seisPlmt = packseries(weights(keep, :) * amplitudes, template, mapping);
seisStdPlmt = packseries(sqrt(weights(keep, :) .^ 2 * variances), template, mapping);
eventPlm = packseries(amplitudes, template, mapping);
times = times(keep);

if options.OutputFormat == "traditional"
    seisPlmt = permute(seisPlmt, [2, 3, 1]);
    seisStdPlmt = permute(seisStdPlmt, [2, 3, 1]);
    eventPlm = permute(eventPlm, [2, 3, 1]);
end

if options.TimeFormat == "datenum"
    times = datenum(times); %#ok<DATNM>
end
end

%% Subfunctions
function path = getOutputPath(product, name, radius, time, isCanonical, L, gldas, loveNumSrc, ensureExists)
folder = getGraceFolderPath("Seismic", EnsureExists = ensureExists);
tag = string(replace(product{1}, ' ', '')) + extractAfter(string(product{2}), 2) + product{3};
stem = "grace2seismic-" + tag + "-" + name + "_" + num2filename(radius);

% Include the date only when it differs from the catalogue or has no match.
if ~isCanonical
    stem = stem + "-T" + string(time, 'yyyyMMdd');
end

if L ~= product{3}
    stem = stem + "-L" + L;
end

if gldas
    stem = stem + sprintf("-GLDAS_%s", loveNumSrc);
end

path = fullfile(folder, stem + ".nc");
end

function field = packfield(values, template, mapping)
coeffs = zeros(size(template, 1), 2);
coeffs(mapping) = values;
field = [template(:, 1:2), coeffs];
end

function series = packseries(values, template, mapping)
nRows = size(template, 1);
coeffs = zeros(size(values, 1), nRows * 2);
coeffs(:, mapping) = values;
series = cat(3, repmat(reshape(template(:, 1:2), 1, nRows, 2), size(values, 1), 1, 1), ...
    reshape(coeffs, size(values, 1), nRows, 2));
end

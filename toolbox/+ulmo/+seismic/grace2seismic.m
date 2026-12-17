%% GRACE2SEISMIC - Estimates independent earthquake corrections from GRACE.
% Fits each event in its own cap using dimensionless Stokes coefficients.
%
% Syntax
%   [seis, seisStd, time, events] = ...
%       ulmo.seismic.grace2seismic(product, eqs, radius, eqTimes, L)
%   [__] = ulmo.seismic.grace2seismic(product, eqs, radius)
%   [__] = ulmo.seismic.grace2seismic(product, eqs, radius, NaT(0, 1), L)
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
%       Omit eqTimes or pass NaT(0, 1) to use all catalogue dates.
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
%   TimeRange (name-value) - Inclusive range of GRACE midpoints to return.
%       Specify two datetimes. The fit is unchanged.
%       Default range: all available GRACE observations.
%   RemoveGLDAS (name-value) - Whether to subtract total Noah 2.1 surface load
%       before fitting. Monthly means are weighted by their overlap duration
%       with each actual observation window of the selected GRACE product.
%       Every window needs complete monthly coverage.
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
%   ForceNew (name-value) - Whether to bypass event, GRACE and GLDAS caches.
%       Default flag: false. Does not refresh reusable geometric caches.
%   SaveData (name-value) - Whether to save event and supported upstream caches.
%       Default flag: true.
%   BeQuiet (name-value) - Whether to suppress progress messages.
%       Default flag: false.
%
% Output arguments
%   seismic, seismicStd - Combined correction and standard deviation in
%       lmcosi layout, with degree/order labels in both arrays.
%       Size: (nDates, addmup(L), 4), or (addmup(L), 4, nDates) for traditional.
%       Unit: selected Unit for coefficient columns.
%       Degrees 0 and 1 have zero coefficients and standard deviations.
%   time - Actual GRACE interval midpoints. Size: (nDates, 1).
%   events - Static jumps in input event order and the same Unit.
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
%   Specifying Truncation, FitRange or nondefault Periods requires
%   ForceNew=true and SaveData=false.
%   GLDAS includes soil moisture, canopy water and snow water equivalent.
%   Masked cells contribute zero in each month. The uncertainty calculation
%   treats GLDAS as fixed and assumes independent Slepian modes and events.
%
% See also
%   ulmo.seismic.slept2seismic, ulmo.hydrology.gldas2plmt, grace2plmt_new,
%   graceepochs, convertgravity
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function [seis, seisStd, time, events] = grace2seismic( ...
    product, eqs, radius, eqTimes, L, options)

arguments (Input)
    product {mustBeGraceSHProduct}
    eqs
    radius double {mustBeReal, mustBeFinite, mustBePositive, mustBeLessThanOrEqual(radius, 180)}
    eqTimes datetime = NaT(0, 1);
    L (1, 1) double {mustBeFinite, mustBeInteger, mustBeGreaterThanOrEqual(L, 2)} = product{3}
    options.Quantity (1, 1) string {mustBeMember(options.Quantity, ["SD", "POT", "GRAV"])} = "SD"
    options.OutputFormat (1, 1) string {mustBeMember(options.OutputFormat, ["timefirst", "traditional"])} = "timefirst"
    options.TimeRange (1, 2) datetime {mustBeNonempty, mustBeTimeRange}
    options.RemoveGLDAS (1, 1) logical = false
    options.Truncation (1, 1) double {mustBeInteger, mustBePositive, mustBeFinite}
    options.polynomialDegree (1, 1) double {mustBeInteger, mustBeNonnegative, mustBeFinite} = 2
    options.Periods (1, :) duration {mustBeReal, mustBeFinite, mustBePositive} = years([1, 0.5])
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

[eqCoords, eqNames, eqTimes, isCanonical] = resolveEarthquakeSpecs(eqs, eqTimes, MustHaveTime = true);
nEvents = size(eqCoords, 1);

assert(isvector(radius) && (isscalar(radius) || numel(radius) == nEvents), ...
    'ULMO:grace2seismic:EventCount', 'Supply one radius per event or a shared scalar radius.');
if isscalar(radius)
    radius = repmat(radius, nEvents, 1);
end

corrs = gracecorrections(product{2}, options);
dfltCorrs = gracecorrections(product{2}, struct());
hasTruncation = isfield(options, 'Truncation');
hasFitRange = isfield(options, 'FitRange');
nondefault = hasTruncation || hasFitRange || options.polynomialDegree ~= 2 || ...
    ~isequal(options.Periods, years([1, 0.5])) || ...
    ~strcmpi(options.LoveNumSource, 'ISSM') || ...
    ~isequal(corrs, dfltCorrs) || ...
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

[timeBound, synthetic, earthRadius] = graceepochs(product);
timeBound = timeBound(~synthetic, :);
time = mean(timeBound, 2);

[~, ~, ~, template, ~, ~, ~, ~, ~, mapping] = addmon(L);
[~, shDegree] = addmout(L);
nModes = (L + 1) ^ 2;
eventShmode = zeros(nEvents, nModes);
eventVarShmode = zeros(nEvents, nModes);
gsm = []; % May or may not be GLDAS-removed
options.CallChain = {['ulmo.seismic.', mfilename]};

for iEvent = 1:nEvents
    outPath = getOutputPath(product, eqNames(iEvent), radius(iEvent), eqTimes(iEvent), ...
        isCanonical(iEvent), L, options.RemoveGLDAS, options.LoveNumSource, options.SaveData);
    requiredVars = {'degree', 'order', 'cs', 'time', 'coefficients', 'uncertainty'};
    isComplete = false;

    if ~options.ForceNew && isfile(outPath)
        info = ncinfo(outPath);
        isComplete = all(ismember(requiredVars, {info.Variables.Name}));
    end

    if isComplete
        [event, eventStd] = readshnc(outPath);
        assert(isequal(size(event), [size(template, 1), 4]), ...
            'ULMO:grace2seismic:CacheShape', 'The cache must contain one degree-L event field.');

        if ~options.BeQuiet
            fprintf('[ULMO>%s] Loaded %s.\n', callchaintext(options.CallChain), ...
                filehref(outPath, sprintf('%s correction', eqNames(iEvent))));
        end

    else
        [event, eventStd, gsm] = fitOneEarthquake( ...
            radius(iEvent), eqCoords(iEvent, :), eqTimes(iEvent), eqNames(iEvent), ...
            outPath, gsm, product, corrs, time, timeBound, earthRadius, ...
            L, template, mapping, shDegree, basisArgs, fitArgs, options.Periods, options);
    end

    % Convert the static jump and its standard deviation only after cache I/O.
    if options.Quantity ~= "GRAV"
        conversionArgs = {'EquatorRadius', earthRadius, 'LoveNumSource', options.LoveNumSource};
        event = convertgravity(event, 'GRAV', options.Quantity, conversionArgs{:});
        eventStd = convertgravity(eventStd, 'GRAV', options.Quantity, conversionArgs{:});
    end

    eventShcs = event(:, 3:4);
    eventStdShcs = eventStd(:, 3:4);
    eventShmode(iEvent, :) = eventShcs(mapping);
    eventVarShmode(iEvent, :) = eventStdShcs(mapping) .^ 2;
end

weights = max(0, seconds(timeBound(:, 2) - max(timeBound(:, 1), eqTimes.'))) ./ ...
    seconds(timeBound(:, 2) - timeBound(:, 1));
keep = true(numel(time), 1);

if isfield(options, 'TimeRange')
    keep = time >= options.TimeRange(1) & time <= options.TimeRange(2);
end

seis = packseries(weights(keep, :) * eventShmode, template, mapping);
seisStd = packseries(sqrt(weights(keep, :) .^ 2 * eventVarShmode), template, mapping);
events = packseries(eventShmode, template, mapping);
time = time(keep);

if options.OutputFormat == "traditional"
    seis = permute(seis, [2, 3, 1]);
    seisStd = permute(seisStd, [2, 3, 1]);
    events = permute(events, [2, 3, 1]);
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

function [event, eventStd, gsm] = fitOneEarthquake( ...
    radius, eqCoord, eqTime, eqName, outPath, ...
    gsm, product, corrs, times, timeBounds, equatorRadius, ...
    L, template, mapping, shDegree, basisArgs, fitArgs, periods, options)
% Load the GRACE coefficients only for the first uncached event.
if isempty(gsm)
    [gsm, ~, expTimes] = grace2plmt_new(product, "GRAV", ...
        OutputFormat = "timefirst", TimeFormat = "datetime", ...
        Deg1Correction = corrs.Deg1Correction, ...
        C2030Correction = corrs.C2030Correction, ...
        RecomputeDegree1 = options.RecomputeDegree1, ...
        ForceNew = options.ForceNew, SaveData = options.SaveData, ...
        BeQuiet = options.BeQuiet, CallChain = options.CallChain);
    [matched, locations] = ismember(times, expTimes);
    assert(all(matched) && numel(expTimes) == numel(times), ...
        'ULMO:grace2seismic:Dates', 'GRACE coefficients must match every actual solution window.');
    assert(size(gsm, 2) >= size(template, 1), ...
        'ULMO:grace2seismic:Bandwidth', 'The loaded GRACE record does not cover L.');
    gsm = gsm(locations, 1:size(template, 1), :);
    gsm = reshape(gsm(:, :, 3:4), numel(times), []);
    gsm = gsm(:, mapping);

    if options.RemoveGLDAS
        % Use native months because TimeStep = "GRACE" assumes CSR RL06.
        [monthly, midpoints] = ulmo.hydrology.gldas2plmt("NOAH21", L, [], ...
            TimeStep = "midmonth", Component = "total", Quantity = "GRAV", ...
            EquatorRadius = equatorRadius, LoveNumSource = options.LoveNumSource, ...
            ForceNew = options.ForceNew, SaveData = options.SaveData, ...
            BeQuiet = options.BeQuiet, CallChain = options.CallChain);
        monthStart = dateshift(midpoints, 'start', 'month').';
        monthEnd = monthStart + calmonths(1);
        overlap = max(0, seconds(min(timeBounds(:, 2), monthEnd) - max(timeBounds(:, 1), monthStart)));
        lengths = seconds(timeBounds(:, 2) - timeBounds(:, 1));
        covered = lengths > 0 & abs(sum(overlap, 2) - lengths) < 1e-6;
        assert(all(diff(monthStart) > seconds(0)) && all(covered), ...
            'ULMO:grace2seismic:GldasCoverage', 'GLDAS must cover each GRACE window exactly once.');
        % Sparse weights skip missing coefficients outside the observed windows.
        weights = sparse(overlap ./ lengths);
        monthly = reshape(monthly(:, :, 3:4), numel(midpoints), []);
        gldas = weights * monthly(:, mapping);
        assert(all(isfinite(gldas(:, shDegree >= 2)), 'all'), 'ULMO:grace2seismic:GldasCoverage', ...
            'GLDAS degrees 2:L must be finite for every actual GRACE window.');
        gsm = gsm - gldas;
    end

    gsm(:, shDegree < 2) = 0;
    assert(all(isfinite(gsm), 'all'), 'ULMO:grace2seismic:MissingCoefficients', ...
        'GRACE degrees 2:L must be finite at every observation.');
end

GVN = seismiccapbasis(eqCoord, radius, L, basisArgs{:});
G = GVN{1};
[step, stepStd] = ulmo.seismic.slept2seismic(gsm * G, times, eqTime, [], fitArgs{:});
event = packfield(step * G.', template, mapping);
eventStd = packfield(sqrt(stepStd .^ 2 * (G .^ 2).'), template, mapping);

if options.SaveData

    if options.RemoveGLDAS
        gldasDesc = 'GLDAS_NOAH10_M.2.1; four soil layers + canopy + snow; monthly overlap means';
    else
        gldasDesc = 'none';
    end

    attributes = {'epicentre', eqCoord, 'radius', radius, ...
        'max_slep_mode', size(G, 2), 'shannon_number', GVN{3}, ...
        'polynomial_degree', options.polynomialDegree, 'periods_years', years(periods), ...
        'fit_start', char(string(times(1), 'yyyy-MM-dd HH:mm:ss')), ...
        'fit_end', char(string(times(end), 'yyyy-MM-dd HH:mm:ss')), ...
        'love_number_source', char(options.LoveNumSource), ...
        'gldas_removed', double(options.RemoveGLDAS), 'gldas_product', gldasDesc, ...
        'description', 'Static independent event jump; uncertainty is standard deviation'};

    writeshnc(outPath, event, eventStd, eqTime, 'GRAV', Attributes = attributes);

    if ~options.BeQuiet
        fprintf('[ULMO>%s] Saved %s.\n', callchaintext(options.CallChain), ...
            filehref(outPath, sprintf('%s correction', eqName)));
    end

end
end

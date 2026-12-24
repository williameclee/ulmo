%% GRACE2SEISMIC - Estimates independent earthquake corrections from GRACE.
% Fits each event in its own cap using dimensionless Stokes coefficients.
%
% Syntax
%   [seis, seisStd, time, events, relaxs] = ...
%       ulmo.seismic.grace2seismic(product, eqs, radius, eqTimes, L)
%   [__] = ulmo.seismic.grace2seismic(product, eqs, radius)
%   [__] = ulmo.seismic.grace2seismic(product, eqs, radius, NaT(0, 1), L)
%   [__] = ulmo.seismic.grace2seismic(__, RelaxationTimescales = years(2))
%   [__] = ulmo.seismic.grace2seismic(__, RemoveGLDAS=true, SaveData=false)
%
% Input arguments
%   product - GRACE {centre, release, degree} cell, as in ulmo.grace.grace2plmt.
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
%   RelaxationTimescales (name-value) - Positive finite duration shared by
%       all events or a duration vector with one entry per event.
%       A missing entry keeps that event's catalogue timescale. An event
%       without a timescale has only a co-seismic step. Use [] to fit
%       steps alone for all events.
%       Default timescales: matched catalogue values.
%   Quantity (name-value) - Output quantity: SD, POT or GRAV.
%       Default quantity: SD (kg/m^2).
%   OutputFormat (name-value) - timefirst or traditional.
%       Default format: timefirst.
%   TimeRange (name-value) - Inclusive range of GRACE midpoints to return.
%       Specify two datetimes. The fit is unchanged.
%       Default range: all available GRACE observations.
%   RemoveGLDAS (name-value) - Whether to subtract total Noah 2.1 surface load
%       before fitting.
%       Default flag: false.
%   Truncation (name-value) - Positive integer number of Slepian modes to retain.
%       Default count: max(1, round(N)), bounded by the cap basis size.
%   PolynomialDegree (name-value) - Nonnegative polynomial degree.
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
%   seis, seisStd - Combined correction and standard deviation.
%       Size: (nDates, addmup(L), 4), or (addmup(L), 4, nDates) for traditional.
%   time - Actual GRACE interval midpoints. Size: (nDates, 1).
%   events - Co-seismic step amplitudes.
%       Size: (nEvents, addmup(L), 4), or (addmup(L), 4, nEvents).
%   relaxs - Post-seismic relaxation amplitudes.
%       Coefficients are zero for events with a co-seismic step alone.
%
% Output file content
%   GRACE2SEISMIC-<GRACE>[_<GLDAS>]-<event>[_T<years>]-R<radius>[-L<Lmax>].nc
%       Append _NOAH21 to the GRACE product when removing GLDAS.
%       Use the catalogue name and append yyyyMMdd for a different UTC day.
%       For an unmatched epicentre use X<lon>Y<lat>O<yyyyMMdd>.
%       Omit _T<years> for a step alone and -L<Lmax> at the product degree.
%       The radius is in degrees. Earlier cache files are left untouched.
%   seismic_stokes, seismic_stokes_std - Dimensionless Stokes coefficients
%       and their standard deviations.
%   time - Rounded event day in seconds since 2000-01-01 UTC.
%   sh_mode, sh_degree, sh_order - Mode index, degree and signed order.
%   max_sh_degree, max_slep_mode, shannon_number - Maximum degree, retained
%       mode count and Shannon number of the restricted cap basis.
%   date_created - Global attribute with the cache creation time in ISO 8601 UTC text.
%   Attributes record the epicentre, radius, background, fit dates and GLDAS.
%
% Notes
%   Fitting and reconstruction use the epoch means of each co-seismic step
%   and post-seismic relaxation. The background uses GRACE midpoints.
%   Degrees 0 and 1 have zero coefficients and standard deviations.
%   Specifying Truncation, FitRange or nondefault Periods requires
%   ForceNew=true and SaveData=false.
%   GLDAS includes soil moisture, canopy water and snow water equivalent.
%   Masked cells contribute zero in each month. The uncertainty calculation
%   treats GLDAS as fixed and assumes independent Slepian modes and events.
%   It includes the covariance between each step and its relaxation and
%   is conditional on the prescribed timescales.
%
% See also
%   ulmo.seismic.slept2seismic, ulmo.hydrology.gldas2plmt, ulmo.grace.grace2plmt
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/24, En-Chi Lee (williameclee@gmail.com)

function [seis, seisStd, time, events, relaxs] = grace2seismic( ...
    product, eqs, radius, eqTimes, L, options)

arguments (Input)
    product {mustBeGraceSHProduct}
    eqs
    radius double {mustBeReal, mustBeFinite, mustBePositive, mustBeLessThanOrEqual(radius, 180)}
    eqTimes datetime = NaT(0, 1);
    L (1, 1) double {mustBeFinite, mustBeInteger, mustBeGreaterThanOrEqual(L, 2)} = product{3}
    options.RelaxationTimescales
    options.Quantity (1, 1) string {mustBeMember(options.Quantity, ["SD", "POT", "GRAV"])} = "SD"
    options.OutputFormat (1, 1) string {mustBeMember(options.OutputFormat, ["timefirst", "traditional"])} = "timefirst"
    options.TimeRange (1, 2) datetime {mustBeNonempty, mustBeTimeRange}
    options.RemoveGLDAS (1, 1) logical = false
    options.Truncation (1, 1) double {mustBeInteger, mustBePositive, mustBeFinite}
    options.PolynomialDegree (1, 1) double {mustBeInteger, mustBeNonnegative, mustBeFinite} = 2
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

% Resolve GRACE product and post-processing steps
product = resolveGraceSHProduct(product);
assert(L <= product{3}, 'ULMO:grace2seismic:Bandwidth', 'L must not exceed the GRACE product degree.');
corrs = gracecorrections(product{2}, options);
dfltCorrs = gracecorrections(product{2}, struct());

% Resolve seismic correction fit parameters
eventArgs = {'EventTimes', eqTimes};
if isfield(options, 'RelaxationTimescales')
    eventArgs = [eventArgs, {'RelaxationTimescales', options.RelaxationTimescales}];
end
[eqCoords, eqIds, eqTimes, timescales] = resolveEarthquakeSpecs(eqs, eventArgs{:});
hasRelax = ~ismissing(timescales);
nEvents = size(eqCoords, 1);

assert(isvector(radius) && (isscalar(radius) || numel(radius) == nEvents), ...
    'ULMO:grace2seismic:EventCount', 'Supply one radius per event or a shared scalar radius.');
if isscalar(radius)
    radius = repmat(radius, nEvents, 1);
end

% Only cache results if the default arguments are used for simplicity
hasTruncation = isfield(options, 'Truncation');
hasFitRange = isfield(options, 'FitRange');
nondefault = hasTruncation || hasFitRange || options.PolynomialDegree ~= 2 || ...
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

[timeBound, synthetic, earthRadius] = ulmo.grace.graceepochs(product);
timeBound = timeBound(~synthetic, :);
time = mean(timeBound, 2);

fitArgs = {'PolynomialDegree', options.PolynomialDegree, 'Periods', options.Periods, ...
    'TimeBounds', timeBound};
if hasFitRange
    fitArgs = [fitArgs, {'FitRange', options.FitRange}];
end

nModes = (L + 1) ^ 2;
eventShmode = zeros(nModes, nEvents);
eventStdShmode = zeros(nModes, nEvents);
relaxShmode = zeros(nModes, nEvents);
relaxStdShmode = zeros(nModes, nEvents);
stepRelaxCovShmode = zeros(nModes, nEvents);
reqVars = ["seismic_stokes", "seismic_stokes_std"];
gsm = [];
options.CallChain = {['ulmo.seismic.', mfilename]};

gldasProduct = "";
if options.RemoveGLDAS
    gldasProduct = "NOAH21";
end
folder = getGraceFolderPath("Seismic", EnsureExists = options.SaveData);
for iEvent = 1:nEvents
    eqId = eqIds(iEvent);
    outPath = locateEventCacheFile(folder, product, gldasProduct, eqId, ...
        timescales(iEvent), radius(iEvent), L);

    % The cache currently stores only the co-seismic step and its uncertainty.
    if ~hasRelax(iEvent) && ~options.ForceNew && ulmo.nc.hasVariables(outPath, reqVars)
        eventShmode(:, iEvent) = ulmo.nc.readShmodeVariable(outPath, 'seismic_stokes', ...
            ShFormat = "mode", DimensionOrder = "timelast");
        eventStdShmode(:, iEvent) = ulmo.nc.readShmodeVariable(outPath, 'seismic_stokes_std', ...
            ShFormat = "mode", DimensionOrder = "timelast");
        if ~options.BeQuiet
            fprintf('[ULMO>%s] Loaded %s.\n', callchaintext(options.CallChain), ...
                filehref(outPath, sprintf('%s correction', eqId)));
        end
        continue
    end

    % All uncached events share the same GRACE observations.
    if isempty(gsm)
        gsm = loadGraceData(product, gldasProduct, corrs, time, timeBound, earthRadius, L, options);
    end
    GVN = seismiccapbasis(eqCoords(iEvent, :), radius(iEvent), L, basisArgs{:});

    [eventShmode(:, iEvent), eventStdShmode(:, iEvent), relaxShmode(:, iEvent), ...
        relaxStdShmode(:, iEvent), stepRelaxCovShmode(:, iEvent)] = fitOneEarthquake( ...
        gsm, GVN{1}, time, eqTimes(iEvent), timescales(iEvent), fitArgs);

    if options.SaveData && ~hasRelax(iEvent)
        saveEventCache(outPath, eventShmode(:, iEvent), eventStdShmode(:, iEvent), ...
            eqTimes(iEvent), L, size(GVN{1}, 2), GVN{3}, eqCoords(iEvent, :), radius(iEvent), time, options);
        if ~options.BeQuiet
            fprintf('[ULMO>%s] Saved %s.\n', callchaintext(options.CallChain), ...
                filehref(outPath, sprintf('%s correction', eqId)));
        end
    end
end

[stepFun, relaxFun] = ulmo.seismic.evaluateFitFunctions(time, StepTimes = eqTimes, ...
    RelaxationTimes = eqTimes(hasRelax), RelaxationTimescales = timescales(hasRelax), ...
    TimeBounds = timeBound);
keep = true(numel(time), 1);

if isfield(options, 'TimeRange')
    keep = time >= options.TimeRange(1) & time <= options.TimeRange(2);
end

% Each relaxation column pairs with the step for the same event
stepFun = stepFun(keep, :).';
relaxFun = relaxFun(keep, :).';
seisStokesShmode = eventShmode * stepFun;
seisVarShmode = (eventStdShmode .^ 2) * (stepFun .^ 2);
if any(hasRelax)
    seisStokesShmode = seisStokesShmode + relaxShmode(:, hasRelax) * relaxFun;
    seisVarShmode = seisVarShmode + (relaxStdShmode(:, hasRelax) .^ 2) * (relaxFun .^ 2);
    crossTerm = 2 * stepRelaxCovShmode(:, hasRelax) * (stepFun(hasRelax, :) .* relaxFun);
    % Cancellation between the variance and covariance terms can leave a
    % small negative residual for nearly perfectly anticorrelated amplitudes
    seisVarShmode = max(0, seisVarShmode + crossTerm);
end
seisStokesStdShmode = sqrt(seisVarShmode);
% Keep time first through the quantity conversion.
seis = ulmo.sh.shmode2shlmcs(seisStokesShmode, DimensionOrder = "timefirst");
seisStd = ulmo.sh.shmode2shlmcs(seisStokesStdShmode, DimensionOrder = "timefirst");
events = ulmo.sh.shmode2shlmcs(eventShmode, DimensionOrder = "timefirst");
relaxs = ulmo.sh.shmode2shlmcs(relaxShmode, DimensionOrder = "timefirst");
time = time(keep);

if options.Quantity ~= "GRAV"
    convArgs = {'EquatorRadius', earthRadius, 'LoveNumSource', options.LoveNumSource};
    events = convertgravity(events, 'GRAV', options.Quantity, convArgs{:});
    relaxs = convertgravity(relaxs, 'GRAV', options.Quantity, convArgs{:});
    if ~isempty(time)
        seis = convertgravity(seis, 'GRAV', options.Quantity, convArgs{:});
        seisStd = convertgravity(seisStd, 'GRAV', options.Quantity, convArgs{:});
    end
end

if options.OutputFormat == "traditional"
    seis = permute(seis, [2, 3, 1]);
    seisStd = permute(seisStd, [2, 3, 1]);
    events = permute(events, [2, 3, 1]);
    relaxs = permute(relaxs, [2, 3, 1]);
end
end

%% FITONEEARTHQUAKE - Fits one earthquake in its cap and projects the amplitudes to Stokes coefficients
function [step, stepStd, relax, relaxStd, stepRelaxCov] = fitOneEarthquake( ...
    gsm, G, time, eqTime, timescale, fitArgs)
if ismissing(timescale)
    timescale = [];
end
[stepSlep, stepStdSlep, relaxSlep, relaxStdSlep, ampCov] = ulmo.seismic.slept2seismic( ...
    gsm.' * G, time, eqTime, [], fitArgs{:}, RelaxationTimescales = timescale);

% Convert from Slepian modes back to spherical harmonics
G2 = G .^ 2;
step = G * stepSlep.';
stepStd = sqrt(G2 * (stepStdSlep.' .^ 2));
if isempty(timescale)
    relax = zeros(size(step));
    relaxStd = zeros(size(step));
    stepRelaxCov = zeros(size(step));
else
    relax = G * relaxSlep.';
    relaxStd = sqrt(G2 * (relaxStdSlep.' .^ 2));
    stepRelaxCov = G2 * ampCov.';
end
end

function gsm = loadGraceData(product, gldasProduct, corrs, time, timeBound, equatorRadius, L, options)
[gsmShlmcs, ~, expTimes] = ulmo.grace.grace2plmt(product, "GRAV", ...
    OutputFormat = "timefirst", TimeFormat = "datetime", ...
    Deg1Correction = corrs.Deg1Correction, ...
    C2030Correction = corrs.C2030Correction, ...
    RecomputeDegree1 = options.RecomputeDegree1, ...
    ForceNew = options.ForceNew, SaveData = options.SaveData, ...
    BeQuiet = options.BeQuiet, CallChain = options.CallChain);
[matched, locs] = ismember(time, expTimes);
assert(all(matched) && numel(expTimes) == numel(time), ...
    'ULMO:grace2seismic:Dates', 'GRACE coefficients must match every actual solution window.');
nRows = addmup(L);
assert(size(gsmShlmcs, 2) >= nRows, ...
    'ULMO:grace2seismic:Bandwidth', 'The loaded GRACE record does not cover L.');

gsm = ulmo.sh.shlmcs2shmode(gsmShlmcs(locs, 1:nRows, :), DimensionOrder = "timefirst");

[~, shDegree] = addmout(L);
if gldasProduct ~= ""
    [gldasShlmcs, gldasTime] = ulmo.hydrology.gldas2plmt(gldasProduct, L, ...
        TimeStep = "GRACE", Component = "total", Quantity = "GRAV", ...
        EquatorRadius = equatorRadius, LoveNumSource = options.LoveNumSource, ...
        ForceNew = options.ForceNew, SaveData = options.SaveData, ...
        BeQuiet = options.BeQuiet, CallChain = options.CallChain);
    % Match only actual GRACE observations to the nearest CSR midpoint.
    [offset, idx] = min(abs(time - gldasTime.'), [], 2);
    assert(~isempty(idx) && all(diff(idx) > 0) && all(offset < diff(timeBound, 1, 2) / 2), ...
        'ULMO:grace2seismic:GldasCoverage', 'Each GRACE window needs a distinct GLDAS midpoint.');
    gldas = ulmo.sh.shlmcs2shmode(gldasShlmcs(idx, :, :), DimensionOrder = "timefirst");
    assert(all(isfinite(gldas(shDegree >= 2, :)), 'all'), ...
        'ULMO:grace2seismic:GldasCoverage', ...
        'GLDAS degrees 2:L must be finite for every actual GRACE window.');
    gsm = gsm - gldas;
end

gsm(shDegree < 2, :) = 0;
assert(all(isfinite(gsm), 'all'), ...
    'ULMO:grace2seismic:MissingCoefficients', ...
    'GRACE degrees 2:L must be finite at every observation.');
end

%% Subfunctions
function path = locateEventCacheFile(folder, grace, gldas, eqId, timescale, radius, L)
product = string(replace(grace{1}, ' ', '')) + extractAfter(string(grace{2}), 2) + grace{3};
if gldas ~= ""
    product = product + "_" + gldas;
end

stem = "GRACE2SEISMIC-" + product + "-" + eqId;

if ~ismissing(timescale)
    stem = stem + "_T" + num2filename(years(timescale));
end
stem = stem + "-R" + num2filename(radius);
if L ~= grace{3}
    stem = stem + "-L" + L;
end

path = fullfile(folder, stem + ".nc");
end

function saveEventCache(path, event, eventStd, eqTime, L, truncation, shannonNum, ...
    eqCoord, radius, times, options)
tmpPath = string(tempname(fileparts(path))) + ".nc";
cleanup = onCleanup(@() deletefileifpresent(tmpPath));
ulmo.nc.writeTimeCoordinate(tmpPath, eqTime);
ulmo.nc.writeShCoordinate(tmpPath, L);
ulmo.nc.writeShmodeVariable(tmpPath, 'seismic_stokes', event, ...
    LongName = 'seismic Stokes coefficients', Units = '1');
ulmo.nc.writeShmodeVariable(tmpPath, 'seismic_stokes_std', eventStd, ...
    LongName = 'seismic Stokes coefficients standard deviation', Units = '1');
ncwriteatt(tmpPath, 'seismic_stokes', 'ancillary_variables', 'seismic_stokes_std');

ulmo.nc.writeVariable(tmpPath, 'max_slep_mode', int32(truncation), ...
    Attributes = {'long_name', 'maximum retained Slepian mode index'});
ulmo.nc.writeVariable(tmpPath, 'shannon_number', double(shannonNum), ...
    Attributes = {'long_name', 'Shannon number'});

if options.RemoveGLDAS
    gldasDesc = 'GLDAS_NOAH10_M.2.1; four soil layers + canopy + snow; nearest CSR RL06 degree-60 epochs';
else
    gldasDesc = 'none';
end
ncwriteatt(tmpPath, '/', 'epicentre', eqCoord);
ncwriteatt(tmpPath, '/', 'radius', radius);
ncwriteatt(tmpPath, '/', 'polynomial_degree', options.PolynomialDegree);
ncwriteatt(tmpPath, '/', 'periods_years', years(options.Periods));
ncwriteatt(tmpPath, '/', 'fit_start', char(string(times(1), 'yyyy-MM-dd HH:mm:ss')));
ncwriteatt(tmpPath, '/', 'fit_end', char(string(times(end), 'yyyy-MM-dd HH:mm:ss')));
ncwriteatt(tmpPath, '/', 'love_number_source', char(options.LoveNumSource));
ncwriteatt(tmpPath, '/', 'gldas_removed', double(options.RemoveGLDAS));
ncwriteatt(tmpPath, '/', 'gldas_product', gldasDesc);
ncwriteatt(tmpPath, '/', 'description', 'Independent co-seismic step');
ulmo.nc.writeCreationTime(tmpPath);
movefile(tmpPath, path, 'f');
end

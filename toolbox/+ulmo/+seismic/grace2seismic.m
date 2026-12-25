%% GRACE2SEISMIC - Estimates independent earthquake corrections from GRACE.
% Fits each event in its own cap using dimensionless Stokes coefficients.
%
% Syntax
%   [seis, seisStd, time, steps, relaxs] = ...
%       ulmo.seismic.grace2seismic(product, eqs, radius, eqTimes, L)
%   [__] = ulmo.seismic.grace2seismic(product, eqs, radius)
%   [__] = ulmo.seismic.grace2seismic(product, eqs, radius, NaT(0, 1), L)
%   [__] = ulmo.seismic.grace2seismic(__, RelaxationTimescales = years(2))
%   [__] = ulmo.seismic.grace2seismic(product, ["Sumatra", "Chile"], 60, ...
%       RelaxationTimescales = years([NaN, 1.5]))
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
%       A missing entry keeps that event's catalogue timescale, even if
%       eqTimes overrides the catalogue origin time. An event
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
%   steps - Co-seismic step amplitudes.
%       Size: (nEvents, addmup(L), 4), or (addmup(L), 4, nEvents).
%   relaxs - Asymptotic post-seismic relaxation amplitudes.
%       Same units, event order and layout as steps.
%       Coefficients are zero for events with a co-seismic step alone.
%
% Input files
%   earthquake_catalogue.csv
%       Matches event names, aliases and epicentres to origin dates.
%       The optional values in relaxation_timescale_yr are in years.
%
% Output files
%   GRACE2SEISMIC-<GRACE>[_<GLDAS>]-<event>[_T<years>]-R<radius>[-L<Lmax>].nc
%       Append _NOAH21 to the GRACE product when removing GLDAS.
%       Use the catalogue name and append yyyyMMdd for a different UTC day.
%       For an unmatched epicentre use X<lon>Y<lat>O<yyyyMMdd>.
%       Omit _T<years> for a step alone and -L<Lmax> at the product degree.
%       The radius is in degrees. Earlier cache files are left untouched.
%   seismic_step_stokes, seismic_step_stokes_std - Co-seismic step amplitudes
%       and their standard deviations.
%   seismic_relaxation_stokes, seismic_relaxation_stokes_std - Asymptotic
%       post-seismic amplitudes and their standard deviations.
%   seismic_step_relaxation_covariance - Signed covariance of the two
%       amplitudes for each harmonic mode.
%   relaxation_timescale - Prescribed scalar timescale.
%       Only joint fits store the relaxation fields, covariance and timescale.
%   origin_time - Earthquake origin time.
%       Each harmonic field has dimensions (origin_time, sh_mode) in netCDF
%       with one origin time per file.
%   max_sh_degree, max_slep_mode, shannon_number - Maximum degree, retained
%       mode count and Shannon number of the restricted cap basis.
%   Attributes record the epicentre, radius, background, fit dates and GLDAS.
%
% Notes
%   Fitting and reconstruction use the epoch means of each co-seismic step
%   and post-seismic relaxation. The background uses GRACE midpoints.
%   Degrees 0 and 1 have zero coefficients and standard deviations.
%   Specifying Truncation, FitRange or nondefault Periods requires
%   ForceNew=true and SaveData=false.
%   ISSM load Love numbers are used for both GLDAS and output conversion.
%   GLDAS includes soil moisture, canopy water and snow water equivalent.
%   Masked cells contribute zero in each month. The uncertainty calculation
%   treats GLDAS as fixed and assumes independent Slepian modes and events.
%   It includes the covariance between each step and its relaxation and
%   is conditional on the prescribed timescales.
%
% See also
%   ulmo.seismic.slept2seismic
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/25, En-Chi Lee (williameclee@gmail.com)

function [seis, seisStd, time, steps, relaxs] = grace2seismic( ...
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
steps = zeros(nModes, nEvents);
eventStdShmode = zeros(nModes, nEvents);
relaxs = zeros(nModes, nEvents);
relaxStdShmode = zeros(nModes, nEvents);
stepRelaxCovShmode = zeros(nModes, nEvents);
stepVars = ["seismic_step_stokes", "seismic_step_stokes_std"];
jointVars = [stepVars, "seismic_relaxation_stokes", "seismic_relaxation_stokes_std", ...
    "seismic_step_relaxation_covariance", "relaxation_timescale"];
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

    reqVars = stepVars;
    if hasRelax(iEvent)
        reqVars = jointVars;
    end
    if ~options.ForceNew && ulmo.nc.hasVariables(outPath, reqVars)
        [steps(:, iEvent), eventStdShmode(:, iEvent), relaxs(:, iEvent), ...
            relaxStdShmode(:, iEvent), stepRelaxCovShmode(:, iEvent)] = loadCache(outPath, hasRelax(iEvent));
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

    [steps(:, iEvent), eventStdShmode(:, iEvent), relaxs(:, iEvent), ...
        relaxStdShmode(:, iEvent), stepRelaxCovShmode(:, iEvent)] = fitOneEarthquake( ...
        gsm, GVN{1}, time, eqTimes(iEvent), timescales(iEvent), fitArgs);

    if options.SaveData
        saveCache(outPath, steps(:, iEvent), eventStdShmode(:, iEvent), ...
            relaxs(:, iEvent), relaxStdShmode(:, iEvent), stepRelaxCovShmode(:, iEvent), ...
            eqTimes(iEvent), timescales(iEvent), eqCoords(iEvent, :), radius(iEvent), ...
            L, size(GVN{1}, 2), GVN{3}, time, options);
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
seis = steps * stepFun;
seisVar = (eventStdShmode .^ 2) * (stepFun .^ 2);
if any(hasRelax)
    seis = seis + relaxs(:, hasRelax) * relaxFun;
    seisVar = seisVar + (relaxStdShmode(:, hasRelax) .^ 2) * (relaxFun .^ 2);
    crossTerm = 2 * stepRelaxCovShmode(:, hasRelax) * (stepFun(hasRelax, :) .* relaxFun);
    % Cancellation between the variance and covariance terms can leave a
    % small negative residual for nearly perfectly anticorrelated amplitudes
    seisVar = max(0, seisVar + crossTerm);
end
seisStd = sqrt(seisVar);
time = time(keep);

seis = formatShOutput(seis, earthRadius, options);
seisStd = formatShOutput(seisStd, earthRadius, options);
steps = formatShOutput(steps, earthRadius, options);
relaxs = formatShOutput(relaxs, earthRadius, options);
end

%% FITONEEARTHQUAKE - Fits one earthquake in its cap and projects the amplitudes to Stokes coefficients
function [step, stepStd, relax, relaxStd, stepRelaxCov] = fitOneEarthquake( ...
    gsm, G, time, origin, timescale, fitArgs)
if ismissing(timescale)
    timescale = [];
end
[stepSlep, stepStdSlep, relaxSlep, relaxStdSlep, ampCov] = ulmo.seismic.slept2seismic( ...
    gsm.' * G, time, origin, [], fitArgs{:}, RelaxationTimescales = timescale);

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
        EquatorRadius = equatorRadius, LoveNumSource = "ISSM", ...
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
function shlmcs = formatShOutput(shmode, earthRadius, options)
% Keep time first through the quantity conversion
shlmcs = ulmo.sh.shmode2shlmcs(shmode, DimensionOrder = "timefirst");
if options.Quantity ~= "GRAV" && ~isempty(shlmcs)
    shlmcs = convertgravity(shlmcs, "GRAV", options.Quantity, ...
        EquatorRadius = earthRadius, LoveNumSource = "ISSM");
end

if options.OutputFormat == "traditional"
    shlmcs = permute(shlmcs, [2, 3, 1]);
end
end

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

function [step, stepStd, relax, relaxStd, stepRelaxCov] = loadCache(path, hasRelax)
step = ulmo.nc.readShmodeVariable(path, 'seismic_step_stokes');
stepStd = ulmo.nc.readShmodeVariable(path, 'seismic_step_stokes_std');
if hasRelax
    relax = ulmo.nc.readShmodeVariable(path, 'seismic_relaxation_stokes');
    relaxStd = ulmo.nc.readShmodeVariable(path, 'seismic_relaxation_stokes_std');
    stepRelaxCov = ulmo.nc.readShmodeVariable(path, 'seismic_step_relaxation_covariance');
else
    relax = zeros(size(step));
    relaxStd = zeros(size(step));
    stepRelaxCov = zeros(size(step));
end
end

function saveCache(path, step, stepStd, relax, relaxStd, stepRelaxCov, ...
    origin, timescale, eqCoord, radius, L, truncation, shannonNum, times, options)
tmpPath = string(tempname(fileparts(path))) + ".nc";
cleanup = onCleanup(@() deletefileifpresent(tmpPath));
ulmo.nc.writeCoordinate(tmpPath, 'origin_time', seconds(origin - datetime(2000, 1, 1)), ...
    'earthquake origin time', 'seconds since 2000-01-01 00:00:00', StandardName = 'time');
ncwriteatt(tmpPath, 'origin_time', 'calendar', 'proleptic_gregorian');
ulmo.nc.writeShCoordinate(tmpPath, L);
writeSeismicField(tmpPath, 'seismic_step_stokes', step, ...
    'co-seismic step Stokes coefficients');
writeSeismicField(tmpPath, 'seismic_step_stokes_std', stepStd, ...
    'co-seismic step Stokes coefficients standard deviation');
ncwriteatt(tmpPath, 'seismic_step_stokes', 'ancillary_variables', 'seismic_step_stokes_std');

description = 'Independent co-seismic step';
if ~ismissing(timescale)
    writeSeismicField(tmpPath, 'seismic_relaxation_stokes', relax, ...
        'asymptotic post-seismic relaxation Stokes coefficients');
    writeSeismicField(tmpPath, 'seismic_relaxation_stokes_std', relaxStd, ...
        'asymptotic post-seismic relaxation Stokes coefficients standard deviation');
    ncwriteatt(tmpPath, 'seismic_relaxation_stokes', 'ancillary_variables', 'seismic_relaxation_stokes_std');
    writeSeismicField(tmpPath, 'seismic_step_relaxation_covariance', stepRelaxCov, ...
        'covariance of co-seismic step and post-seismic relaxation Stokes coefficients');
    ulmo.nc.writeVariable(tmpPath, 'relaxation_timescale', seconds(timescale), ...
        Attributes = {'long_name', 'prescribed post-seismic relaxation timescale', 'units', 's'});
    description = 'Joint co-seismic step and post-seismic relaxation';
end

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
ncwriteatt(tmpPath, '/', 'love_number_source', 'ISSM');
ncwriteatt(tmpPath, '/', 'gldas_removed', double(options.RemoveGLDAS));
ncwriteatt(tmpPath, '/', 'gldas_product', gldasDesc);
ncwriteatt(tmpPath, '/', 'description', description);
ulmo.nc.writeCreationTime(tmpPath);
movefile(tmpPath, path, 'f');
end

function writeSeismicField(path, name, values, longName)
ulmo.nc.writeVariable(path, name, values, Dimensions = {'sh_mode', 'origin_time'}, ...
    FillValue = NaN, Attributes = {'long_name', longName, 'units', '1', 'coordinates', 'sh_degree sh_order'});
end

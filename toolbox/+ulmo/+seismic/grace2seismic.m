%% GRACE2SEISMIC - Estimates independent earthquake corrections from GRACE.
% Fits each earthquake in its own cap using dimensionless Stokes coefficients.
%
% Syntax
%   [seis, seisStd, time, steps, relaxs] = ...
%       ulmo.seismic.grace2seismic(product, eqs, radius, origins, L)
%   [__] = ulmo.seismic.grace2seismic(product, eqs, radius)
%   [__] = ulmo.seismic.grace2seismic(product, eqs, radius, NaT(0, 1), L)
%   [__] = ulmo.seismic.grace2seismic(__, RelaxationTimescales = years(2))
%   [__] = ulmo.seismic.grace2seismic(product, ["Sumatra", "Chile"], 60, ...
%       RelaxationTimescales = years([NaN, 1.5]))
%   [__] = ulmo.seismic.grace2seismic(__, RemoveGLDAS=true, SaveData=false)
%
% Input arguments
%   product - GRACE source as {centre, release, source degree}.
%   eqs - Name or coordinates that identify an earthquake.
%       Unit: degrees for coordinates.
%   radius - Cap radius for the fit.
%       Unit: degree
%   origins (optional) - Earthquake origin times.
%       Use NaT or NaT(0, 1) to use individual or all catalogue origins.
%       Supply an origin for each epicentre that has no catalogue match.
%       Supplied origins are authoritative even for named earthquakes.
%   L (optional) - Maximum localisation/output degree.
%       Default degree: the source degree.
%       The Slepian basis uses degrees 2:L; degrees 0 and 1 are excluded.
%   RelaxationTimescales (name-value) - Relaxation timescale shared by
%       all earthquakes or one per earthquake.
%       A missing entry keeps that earthquake's catalogue timescale, even if
%       a supplied origin overrides the catalogue origin time. An earthquake
%       without a timescale has only a co-seismic step.
%       Default timescales: matched catalogue values.
%   Quantity (name-value) - Output quantity: SD, POT or GRAV.
%       Default quantity: SD (kg/m^2).
%   DimensionOrder (name-value) - Position of the time or earthquake dimension.
%       Use "timefirst" for the first dimension or "timelast" for the last.
%       Default order: "timefirst".
%   TimeRange (name-value) - Inclusive range of GRACE midpoints to return.
%       This does not affect the fit.
%       Default range: all available GRACE observations.
%   RemoveGLDAS (name-value) - Whether to subtract total Noah 2.1 surface load
%       before fitting.
%       If all GLDAS coefficients at degrees 2:L are NaN for
%       a matched epoch, the fit skips it and the correction still covers it.
%       A warning reports the number of skipped epochs within FitRange.
%       Partially missing fields and unmatched epochs raise an error.
%       Default flag: false.
%   Truncation (name-value) - Number of leading Slepian modes to retain.
%       Specify a positive integer, "all", "Shannon" or "Shannon+ties".
%       A positive integer or "all" requires ForceNew=true and SaveData=false.
%       Default selection: "Shannon+ties".
%   PolynomialDegree (name-value) - Polynomial degree for the background in the fit.
%       Default degree: 2.
%   Periods (name-value) - Harmonic periods for the background in the fit.
%       Default periods: years([1, 0.5]).
%   FitRange (name-value) - Inclusive range of GRACE midpoints to fit.
%       Specify whole dates. Cache filenames distinguish dates only.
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
%   ForceNew (name-value) - Whether to refit the requested earthquakes.
%       Default flag: false.
%   SaveData (name-value) - Whether to save seismic fits and upstream data.
%       Default flag: true.
%   BeQuiet (name-value) - Whether to suppress progress messages.
%       Default flag: false.
%
% Output arguments
%   seis, seisStd - Combined correction and standard deviation.
%       Size: (nTime, addmup(L), 4), or (addmup(L), 4, nTime) for "timelast".
%   time - Actual GRACE interval midpoints.
%       Size: (nTime, 1).
%   steps - Co-seismic step amplitudes.
%       Size: (nEqs, addmup(L), 4), or (addmup(L), 4, nEqs) for "timelast".
%   relaxs - Asymptotic post-seismic relaxation amplitudes.
%       Same units, earthquake order and layout as steps.
%       Coefficients are zero for earthquakes with a co-seismic step alone.
%
% Input files
%   earthquake_catalogue.csv
%       Matches earthquake names, aliases and epicentres to origin times.
%       The optional values in relaxation_timescale_yr are in years.
%
% Output files
%   GRACE2SEISMIC-<GRACE>[_<GLDAS>]-<earthquake>[_T<years>]-R<radius>[-L<L>][-F<start>_<end>][-Shannon].nc
%       Save one file per earthquake and fit in the Seismic folder under IFILES.
%       Use the catalogue name and append yyyyMMdd for a different UTC day.
%       For an unmatched epicentre use X<lon>Y<lat>O<yyyyMMdd>.
%       Omit _T<years> for a step alone and -L<L> at the product degree.
%       The radius is in degrees. The -F suffix gives the requested FitRange
%       dates as yyyyMMdd. Omit it when FitRange is unspecified.
%       Append -Shannon only for Truncation="Shannon". The default
%       "Shannon+ties" has no suffix. Changing TimeRange reuses the same fit.
%   seismic_step_stokes, seismic_step_stokes_std - Co-seismic step amplitudes
%       and their standard deviations.
%       netCDF size: (origin_time, sh_mode).
%   seismic_relaxation_stokes, seismic_relaxation_stokes_std - Asymptotic
%       post-seismic amplitudes and their standard deviations.
%       netCDF size: (origin_time, sh_mode).
%   seismic_step_relaxation_covariance - Signed covariance of the two
%       amplitudes for each harmonic mode.
%   relaxation_timescale - Prescribed scalar timescale.
%       Only joint fits store the relaxation fields, covariance and timescale.
%   origin_time - Earthquake origin time.
%   max_sh_degree, max_slep_mode, shannon_number - Maximum degree, retained
%       mode count and Shannon number of the restricted cap basis.
%   The global attributes fit_start and fit_end give the first and last
%   GRACE midpoints used in the fit after excluding missing GLDAS observations.
%   Other attributes record the epicentre, radius, background and GLDAS product.
%
% Notes
%   Fitting and reconstruction use the epoch means of each co-seismic step
%   and post-seismic relaxation. The background uses GRACE midpoints.
%   Degrees 0 and 1 have zero coefficients and standard deviations.
%   ForceNew=true only refreshes the seismic correction caches. The upstream data
%   must be updated separately.
%
%   ISSM load Love numbers are used for both GLDAS and output conversion.
%   GLDAS includes soil moisture, canopy water and snow water equivalent.
%   Masked cells contribute zero in each month. The uncertainty calculation
%   treats GLDAS as fixed and assumes independent Slepian modes and earthquakes.
%   It includes the covariance between each step and its relaxation and
%   is conditional on the prescribed timescales.
%
% See also
%   ulmo.grace.grace2plmt, ulmo.hydrology.gldas2plmt, ulmo.seismic.slept2seismic
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

function [seis, seisStd, time, steps, relaxs] = grace2seismic( ...
    product, eqs, radius, origins, L, options)

arguments (Input)
    product (1, 1) ulmo.grace.GRACESHProduct
    eqs
    radius double {mustBeReal, mustBeFinite, mustBePositive, mustBeLessThanOrEqual(radius, 180)}
    origins datetime = NaT(0, 1);
    L (1, 1) double {mustBeFinite, mustBeInteger, mustBeGreaterThanOrEqual(L, 2)} = product.Degree
    options.RelaxationTimescales
    options.Quantity (1, 1) string {mustBeMember(options.Quantity, ["SD", "POT", "GRAV"])} = "SD"
    options.DimensionOrder (1, 1) string ...
        {mustBeMember(options.DimensionOrder, ["timefirst", "timelast"])} = "timefirst"
    options.TimeRange (1, 2) datetime {mustBeNonempty, mustBeTimeRange}
    options.RemoveGLDAS (1, 1) logical = false
    options.Truncation {ulmo.slepian.mustBeTruncation} = "Shannon+ties"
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

% Resolve GRACE corrections at the requested bandwidth.
assert(L <= product.Degree, 'ULMO:grace2seismic:Bandwidth', 'L must not exceed the GRACE product degree.');
corrs = gracecorrections(product.Release, options);
dfltCorrs = gracecorrections(product.Release, struct());

% Resolve seismic correction fit parameters
eqArgs = {'Origins', origins};
if isfield(options, 'RelaxationTimescales')
    eqArgs = [eqArgs, {'RelaxationTimescales', options.RelaxationTimescales}];
end
[eqCoords, eqIds, origins, timescales] = resolveEarthquakeSpecs(eqs, eqArgs{:});
hasRelax = ~ismissing(timescales);
nEqs = size(eqCoords, 1);

assert(isvector(radius) && (isscalar(radius) || numel(radius) == nEqs), ...
    'ULMO:grace2seismic:EventCount', 'Supply one radius per earthquake or a shared scalar radius.');
if isscalar(radius)
    radius = repmat(radius, nEqs, 1);
end

% Both Shannon selections have distinct cache filenames
fixedCount = isnumeric(options.Truncation) || strcmpi(options.Truncation, "all");
if fixedCount
    options.Truncation = ulmo.slepian.resolveSlepianModeCount(options.Truncation, (L + 1) ^ 2 - 4);
end
hasFitRange = isfield(options, 'FitRange');
nondefault = fixedCount || options.PolynomialDegree ~= 2 || ...
    ~isequal(options.Periods, years([1, 0.5])) || ...
    ~isequal(corrs, dfltCorrs) || ...
    ~isequal(options.RecomputeDegree1, false);
assert(~nondefault || (options.ForceNew && ~options.SaveData), ...
    'ULMO:grace2seismic:NondefaultCache', ...
    'Nondefault fit, truncation or correction settings require ForceNew=true and SaveData=false.');

[timeBound, ~, earthRadius] = ulmo.grace.graceepochs(product, FillGaps = false);
time = mean(timeBound, 2);

fitArgs = {'PolynomialDegree', options.PolynomialDegree, 'Periods', options.Periods, ...
    'TimeBounds', timeBound};
if hasFitRange
    fitArgs = [fitArgs, {'FitRange', options.FitRange}];
end

nModes = (L + 1) ^ 2;
steps = zeros(nModes, nEqs);
stepStds = zeros(nModes, nEqs);
relaxs = zeros(nModes, nEqs);
relaxStds = zeros(nModes, nEqs);
stepRelaxCov = zeros(nModes, nEqs);
stepVars = ["seismic_step_stokes", "seismic_step_stokes_std"];
jointVars = [stepVars, "seismic_relaxation_stokes", "seismic_relaxation_stokes_std", ...
    "seismic_step_relaxation_covariance", "relaxation_timescale"];
gsm = [];
options.CallChain = {['ulmo.seismic.', mfilename]};

gldasProduct = "";
if options.RemoveGLDAS
    gldasProduct = "NOAH21";
end

for iEq = 1:nEqs
    eqId = eqIds(iEq);
    outPath = locateCacheFile(product, gldasProduct, eqId, ...
        timescales(iEq), radius(iEq), L, options);

    reqVars = stepVars;
    if hasRelax(iEq), reqVars = jointVars; end
    if ~options.ForceNew && ulmo.nc.hasVariables(outPath, reqVars)
        [steps(:, iEq), stepStds(:, iEq), relaxs(:, iEq), ...
            relaxStds(:, iEq), stepRelaxCov(:, iEq)] = loadCache(outPath, hasRelax(iEq));
        if ~options.BeQuiet
            fprintf('[ULMO>%s] Loaded %s.\n', callchaintext(options.CallChain), ...
                filehref(outPath, sprintf('%s correction', eqId)));
        end
        continue
    end

    % All earthquakes share the same GRACE observations, so load them once
    if isempty(gsm)
        [gsm, isAvailable] = loadGraceData(product, gldasProduct, corrs, ...
            time, timeBound, earthRadius, L, options);
        if hasFitRange
            inFitRange = time >= options.FitRange(1) & time <= options.FitRange(2);
        else
            inFitRange = true(size(time));
        end
        fitTime = time(inFitRange & isAvailable);
        nMissing = nnz(inFitRange & ~isAvailable);
        if nMissing > 0
            warning('ULMO:grace2seismic:MissingGldas', ...
                'Missing GLDAS data reduced the number of GRACE epochs in the fit by %d.', nMissing);
        end
    end
    [G, ~, N] = ulmo.slepian.glmalpha(radius(iEq), [2, L], ...
        CapCentre = eqCoords(iEq, :), Truncation = options.Truncation, ...
        SaveData = options.SaveData, BeQuiet = true);

    [steps(:, iEq), stepStds(:, iEq), relaxs(:, iEq), ...
        relaxStds(:, iEq), stepRelaxCov(:, iEq)] = fitOneEarthquake( ...
        gsm, G, time, origins(iEq), timescales(iEq), fitArgs);

    if options.SaveData
        saveCache(outPath, steps(:, iEq), stepStds(:, iEq), ...
            relaxs(:, iEq), relaxStds(:, iEq), stepRelaxCov(:, iEq), ...
            origins(iEq), timescales(iEq), eqCoords(iEq, :), radius(iEq), ...
            L, size(G, 2), N, fitTime, options);
        if ~options.BeQuiet
            fprintf('[ULMO>%s] Saved %s.\n', callchaintext(options.CallChain), ...
                filehref(outPath, sprintf('%s correction', eqId)));
        end
    end
end

[stepFun, relaxFun] = ulmo.seismic.evaluateFitFunctions(time, StepTimes = origins, ...
    RelaxationTimes = origins(hasRelax), RelaxationTimescales = timescales(hasRelax), ...
    TimeBounds = timeBound);
keep = true(numel(time), 1);

if isfield(options, "TimeRange")
    keep = time >= options.TimeRange(1) & time <= options.TimeRange(2);
end

% Each relaxation column pairs with the step for the same earthquake
stepFun = stepFun(keep, :).';
relaxFun = relaxFun(keep, :).';
seis = steps * stepFun;
seisVar = (stepStds .^ 2) * (stepFun .^ 2);
if any(hasRelax)
    seis = seis + relaxs(:, hasRelax) * relaxFun;
    seisVar = seisVar + (relaxStds(:, hasRelax) .^ 2) * (relaxFun .^ 2);
    crossTerm = 2 * stepRelaxCov(:, hasRelax) * (stepFun(hasRelax, :) .* relaxFun);
    % Cancellation between the variance and covariance terms can leave a
    % small negative residual for nearly perfectly anticorrelated amplitudes
    seisVar = max(0, seisVar + crossTerm, "includemissing");
end
seisStd = sqrt(seisVar);
time = time(keep);

seis = formatShOutput(seis, earthRadius, options);
seisStd = formatShOutput(seisStd, earthRadius, options);
steps = formatShOutput(steps, earthRadius, options);
relaxs = formatShOutput(relaxs, earthRadius, options);
end

%% FITONEEARTHQUAKE - Fits one earthquake in its cap and projects the amplitudes to Stokes coefficients
function [step, stepStd, relax, relaxStd, cov] = fitOneEarthquake( ...
    gsm, G, time, origin, timescale, fitArgs)
if ismissing(timescale)
    timescale = [];
end

[stepSlep, stepStdSlep, relaxSlep, relaxStdSlep, covSlep] = ulmo.seismic.slept2seismic( ...
    gsm.' * G, time, origin, [], fitArgs{:}, RelaxationTimescales = timescale);

% Convert from Slepian modes back to spherical harmonics
G2 = G .^ 2;
step = G * stepSlep.';
stepStd = sqrt(G2 * (stepStdSlep.' .^ 2));
if isempty(timescale)
    relax = zeros(size(step));
    relaxStd = zeros(size(step));
    cov = zeros(size(step));
else
    relax = G * relaxSlep.';
    relaxStd = sqrt(G2 * (relaxStdSlep.' .^ 2));
    cov = G2 * covSlep.';
end
end

function [gsm, isAvailable] = loadGraceData(product, gldasProduct, corrs, time, timeBound, earthRadius, Lmax, options)
[gsmShlmcs, ~, expTimes] = ulmo.grace.grace2plmt(product, "GRAV", ...
    OutputFormat = "timefirst", TimeFormat = "datetime", ...
    Deg1Correction = corrs.Deg1Correction, ...
    C2030Correction = corrs.C2030Correction, ...
    RecomputeDegree1 = options.RecomputeDegree1, ...
    ForceNew = false, SaveData = options.SaveData, ...
    BeQuiet = options.BeQuiet, CallChain = options.CallChain);
[matched, locs] = ismember(time, expTimes);
assert(all(matched) && numel(expTimes) == numel(time), ...
    'ULMO:grace2seismic:Dates', 'GRACE coefficients must match every actual solution window.');
nRows = addmup(Lmax);
assert(size(gsmShlmcs, 2) >= nRows, ...
    'ULMO:grace2seismic:Bandwidth', 'The loaded GRACE record does not cover Lmax.');

gsm = ulmo.sh.shlmcs2shmode(gsmShlmcs(locs, 1:nRows, :), DimensionOrder = "timefirst");

[~, shDegree] = addmout(Lmax);
fittedModes = shDegree >= 2;
assert(all(isfinite(gsm(fittedModes, :)), 'all'), ...
    'ULMO:grace2seismic:MissingCoefficients', ...
    'GRACE degrees 2:Lmax must be finite at every observation.');

if gldasProduct ~= ""
    [gldasShlmcs, gldasTime] = ulmo.hydrology.gldas2plmt(gldasProduct, Lmax, ...
        TimeStep = "GRACE", Component = "total", Quantity = "GRAV", ...
        EquatorRadius = earthRadius, LoveNumSource = "ISSM", ...
        ForceNew = false, SaveData = options.SaveData, ...
        BeQuiet = options.BeQuiet, CallChain = options.CallChain);
    % Each actual GRACE epoch must use a distinct CSR midpoint in time order.
    idx = ulmo.time.matchEpochs(timeBound, gldasTime);
    assert(all(idx > 0) && all(diff(idx) > 0), ...
        'ULMO:grace2seismic:GldasCoverage', 'Each GRACE window needs a distinct GLDAS midpoint.');
    gldas = ulmo.sh.shlmcs2shmode(gldasShlmcs(idx, :, :), DimensionOrder = "timefirst");
    % Keep missing fields as NaN so fittimeseries skips them in every Slepian mode.
    isAvailable = ~all(isnan(gldas(fittedModes, :)), 1).';
    assert(all(isfinite(gldas(fittedModes, isAvailable)), 'all'), ...
        'ULMO:grace2seismic:GldasCoverage', ...
        'GLDAS degrees 2:Lmax must be all finite or all NaN at each observation.');

    gsm = gsm - gldas;
else
    isAvailable = true(size(time));
end

gsm(~fittedModes, :) = 0;
end

%% Subfunctions
function shlmcs = formatShOutput(shmode, earthRadius, options)
% Keep time first through the quantity conversion
shlmcs = ulmo.sh.shmode2shlmcs(shmode, DimensionOrder = "timefirst");
if options.Quantity ~= "GRAV" && ~isempty(shlmcs)
    shlmcs = convertgravity(shlmcs, "GRAV", options.Quantity, ...
        EquatorRadius = earthRadius, LoveNumSource = "ISSM");
end

if options.DimensionOrder == "timelast"
    shlmcs = permute(shlmcs, [2, 3, 1]);
end
end

function path = locateCacheFile(product, gldas, eqId, timescale, radius, Lmax, options)
dataFolder = fullfile(getenv("IFILES"), "Seismic");

stem = "GRACE2SEISMIC-" + product.Id;
if gldas ~= ""
    stem = stem + "_" + gldas;
end
stem = stem + "-" + eqId;

if ~ismissing(timescale)
    stem = stem + "_T" + num2filename(years(timescale));
end
stem = stem + "-R" + num2filename(radius);
if Lmax ~= product.Degree
    stem = stem + "-L" + Lmax;
end

if isfield(options, "FitRange")
    stem = stem + "-F" + erase(join(string(options.FitRange, "yyyyMMdd"), "_"), "-");
end

if strcmpi(options.Truncation, "Shannon")
    stem = stem + "-Shannon";
end
path = fullfile(dataFolder, stem + ".nc");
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
    origin, timescale, eqCoord, radius, Lmax, truncation, shannonNum, fitTime, options)
dataFolder = fileparts(path);
if ~isfolder(dataFolder), mkdir(dataFolder); end
tmpPath = string(tempname(dataFolder)) + ".nc";
cleanup = onCleanup(@() deletefileifpresent(tmpPath));
ulmo.nc.writeCoordinate(tmpPath, 'origin_time', seconds(origin - datetime(2000, 1, 1)), ...
    'earthquake origin time', 'seconds since 2000-01-01 00:00:00', StandardName = 'time');
ncwriteatt(tmpPath, 'origin_time', 'calendar', 'proleptic_gregorian');
ulmo.nc.writeShCoordinate(tmpPath, Lmax);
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
ncwriteatt(tmpPath, '/', 'fit_start', char(string(fitTime(1), 'yyyy-MM-dd HH:mm:ss')));
ncwriteatt(tmpPath, '/', 'fit_end', char(string(fitTime(end), 'yyyy-MM-dd HH:mm:ss')));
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

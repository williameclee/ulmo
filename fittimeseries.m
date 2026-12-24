%% FITTIMESERIES - Fits polynomial, periodic, step and relaxation terms to time series sharing a time axis.
% Each series is fitted independently by ordinary or weighted least squares.
% All terms in a series are fitted jointly.
% The polynomial can be returned as coefficients or interval-average
% derivatives, with associated standard errors.
%
% Syntax
%   poly = fittimeseries(t, x)
%   [poly, harmon, xFit] = fittimeseries(t, x, sigma, p, periods)
%   [poly, harmon, xFit, polyStd, harmonStd] = fittimeseries(__)
%   [poly, harmon, xFit, polyStd, harmonStd, polyCov] = fittimeseries(__)
%   [poly, harmon, xFit, polyStd, harmonStd, polyCov, ...
%       step, stepStd] = fittimeseries(__, StepTimes=eventTimes)
%   [poly, harmon, xFit, polyStd, harmonStd, polyCov, ...
%       step, stepStd, relax, relaxStd, eventCov] = ...
%       fittimeseries(__, StepTimes=eventTimes, RelaxationTimes=onsets, ...
%       RelaxationTimeScales=tau, TimeBounds=bounds)
%   [__] = fittimeseries(__, "Name", Value)
%
% Input arguments
%   t - Observation times.
%       Size: (nTime, 1) or (1, nTime).
%   x - Observations.
%       Nonfinite observations are excluded from fitting separately for each series.
%       For square inputs, rows correspond to observation times.
%       Size: (nTime, nSeries) or (nSeries, nTime).
%   sigma (optional) - Observation standard deviations used for weighting.
%       Supply one vector shared by all series or one value per observation.
%       Either orientation is accepted independently of x.
%       Weights are 1./sigma.^2. NaN excludes an observation.
%       Size: (nTime, 1) or (nTime, nSeries), or their transposes.
%       Unit: same as x.
%       Default value: [] for ordinary least squares.
%   p (optional) - Polynomial degree.
%       Default degree: 2.
%   periods (optional) - Periods of the fitted background harmonics.
%       Unit: years for datetime or duration t, otherwise the units of t.
%       Default periods: none.
%   StepTimes (name-value) - Onsets of permanent steps.
%       Default step times: none.
%   RelaxationTimes (name-value) - Onsets of exponential relaxations.
%       Each term is zero through its onset and grows as
%       1 - exp(-(t - onset)/tau) afterwards.
%       Default relaxations: none.
%   RelaxationTimeScales (name-value) - Prescribed relaxation timescales.
%       Supply one timescale for all onsets or one per onset.
%       Default timescales: none.
%   TimeBounds (name-value) - Start and exclusive end of each observation epoch.
%       When provided, fitting and reconstruction use epoch means for steps and relaxations.
%       Size: (nTime, 2).
%       Default value: [] for point samples.
%   PeriodicFormat (name-value) - Representation of the harmonic outputs.
%       - "cos-sin": cosine and sine coefficients (default).
%       - "sin-cos": sine and cosine coefficients.
%       - "amp-phase": amplitude and phase lag, using A*cos(omega*t-phi).
%   PolynomialFormat (name-value) - Representation of the polynomial outputs.
%       Applies to poly, polyStd and polyCov.
%       - "coefficients": coefficients in ascending power order (default).
%       - "average-derivatives": interval averages of derivatives of orders
%           0 through p over AverageRange. Order 0 is the mean level,
%           order 1 the mean trend, and order 2 the mean acceleration.
%   Reconstruction (name-value) - Components included in xFit.
%       - "includeharmonics": all fitted terms (default).
%       - "omitharmonics": polynomial, step and relaxation terms.
%       - "onlyharmonics": periodic terms only; zero at valid times when
%           periods is empty, and NaN at nonfinite times.
%   FitRange (name-value) - Inclusive time interval selecting observations for fitting.
%       Default interval: earliest to latest nonmissing observation time.
%   AverageRange (name-value) - Interval used for average-derivative outputs.
%       In "average-derivatives" mode, endpoints must be finite and the
%       interval must have positive length.
%       The interval may extend beyond FitRange, implying extrapolation.
%       Default interval: same as FitRange.
%       This option has no effect in "coefficients" mode.
%
% Output arguments
%   poly - Polynomial coefficients or average derivatives.
%       Row k+1 corresponds to power/derivative order k, for k = 0:p.
%       In "average-derivatives" mode, each entry is the integral of the
%       kth derivative of the fitted polynomial divided by interval length.
%       For q(t) = b0+b1*t+b2*t^2 over [a,b], the average trend is
%       b1+b2*(a+b), and the average acceleration is 2*b2.
%       Unit: units of x / (time unit)^k; the time unit is years for
%           datetime/duration input and the units of t for numeric input
%       Size: (p + 1, nSeries)
%   harmon - Harmonic coefficients or amplitude/phase pairs.
%       The two columns follow PeriodicFormat. For datetime input,
%       amplitude/phase output expresses the phase lag in days; otherwise
%       it is in radians. Phase is referenced to the converted time origin.
%       At exactly zero amplitude, phase is NaN.
%       Unit: same as x for coefficients/amplitudes; days or radians for phase
%       Size: (nPeriod, 2, nSeries)
%   xFit - Reconstructed values at the original input times.
%       Unit: same as x
%       Size: same as x
%   polyStd - Standard errors of the polynomial outputs.
%       Average-derivative errors propagate the full fitted polynomial
%       coefficient covariance, including off-diagonal terms.
%       The units and dimensions are the same as poly.
%   harmonStd - Standard errors of the harmonic outputs.
%       Amplitude/phase errors use first-order covariance propagation.
%       At exactly zero amplitude, both transformed errors are NaN.
%       The units and dimensions are the same as harmon.
%   polyCov - Covariance matrix of the polynomial outputs for each series.
%       In "coefficients" mode, this is the coefficient covariance C.
%       In "average-derivatives" mode, this is A*C*A.', where A maps
%       coefficients to average derivatives over AverageRange.
%       The diagonal gives the squared standard errors in polyStd.
%       Unit: product of the units of the corresponding entries in poly.
%       Size: (p+1, p+1, nSeries)
%   step - Signed permanent step amplitudes.
%       Unit: same as x
%       Size: (nSteps, nSeries)
%   stepStd - Standard errors of the step amplitudes from the joint coefficient covariance.
%       The units and dimensions are the same as step.
%   relax - Signed asymptotic amplitudes of the relaxation terms.
%       Unit: same as x
%       Size: (nRelaxations, nSeries)
%   relaxStd - Standard errors of the relaxation amplitudes for the prescribed timescales.
%       The units and dimensions are the same as relax.
%   eventCov - Covariance of the event amplitudes scaled by residual variance.
%       Both axes list steps first, then relaxations, each in input order.
%       Unit: squared units of x
%       Size: ((nSteps + nRelaxations), (nSteps + nRelaxations), nSeries)
%
% Notes
%   Specify StepTimes, RelaxationTimes, TimeBounds, FitRange and AverageRange
%   in the same time type as t. Each fit excludes invalid times and nonfinite
%   observations.
%   Each series must retain more valid observations than fitted parameters.
%   Coefficient covariance is scaled by residual variance, using the
%   residual degrees of freedom. Weighted fits use weighted residual
%   variance, so supplied sigma values act as relative uncertainty weights.
%   Reported uncertainties are standard errors. The fit assumes no temporal
%   correlation in the residuals.
%
% See also
%   ulmo.seismic.evaluateFitFunctions
%
% Author
%   2025/06/03, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/24, En-Chi Lee (williameclee@arizona.edu)

function [poly, harmon, xFit, polyStd, harmonStd, polyCov, ...
    step, stepStd, relax, relaxStd, eventCov] = fittimeseries( ...
    t, x, sigma, p, periods, options)

arguments (Input)
    t (:, 1) {mustBeA(t, {'numeric', 'datetime', 'duration'}), mustBeNonempty}
    x (:, :) {mustBeNumeric, mustBeReal, mustBeNonempty}
    sigma (:, :) {mustBeNumeric, mustBeReal} = []
    p (1, 1) double {mustBeInteger, mustBeNonnegative} = 2
    periods (1, :) {mustBeA(periods, {'numeric', 'duration'})} = []
    options.StepTimes {mustBeCompatibleStepTimes(options.StepTimes, t)} = []
    options.RelaxationTimes (1, :) {mustBeRelaxationTimes(options.RelaxationTimes, t)} = []
    options.RelaxationTimeScales (1, :) = []
    options.TimeBounds {ulmo.time.mustBeTimeBounds(options.TimeBounds, t)} = []
    options.PeriodicFormat (1, 1) string ...
        {mustBeMember(options.PeriodicFormat, ["sin-cos", "cos-sin", "amp-phase"])} ...
        = "cos-sin"
    options.PolynomialFormat (1, 1) string ...
        {mustBeMember(options.PolynomialFormat, ["coefficients", "average-derivatives"])} ...
        = "coefficients"
    options.Reconstruction (1, 1) string ...
        {mustBeMember(options.Reconstruction, ["includeharmonics", "omitharmonics", "onlyharmonics"])} ...
        = "includeharmonics"
    options.FitRange (1, 2) {mustBeCompatibleRange(options.FitRange, t)} = ...
        [min(t(:), [], 'omitmissing'), max(t(:), [], 'omitmissing')]
    options.AverageRange (1, 2) {mustBeCompatibleRange(options.AverageRange, t)}
end

arguments (Output)
    poly (:, :) {mustBeNumeric}
    harmon {mustBeNumeric}
    xFit (:, :) {mustBeNumeric}
    polyStd (:, :) {mustBeNumeric}
    harmonStd {mustBeNumeric}
    polyCov {mustBeNumeric}
    step (:, :) {mustBeNumeric}
    stepStd (:, :) {mustBeNumeric}
    relax (:, :) {mustBeNumeric}
    relaxStd (:, :) {mustBeNumeric}
    eventCov {mustBeNumeric}
end

%% Validate inputs and normalise time and data orientation
if ~isfield(options, 'AverageRange')
    options.AverageRange = options.FitRange;
end

validateRelaxationTimeScales(options.RelaxationTimeScales, options.RelaxationTimes, t);
nTime = numel(t);
[x, isTransposed] = normaliseData(double(x), nTime, 'x');
nSeries = size(x, 2);

if ~isempty(sigma)
    sigma = normaliseData(double(sigma), nTime, 'sigma');

    assert(size(sigma, 2) == 1 || size(sigma, 2) == nSeries, ...
        'ULMO:fittimeseries:SizeMismatch', ...
        'Supply one shared column of standard deviations or one per series.');
    assert(~any(isinf(sigma) | sigma <= 0, 'all'), 'ULMO:fittimeseries:InvalidSigma', ...
        'Nonmissing sigma values must be finite and positive.');

    if size(sigma, 2) == 1
        sigma = repmat(sigma, 1, nSeries);
    end
end

fitRange = options.FitRange(:);
averageRange = options.AverageRange(:);
observationTime = t;
isDatetime = isdatetime(t);

if isDatetime
    firstValid = find(~isnat(t), 1);

    assert(~isempty(firstValid), 'fittimeseries:InvalidTime', ...
        'At least one valid time is required.');

    tRef = dateshift(t(firstValid), 'start', 'year');
    t = years(t - tRef);
    fitRange = years(fitRange - tRef);
    averageRange = years(averageRange - tRef);
elseif isduration(t)
    t = years(t);
    fitRange = years(fitRange);
    averageRange = years(averageRange);
else
    assert(isreal(t), 'fittimeseries:InvalidTime', 'Times must be real.');
    t = double(t);
    fitRange = double(fitRange);
    averageRange = double(averageRange);
end

if isduration(periods)
    periods = years(periods);
end
periods = double(periods);
assert(isreal(periods) && all(isfinite(periods) & periods > 0, 'all'), ...
    'fittimeseries:InvalidPeriods', 'Periods must be finite, real and positive.');

polyTransform = [];
if options.PolynomialFormat == "average-derivatives"
    assert(all(isfinite(averageRange)) && averageRange(2) > averageRange(1), ...
        'ULMO:fittimeseries:InvalidAverageRange', ...
        'AverageRange must have finite endpoints and positive length.');
    polyTransform = averagederivativematrix(p, averageRange);
end

%% Shared design for fitting and reconstruction
nSteps = numel(options.StepTimes);
nRelaxations = numel(options.RelaxationTimes);
nEvents = nSteps + nRelaxations;
polyIdxs = 1:p + 1;
harmonIdxs = p + 1 + (1:2 * numel(periods));
eventIdxs = p + 1 + numel(harmonIdxs) + (1:nEvents);
stepIdxs = eventIdxs(1:nSteps);
relaxIdxs = eventIdxs(nSteps + 1:end);
nParams = p + 1 + numel(harmonIdxs) + nEvents;

inRange = isfinite(t) & t >= fitRange(1) & t <= fitRange(2);
design = zeros(nTime, nParams);
design(:, polyIdxs) = t .^ (0:p);

% Scale the polynomial once over FitRange. Scaling bounded event and
% harmonic columns separately can amplify roundoff at sampled zeros.
polyScales = ones(1, p + 1);
if any(inRange)
    polyScales = max(abs(design(inRange, polyIdxs)), [], 1);
    polyScales(polyScales == 0) = 1;
    design(:, polyIdxs) = design(:, polyIdxs) ./ polyScales;
end

for iPeriod = 1:numel(periods)
    % Preserve exact zeros at half cycles so roundoff cannot mask rank loss.
    halfCycles = 2 * t / periods(iPeriod);
    design(:, harmonIdxs(2 * iPeriod + (-1:0))) = [cospi(halfCycles), sinpi(halfCycles)];
end

if nEvents > 0
    [design(:, stepIdxs), design(:, relaxIdxs)] = seismicFitFunctions(observationTime, options);
end

switch options.Reconstruction
    case "includeharmonics"
        reconIdxs = 1:nParams;
    case "omitharmonics"
        reconIdxs = [polyIdxs, eventIdxs];
    case "onlyharmonics"
        reconIdxs = harmonIdxs;
end

poly = nan(p + 1, nSeries);
polyStd = nan(p + 1, nSeries);
polyCov = nan(p + 1, p + 1, nSeries);

harmon = nan(numel(periods), 2, nSeries);
harmonStd = harmon;
step = nan(nSteps, nSeries);
stepStd = step;
relax = nan(nRelaxations, nSeries);
relaxStd = relax;
eventCov = nan(nEvents, nEvents, nSeries);
xFit = nan(size(x));

%% Fitting
for iSeries = 1:nSeries
    isValid = inRange & isfinite(x(:, iSeries));
    fitSigma = [];

    if ~isempty(sigma)
        isValid = isValid & isfinite(sigma(:, iSeries));
        fitSigma = sigma(isValid, iSeries);
    end

    nValid = nnz(isValid);
    assert(nValid > nParams, 'ULMO:fittimeseries:InsufficientData', ...
        'Series %d needs more than %d valid observations but has %d.', ...
        iSeries, nParams, nValid);

    [coeffs, covMtx] = fitOneSeries(design(isValid, :), x(isValid, iSeries), ...
        fitSigma, iSeries);
    coeffStd = sqrt(diag(covMtx));
    xFit(:, iSeries) = design(:, reconIdxs) * coeffs(reconIdxs);

    % Restore polynomial units after reconstruction in the scaled basis.
    poly(:, iSeries) = coeffs(polyIdxs) ./ polyScales.';
    seriesPolyCov = covMtx(polyIdxs, polyIdxs) ./ polyScales.' ./ polyScales;
    if ~isempty(polyTransform)
        poly(:, iSeries) = polyTransform * poly(:, iSeries);
        seriesPolyCov = polyTransform * seriesPolyCov * polyTransform.';
        seriesPolyCov = (seriesPolyCov + seriesPolyCov.') / 2;
    end
    polyCov(:, :, iSeries) = seriesPolyCov;
    polyStd(:, iSeries) = sqrt(max(diag(seriesPolyCov), 0));

    [harmon(:, :, iSeries), harmonStd(:, :, iSeries)] = formatHarmonics( ...
        coeffs, coeffStd, covMtx, harmonIdxs, periods, options.PeriodicFormat, isDatetime);

    step(:, iSeries) = coeffs(stepIdxs);
    stepStd(:, iSeries) = coeffStd(stepIdxs);
    relax(:, iSeries) = coeffs(relaxIdxs);
    relaxStd(:, iSeries) = coeffStd(relaxIdxs);
    eventCov(:, :, iSeries) = covMtx(eventIdxs, eventIdxs);
end

xFit(~isfinite(t), :) = NaN;

if isTransposed
    xFit = xFit.';
end
end

%% Subfunctions
function [data, isTransposed] = normaliseData(data, nTime, name)
isTransposed = false;

if size(data, 1) == nTime
    return
elseif size(data, 2) == nTime
    data = data.';
    isTransposed = true;
else
    error('ULMO:fittimeseries:SizeMismatch', ...
        '%s must have a dimension matching the shared time axis (%d).', name, nTime);
end
end

function [step, relax] = seismicFitFunctions(t, options)
stepTimes = options.StepTimes;
relaxTimes = options.RelaxationTimes;
scales = options.RelaxationTimeScales;
bounds = options.TimeBounds;

% Numeric axes have arbitrary units. Represent one unit as one second
% throughout so the evaluator preserves elapsed time divided by timescale.
if isnumeric(t)
    t = seconds(double(t));
    if ~isempty(stepTimes)
        stepTimes = seconds(double(stepTimes));
    end
    if ~isempty(relaxTimes)
        relaxTimes = seconds(double(relaxTimes));
        scales = seconds(double(scales));
    end
    if ~isempty(bounds)
        bounds = seconds(double(bounds));
    end
end

[step, relax] = ulmo.seismic.evaluateFitFunctions(t, StepTimes = stepTimes, ...
    RelaxationTimes = relaxTimes, RelaxationTimeScales = scales, TimeBounds = bounds);
end

function [coeffs, covMtx] = fitOneSeries(X, x, sigma, iSeries)
if ~isempty(sigma)
    X = X ./ sigma;
    x = x ./ sigma;
end

% Check identifiability after selection and weighting for each series.
[nObs, nParams] = size(X);
assert(rank(X) == nParams, 'ULMO:fittimeseries:RankDeficient', ...
    'Series %d has linearly dependent model columns after data selection.', iSeries);

% Use the same factorisation for the fit and its residual-scaled covariance.
[Q, R] = qr(X, "econ");
coeffs = R \ (Q.' * x);
resid = x - X * coeffs;
residVar = sum(resid .^ 2) / (nObs - nParams);
inverseR = R \ eye(nParams);
covMtx = residVar * (inverseR * inverseR.');
end

function [harmon, harmonStd] = formatHarmonics(coeffs, coeffStd, covMtx, ...
    harmonIdxs, periods, periodicFormat, isDatetime)
harmon = coeffs(harmonIdxs);
harmonStd = coeffStd(harmonIdxs);

harmon = reshape(harmon, [2, numel(periods)])';
harmonStd = reshape(harmonStd, [2, numel(periods)])';

%% Post-processing coefficients
if strcmpi(periodicFormat, "sin-cos")
    harmon = harmon(:, [2, 1]);
    harmonStd = harmonStd(:, [2, 1]);
elseif strcmp(periodicFormat, "amp-phase")
    nPeriods = numel(periods);
    harmon = nan(nPeriods, 2);
    harmonStd = nan(nPeriods, 2);

    for iPeriod = 1:nPeriods
        % Indices in the original coefficient vector and full covariance.
        idx = harmonIdxs(2 * (iPeriod - 1) + [1, 2]);
        c = coeffs(idx(1));
        s = coeffs(idx(2));
        Ccs = covMtx(idx, idx);

        A = hypot(c, s);
        harmon(iPeriod, 1) = A;

        % At zero amplitude, phase and this linearisation are undefined.
        if A == 0
            continue
        end

        phi = mod(atan2(s, c), 2 * pi);

        J = [c / A, s / A;
            -s / A ^ 2, c / A ^ 2];

        Cap = J * Ccs * J.';
        Cap = (Cap + Cap.') / 2; % Remove roundoff asymmetry

        % Phase in days for datetime input, otherwise in radians.
        if isDatetime
            phaseScale = days(years(periods(iPeriod))) / (2 * pi);
            phi = phi * phaseScale;

            D = diag([1, phaseScale]);
            Cap = D * Cap * D.';
        end

        harmon(iPeriod, :) = [A, phi];

        % Clamp tiny negative variances caused by roundoff.
        harmonStd(iPeriod, :) = sqrt(max(diag(Cap), 0)).';
    end
end
end

function mustBeCompatibleStepTimes(value, t)
if isempty(value) && ((isnumeric(value) && isreal(value)) || isdatetime(value) || isduration(value))
    return
end
assert(matchesTimeType(value, t) && isvector(value), 'ULMO:fittimeseries:InvalidStepTimes', ...
    'StepTimes must be a real vector of the same time type as t, or empty.');
assert(all(isfinite(value), 'all') && numel(unique(value)) == numel(value), ...
    'ULMO:fittimeseries:InvalidStepTimes', 'StepTimes must contain finite, distinct event times.');
end

function valid = matchesTimeType(value, t)
valid = (isnumeric(t) && isnumeric(value) && isreal(value)) ...
    || (isdatetime(t) && isdatetime(value)) ...
    || (isduration(t) && isduration(value));
end

function mustBeRelaxationTimes(onsets, t)
if isempty(onsets) && (isnumeric(onsets) || isdatetime(onsets) || isduration(onsets))
    return
end

assert(matchesTimeType(onsets, t) && isvector(onsets) && all(isfinite(onsets)), ...
    'ULMO:fittimeseries:InvalidRelaxationTimes', ...
    'RelaxationTimes must be a vector of finite onsets of the same time type as t.');
end

function validateRelaxationTimeScales(scales, onsets, t)
if isempty(onsets) && isempty(scales) && (isnumeric(scales) || isduration(scales))
    return
end

if ~isvector(scales) || isempty(onsets) || ...
        ~(isscalar(scales) || numel(scales) == numel(onsets))
    error('ULMO:fittimeseries:InvalidRelaxationTimeScales', ...
        'Supply one shared timescale or one per relaxation onset.');
end

if ~isnumeric(t) && isduration(scales)
    scales = seconds(scales);
elseif ~isnumeric(t) || ~isnumeric(scales) || ~isreal(scales)
    error('ULMO:fittimeseries:InvalidRelaxationTimeScales', ...
        'Use real numeric timescales for numeric t and durations for datetime or duration t.');
end

if any(~isfinite(scales) | scales <= 0)
    error('ULMO:fittimeseries:InvalidRelaxationTimeScales', ...
        'Relaxation timescales must be finite and positive.');
end

if numel(unique(onsets)) == numel(onsets)
    return
end

if isscalar(scales) || height(unique(table(onsets(:), scales(:)))) < numel(onsets)
    error('ULMO:fittimeseries:DuplicateRelaxation', ...
        'Each relaxation onset and timescale pair must be distinct.');
end
end

function mustBeCompatibleRange(value, t)
assert(matchesTimeType(value, t) && ~any(ismissing(value)), ...
    'ULMO:fittimeseries:InvalidRange', ...
    'Ranges must contain real, nonmissing endpoints of the same time type as t.');
assert(value(1) <= value(2), 'ULMO:fittimeseries:InvalidRange', ...
    'Range endpoints must be in ascending order.');
end

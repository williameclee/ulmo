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
%       RelaxationTimescales=tau, TimeBounds=bounds)
%   [__] = fittimeseries(__, "Name", Value)
%
% Input arguments
%   t - Observation times.
%       Class: datetime or duration.
%       Size: (nTime, 1).
%   x - Observations.
%       Each column contains one time series.
%       Size: (nTime, nSeries).
%   sigma (optional) - Observation standard deviations used for weighting.
%       Supply one column for all series or one column per series.
%       Specify finite, positive values. Use NaN to exclude an observation.
%       Size: (nTime, 1) or (nTime, nSeries).
%       Unit: same as x.
%       Default weighting: [] for ordinary least squares.
%   p (optional) - Polynomial degree.
%       Specify a non-negative integer.
%       Size: scalar.
%       Default degree: 2.
%   periods (optional) - Periods of the fitted harmonics.
%       Each period must be finite and positive.
%       Class: duration.
%       Size: (1, nPeriod).
%       Default periods: [] for no harmonics.
%   StepTimes (name-value) - Times of permanent steps.
%       Specify distinct, finite times.
%       Class: same as t.
%       Size: (1, nSteps).
%       Default step times: [] for no steps.
%   RelaxationTimes (name-value) - Start times of exponential relaxations.
%       Specify a finite time for each relaxation.
%       Class: same as t.
%       Size: (1, nRelaxs).
%       Default start times: [] for no relaxations.
%   RelaxationTimescales (name-value) - Prescribed relaxation timescales.
%       Supply one timescale for all relaxations or one per relaxation.
%       Each timescale must be finite and positive.
%       Use distinct timescales for repeated start times.
%       Class: duration.
%       Size: scalar or (1, nRelaxs).
%       Default timescales: [] when RelaxationTimes is empty.
%   TimeBounds (name-value) - Bounds of the observation epochs.
%       Each row gives the inclusive start and exclusive end of an epoch.
%       The fit and reconstruction use epoch means for steps and relaxations.
%       Class: same as t.
%       Size: (nTime, 2).
%       Default bounds: [] for point samples.
%   PeriodicFormat (name-value) - Representation of the harmonic outputs.
%       - "cos-sin": cosine and sine coefficients.
%       - "sin-cos": sine and cosine coefficients.
%       - "amp-phase": amplitude and phase lag relative to a cosine.
%       Size: scalar.
%       Default format: "cos-sin".
%   PolynomialFormat (name-value) - Representation of the polynomial outputs.
%       Applies to poly, polyStd and polyCov.
%       - "coefficients": coefficients in ascending power order.
%       - "average-derivatives": averages of derivatives of orders 0
%           through p over AverageRange. The first three orders give
%           the mean level, mean trend and mean acceleration.
%       Size: scalar.
%       Default format: "coefficients".
%   Reconstruction (name-value) - Components included in xFit.
%       - "includeharmonics": all fitted terms.
%       - "omitharmonics": polynomial, step and relaxation terms.
%       - "onlyharmonics": harmonics only. If periods is empty, xFit
%           is zero at valid times.
%       Size: scalar.
%       Default reconstruction: "includeharmonics".
%   FitRange (name-value) - Inclusive interval for fitting.
%       Class: same as t.
%       Size: (1, 2).
%       Default interval: earliest to latest nonmissing observation time.
%   AverageRange (name-value) - Interval for averaging polynomial derivatives.
%       In "average-derivatives" mode, specify finite endpoints in strictly
%       increasing order. Extending the interval beyond FitRange requires
%       extrapolation. This option has no effect in "coefficients" mode.
%       Class: same as t.
%       Size: (1, 2).
%       Default interval: FitRange.
%
% Output arguments
%   poly, polyStd - Polynomial coefficients or average derivatives and their standard errors.
%       Row k+1 corresponds to power or derivative order k, for k = 0:p.
%       For q(t) = b0+b1*t+b2*t^2 over [a,b], the average trend is
%       b1+b2*(a+b), and the average acceleration is 2*b2.
%       Size: (p + 1, nSeries).
%       Unit: units of x / year^k.
%   harmon, harmonStd - Harmonic coefficients or amplitudes and phase lags, and their standard errors.
%       Rows follow the order of periods. PeriodicFormat determines the
%       column order. The lag is measured from the harmonic origin and
%       wrapped to one period. At zero amplitude, the lag and standard errors are NaN.
%       Size: (nPeriod, 2, nSeries).
%       Unit of coefficients and amplitudes: same as x.
%       Unit of phase lag: days for datetime input, radians for duration input.
%   xFit - Reconstructed values at the original observation times.
%       Values at nonfinite times are NaN.
%       Size: same as x.
%       Unit: same as x.
%   polyCov - Covariance matrix of the polynomial outputs for each series.
%       In "coefficients" mode, this is the coefficient covariance C.
%       In "average-derivatives" mode, this is A*C*A.', where A converts
%       coefficients to average derivatives over AverageRange.
%       The diagonal gives the squared standard errors in polyStd.
%       Size: (p + 1, p + 1, nSeries).
%       Unit: product of the units of the corresponding entries in poly.
%   step, stepStd - Signed amplitudes of permanent steps and their standard errors.
%       Size: (nSteps, nSeries).
%       Unit: same as x.
%   relax, relaxStd - Signed asymptotic amplitudes of the relaxations and their standard errors.
%       Size: (nRelaxs, nSeries).
%       Unit: same as x.
%   eventCov - Covariance matrix of the event amplitudes for each series.
%       Both axes list steps first, then relaxations, each in input order.
%       Size: (nSteps + nRelaxs, nSteps + nRelaxs, nSeries).
%       Unit: squared units of x.
%
% Notes
%   For datetime inputs, the polynomial origin is midnight on 1 January
%   of the year containing the first non-NaT timestamp in its time zone.
%   The harmonic origin is 1 January 2000 at 00:00 (UTC).
%   For duration inputs, both origins are zero.
%   FitRange and AverageRange do not change either origin.
%   For a period P and elapsed time u from the harmonic origin, a
%   harmonic with amplitude A and lag L is A*cos(2*pi*(u-L)/P) for
%   datetime inputs (u, L and P in days) and A*cos(2*pi*u/P-L) for
%   duration inputs (u and P in the same unit, L in radians).
%
%   Each relaxation is zero through its start time. At elapsed time u
%   after the start, its amplitude is multiplied by 1 - exp(-u/tau),
%   where tau is the prescribed timescale.
%
%   Each fit excludes invalid times and nonfinite observations.
%   Each series must retain more valid observations than fitted parameters.
%   The design matrix must have full column rank after data selection.
%   Weighted fits use weights of 1./sigma.^2. The coefficient covariance
%   is scaled by the residual variance using the residual degrees of
%   freedom. Weighted fits use the weighted residual variance, so sigma
%   specifies relative weights. The fit assumes no temporal correlation
%   in the residuals.
%
% See also
%   ulmo.seismic.evaluateFitFunctions
%
% Created by
%   2025/06/03, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

function [poly, harmon, xFit, polyStd, harmonStd, polyCov, ...
    step, stepStd, relax, relaxStd, eventCov] = fittimeseries( ...
    t, x, sigma, p, periods, options)

arguments (Input)
    t (:, 1) {mustBeA(t, {'datetime', 'duration'}), mustBeNonempty}
    x (:, :) {mustBeNumeric, mustBeReal, mustBeNonempty}
    sigma (:, :) {mustBeNumeric, mustBeReal} = []
    p (1, 1) double {mustBeInteger, mustBeNonnegative} = 2
    periods (1, :) = days(zeros(1, 0))
    options.StepTimes {mustBeCompatibleStepTimes(options.StepTimes, t)} = []
    options.RelaxationTimes (1, :) {mustBeRelaxationTimes(options.RelaxationTimes, t)} = []
    options.RelaxationTimescales (1, :) = []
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

mustBeRelaxationTimescales(options.RelaxationTimescales, options.RelaxationTimes);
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
origTime = t;
isDatetime = isdatetime(t);

if isDatetime
    firstValid = find(~isnat(t), 1);

    assert(~isempty(firstValid), 'ULMO:fittimeseries:InvalidTime', ...
        'At least one valid time is required.');

    tOrigin = dateshift(t(firstValid), 'start', 'year');
    t = t - tOrigin;
    fitRange = fitRange - tOrigin;
    averageRange = averageRange - tOrigin;
end

t = years(t);
fitRange = years(fitRange);
averageRange = years(averageRange);

if ~isempty(periods)
    assert(isduration(periods) && all(isfinite(periods) & periods > days(0)), ...
        'ULMO:fittimeseries:InvalidPeriods', 'Periods must be finite, positive durations.');
    if isDatetime
        harmonOrigin = datetime(2000, 1, 1);
        if ~isempty(origTime.TimeZone)
            harmonOrigin.TimeZone = 'UTC';
        end
        tHarmon = origTime - harmonOrigin;
    else
        tHarmon = origTime;
    end
end

polyTransform = [];
if options.PolynomialFormat == "average-derivatives"
    assert(all(isfinite(averageRange)) && averageRange(2) > averageRange(1), ...
        'ULMO:fittimeseries:InvalidAverageRange', ...
        'AverageRange must have finite endpoints and positive length.');
    polyTransform = averagederivativematrix(p, averageRange);
end

%% Shared design for fitting and reconstruction
nSteps = numel(options.StepTimes);
nRelaxs = numel(options.RelaxationTimes);
nEvents = nSteps + nRelaxs;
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
    % Remove whole cycles before division to avoid precision issues
    period = periods(iPeriod);
    halfCycles = 2 * rem(tHarmon, period) / period;
    design(:, harmonIdxs(2 * iPeriod + (-1:0))) = [cospi(halfCycles), sinpi(halfCycles)];
end

if nEvents > 0
    [design(:, stepIdxs), design(:, relaxIdxs)] = ulmo.seismic.evaluateFitFunctions( ...
        origTime, StepTimes = options.StepTimes, RelaxationTimes = options.RelaxationTimes, ...
        RelaxationTimescales = options.RelaxationTimescales, TimeBounds = options.TimeBounds);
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
relax = nan(nRelaxs, nSeries);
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
            phaseScale = days(periods(iPeriod)) / (2 * pi);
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
if isempty(value), return; end
assert(isa(value, class(t)) && isvector(value), 'ULMO:fittimeseries:InvalidStepTimes', ...
    'StepTimes must be a vector of the same time type as t, or empty.');
assert(all(isfinite(value), 'all') && numel(unique(value)) == numel(value), ...
    'ULMO:fittimeseries:InvalidStepTimes', 'StepTimes must contain finite, distinct event times.');
end

function mustBeRelaxationTimes(onsets, t)
if isempty(onsets), return; end

assert(isa(onsets, class(t)) && isvector(onsets) && all(isfinite(onsets)), ...
    'ULMO:fittimeseries:InvalidRelaxationTimes', ...
    'RelaxationTimes must be a vector of finite onsets of the same time type as t.');
end

function mustBeRelaxationTimescales(scales, onsets)
if isempty(onsets) && isempty(scales), return; end

assert(isduration(scales) && isvector(scales) && ~isempty(onsets) && ...
    (isscalar(scales) || numel(scales) == numel(onsets)) && ...
    all(isfinite(scales) & scales > seconds(0)), ...
    'ULMO:fittimeseries:InvalidRelaxationTimescales', ...
    'Supply one shared finite positive duration or one per relaxation onset.');

if numel(unique(onsets)) == numel(onsets), return; end

assert(~isscalar(scales) && height(unique(table(onsets(:), scales(:)))) == numel(onsets), ...
    'ULMO:fittimeseries:DuplicateRelaxation', ...
    'Each relaxation onset and timescale pair must be distinct.');
end

function mustBeCompatibleRange(value, t)
assert(isa(value, class(t)) && ~any(ismissing(value)), ...
    'ULMO:fittimeseries:InvalidRange', ...
    'Ranges must contain nonmissing endpoints of the same time type as t.');
assert(value(1) <= value(2), 'ULMO:fittimeseries:InvalidRange', ...
    'Range endpoints must be in ascending order.');
end

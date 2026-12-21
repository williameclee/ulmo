%% FITTIMESERIES - Fits polynomial, periodic, jump and relaxation terms to time series sharing a time axis.
% Each series is fitted independently by ordinary or weighted least squares.
% All terms in a series are fitted jointly. Jumps and exponential
% relaxations can have independent or shared onsets.
% The polynomial can be returned as coefficients or interval-average
% derivatives, with associated standard errors.
%
% Syntax
%   polys = fittimeseries(t, x)
%   [polys, harmons, xFit] = fittimeseries(t, x, sigma, p, periods)
%   [polys, harmons, xFit, polySigmas, harmonSigmas] = fittimeseries(__)
%   [polys, harmons, xFit, polySigmas, harmonSigmas, polyCovs] = fittimeseries(__)
%   [polys, harmons, xFit, polySigmas, harmonSigmas, polyCovs, ...
%       jumps, jumpSigmas] = fittimeseries(__, JumpTimes=eventTimes)
%   [polys, harmons, xFit, polySigmas, harmonSigmas, polyCovs, ...
%       jumps, jumpSigmas, relaxations, relaxationSigmas, eventCov] = ...
%       fittimeseries(__, JumpTimes=eventTimes, RelaxationTimes=onsets, ...
%       RelaxationTimeScales=tau, TimeBounds=bounds)
%   [__] = fittimeseries(__, "Name", Value)
%
% Input arguments
%   t - Observation times.
%   x - Observations.
%       Nonfinite observations are excluded from fitting separately for each series.
%       Dimension: (nSeries, nTime)
%   sigma (optional) - Observation standard deviations used for weighting.
%       A vector is shared by all series; a matrix supplies individual
%       uncertainties.
%       The weights are 1./sigma.^2.
%       The default value is [], for ordinary least squares.
%       Unit: same as x
%       Dimension: (nSeries, nTime) | (nSeries, 1)
%   p (optional) - Polynomial degree.
%       Default degree: 2.
%   periods (optional) - Periods of the fitted harmonics.
%       Default periods: none.
%   JumpTimes (name-value) - Times of prescribed permanent jumps.
%       Default jump times: none.
%   RelaxationTimes (name-value) - Onsets of exponential relaxations.
%       Each term is zero through its onset and grows as
%       1 - exp(-(t - onset)/tau) afterwards.
%       Default relaxations: none.
%   RelaxationTimeScales (name-value) - Prescribed relaxation timescales.
%       Supply 1 timescale for all onsets or 1 per onset in RelaxationTimes order.
%       Unit: units of t for numeric t.
%       Default relaxations: none.
%   TimeBounds (name-value) - Start and exclusive end of each observation epoch.
%       When provided, both fitting and reconstruction use epoch means for
%       jumps and relaxations.
%       Default bounds: none.
%       Dimension: (nTimes, 2)
%   PeriodicFormat (name-value) - Representation of the harmonic outputs.
%       - "cos-sin": cosine and sine coefficients (default).
%       - "sin-cos": sine and cosine coefficients.
%       - "amp-phase": amplitude and phase lag, using A*cos(omega*t-phi).
%   PolynomialFormat (name-value) - Representation of the polynomial outputs.
%       - "coefficients": coefficients in ascending power order (default).
%       - "average-derivatives": interval averages of derivatives of orders
%           0 through p over AverageRange. Order 0 is the mean level,
%           order 1 the mean trend, and order 2 the mean acceleration.
%   Reconstruction (name-value) - Components included in xFit.
%       - "includeharmonics": all fitted terms (default).
%       - "omitharmonics": polynomial, jump and relaxation terms.
%       - "onlyharmonics": periodic terms only; zero at valid times when
%           periods is empty, and NaN at nonfinite times.
%       All components are still included in the fit regardless of which
%       components are reconstructed in xFit.
%   FitRange (name-value) - Inclusive time interval selecting observations for fitting.
%       The default interval is [min(t), max(t)], omitting missing times.
%       Data type: NUMERIC | DATETIME | DURATION (matching t)
%       Dimension: [1 x 2]
%   AverageRange (name-value) - Interval used for average-derivative outputs.
%       In "average-derivatives" mode, endpoints must be finite and the
%       interval must have positive length.
%       The default interval is FitRange, independently of missing
%       observations in x or sigma or shorter input-time coverage.
%       The interval may extend beyond FitRange, implying extrapolation.
%       This option has no effect in "coefficients" mode.
%       Data type: NUMERIC | DATETIME | DURATION (matching t)
%       Dimension: [1 x 2]
%
% Output arguments
%   polys - Polynomial coefficients or average derivatives.
%       Row k+1 corresponds to power/derivative order k, for k = 0:p.
%       In "average-derivatives" mode, each entry is the integral of the
%       kth derivative of the fitted polynomial divided by interval length.
%       For q(t) = b0+b1*t+b2*t^2 over [a,b], the average trend is
%       b1+b2*(a+b), and the average acceleration is 2*b2.
%       Unit: units of x / (time unit)^k; the time unit is years for
%           datetime/duration input and the units of t for numeric input
%       Dimension: [p+1 x M]
%   harmons - Harmonic coefficients or amplitude/phase pairs.
%       Each row corresponds to a supplied period, in the input order.
%       The two columns follow PeriodicFormat. For datetime input,
%       amplitude/phase output expresses the phase lag in days; otherwise
%       it is in radians. Phase is referenced to the converted time origin.
%       At exactly zero amplitude, phase is NaN.
%       Unit: same as x for coefficients/amplitudes; days or radians for phase
%       Data type: DOUBLE
%       Dimension: [K x 2 x M] (or [K x 2] for one series)
%           K = numel(periods); empty when periods is empty
%   xFit - Reconstructed values at the original input times.
%       Reconstruction uses raw fitted coefficients regardless of
%       PolynomialFormat.
%       Unit: same as x
%       Data type: DOUBLE
%       Dimension: same as x, including its original orientation and order
%   polySigmas - Standard errors of polys.
%       Average-derivative errors propagate the full fitted polynomial
%       coefficient covariance, including off-diagonal terms.
%       The units and dimensions are the same as polys.
%       Data type: DOUBLE
%   harmonSigmas - Standard errors of harmons.
%       Amplitude/phase errors use first-order covariance propagation.
%       At exactly zero amplitude, both transformed errors are NaN.
%       The units and dimensions are the same as harmons.
%       Data type: DOUBLE
%   polyCovs - Polynomial coefficient covariance matrix.
%       In ascending coefficient order.
%       Dimension: [p+1 x p+1 x M]; scaled by residual variance like polySigmas.
%   jumps - Signed permanent step amplitudes.
%       Rows follow JumpTimes order; columns follow the input series order,
%       independently of x orientation. With no jumps, has zero event rows.
%       Unit: same as x
%       Dimension: [E x M]
%   jumpSigmas - Standard errors of jumps from the joint coefficient covariance.
%       The units and dimensions are the same as jumps.
%   relaxations - Signed asymptotic amplitudes of the relaxation terms.
%       Rows follow RelaxationTimes order. Columns follow the input series
%       order regardless of x orientation. With no relaxations, R is zero.
%       Unit: same as x
%       Dimension: [R x M]
%   relaxationSigmas - Standard errors of relaxations for the prescribed timescales.
%       The units and dimensions are the same as relaxations.
%   eventCov - Covariance of the event amplitudes scaled by residual variance.
%       Both axes list jumps first, then relaxations, each in input order.
%       With no event terms, the first two dimensions are zero.
%       Unit: squared units of x
%       Dimension: [(E+R) x (E+R) x M]
%
% Notes
%   N is the number of input times, M the number of series, K the number
%   of harmonic periods, E the number of jumps and R the number of
%   relaxations. Invalid times and nonfinite observations are excluded
%   from each fit. Each series must retain more than p+1+2*K+E+R
%   observations. With event terms, the selected design must have full
%   column rank for each series.
%   Coefficient covariance is scaled by residual variance, using the
%   residual degrees of freedom. Weighted fits use weighted residual
%   variance, so supplied sigma values act as relative uncertainty weights.
%   Reported uncertainties are standard errors, not confidence intervals;
%   the fit does not model temporal correlation in residuals.
%   FitRange and AverageRange serve separate purposes: a full-record fit
%   can report an average derivative over a shorter interval, while a
%   restricted fit can report over its own or a different averaging interval.
%
% See also
%   ulmo.time.evaluateEventWeights
%
% Author
%   2025/06/03, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified by
%   2026/11/12, En-Chi Lee (williameclee@arizona.edu)

function [polys, harmons, xFit, polySigmas, harmonSigmas, polyCovs, ...
    jumps, jumpSigmas, relaxations, relaxationSigmas, eventCov] = fittimeseries( ...
    t, x, sigma, p, periods, options)

    arguments (Input)
        t (:, 1) {mustBeA(t, {'numeric', 'datetime', 'duration'}), mustBeNonempty}
        x (:, :) {mustBeNumeric, mustBeReal, mustBeNonempty}
        sigma {mustBeNumeric, mustBeReal, mustBeMatrix} = []
        p (1, 1) double {mustBeInteger, mustBeNonnegative} = 2
        periods (1, :) {mustBeA(periods, {'numeric', 'duration'})} = []
        options.JumpTimes {mustBeCompatibleJumpTimes(options.JumpTimes, t)} = []
        options.RelaxationTimes (1, :) {mustBeRelaxationTimes(options.RelaxationTimes, t)} = []
        options.RelaxationTimeScales (1, :) = []
        options.TimeBounds {mustBeTimeBounds(options.TimeBounds, t)} = []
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
        polys (:, :) {mustBeNumeric}
        harmons {mustBeNumeric}
        xFit (:, :) {mustBeNumeric}
        polySigmas (:, :) {mustBeNumeric}
        harmonSigmas {mustBeNumeric}
        polyCovs {mustBeNumeric}
        jumps (:, :) {mustBeNumeric}
        jumpSigmas (:, :) {mustBeNumeric}
        relaxations (:, :) {mustBeNumeric}
        relaxationSigmas (:, :) {mustBeNumeric}
        eventCov {mustBeNumeric}
    end

    %% Input sanitisation
    if ~isfield(options, 'AverageRange')
        options.AverageRange = options.FitRange;
    end

    validateRelaxationTimeScales(options.RelaxationTimeScales, options.RelaxationTimes, t);
    nTime = numel(t);
    [x, isTrans] = normalisedata(double(x), nTime, 'x');
    nSeries = size(x, 2);

    if ~isempty(sigma)
        sigma = normalisedata(double(sigma), nTime, 'sigma');

        if size(sigma, 2) == 1
            sigma = repmat(sigma, 1, nSeries);
        elseif size(sigma, 2) ~= nSeries
            error('ULMO:fittimeseries:SizeMismatch', ...
                'sigma must have the same size as x.');
        end

        if any(isinf(sigma) | sigma <= 0, 'all')
            error('ULMO:fittimeseries:InvalidSigma', ...
                'Nonmissing sigma values must be finite and positive.');
        end

    end

    fitRange = options.FitRange(:);
    avgRange = options.AverageRange(:);
    eventTime = t;
    isTime = isdatetime(t);

    if isTime
        firstValid = find(~isnat(t), 1);

        if isempty(firstValid)
            error('fittimeseries:InvalidTime', 'At least one valid time is required.');
        end

        tRef = dateshift(t(firstValid), 'start', 'year');
        t = years(t - tRef);
        fitRange = years(fitRange - tRef);
        avgRange = years(avgRange - tRef);
    elseif isduration(t)
        t = years(t);
        fitRange = years(fitRange);
        avgRange = years(avgRange);
    else
        if ~isreal(t)
            error('fittimeseries:InvalidTime', 'Times must be real.');
        end

        t = double(t);
        fitRange = double(fitRange);
        avgRange = double(avgRange);
    end

    if isduration(periods)
        periods = years(periods);
    end
    periods = double(periods);
    if ~isreal(periods) || any(~isfinite(periods) | periods <= 0)
        error('fittimeseries:InvalidPeriods', 'Periods must be finite, real, and positive.');
    end

    polyTrans = [];

    if options.PolynomialFormat == "average-derivatives"

        if any(~isfinite(avgRange)) || avgRange(2) <= avgRange(1)
            error('ULMO:fittimeseries:InvalidAverageRange', ...
                'AverageRange must have finite endpoints and positive length.');
        end

        polyTrans = averagederivativematrix(p, avgRange);
    end

    %% Shared design for fitting and reconstruction
    nJumps = numel(options.JumpTimes);
    nRelaxations = numel(options.RelaxationTimes);
    nEvents = nJumps + nRelaxations;
    polyIdxs = 1:p + 1;
    harmonIndxs = p + 1 + (1:2 * numel(periods));
    eventIndxs = p + 1 + numel(harmonIndxs) + (1:nEvents);
    jumpIndxs = eventIndxs(1:nJumps);
    relaxationIndxs = eventIndxs(nJumps + 1:end);
    nParams = p + 1 + numel(harmonIndxs) + nEvents;

    design = zeros(nTime, nParams);
    design(:, polyIdxs) = t .^ (0:p);
    for iPeriod = 1:numel(periods)
        phase = 2 * pi * t / periods(iPeriod);
        design(:, harmonIndxs(2 * iPeriod + (-1:0))) = [cos(phase), sin(phase)];
    end

    if nEvents > 0
        [design(:, jumpIndxs), design(:, relaxationIndxs)] = eventWeights(eventTime, options);
    end

    switch options.Reconstruction
        case "includeharmonics"
            reconIdxs = 1:nParams;
        case "omitharmonics"
            reconIdxs = [polyIdxs, eventIndxs];
        case "onlyharmonics"
            reconIdxs = harmonIndxs;
    end

    polys = nan(p + 1, nSeries);
    polySigmas = nan(p + 1, nSeries);
    polyCovs = nan(p + 1, p + 1, nSeries);

    harmons = nan(numel(periods), 2, nSeries);
    harmonSigmas = harmons;
    jumps = nan(nJumps, nSeries);
    jumpSigmas = jumps;
    relaxations = nan(nRelaxations, nSeries);
    relaxationSigmas = relaxations;
    eventCov = nan(nEvents, nEvents, nSeries);
    xFit = nan(size(x));

    %% Fitting
    inRange = isfinite(t) & t >= fitRange(1) & t <= fitRange(2);
    for iSeries = 1:nSeries
        isValid = inRange & isfinite(x(:, iSeries));
        sigma_tofit = [];

        if ~isempty(sigma)
            isValid = isValid & isfinite(sigma(:, iSeries));
            sigma_tofit = sigma(isValid, iSeries);
        end

        if nnz(isValid) <= nParams
            error('ULMO:fittimeseries:InsufficientData', ...
                'Series %d needs more than %d valid observations but has %d.', ...
                iSeries, nParams, nnz(isValid));
        end

        [coeffs, covMtx] = fitOneSeries(design(isValid, :), x(isValid, iSeries), ...
            sigma_tofit, nEvents > 0, iSeries);
        coeffSigmas = sqrt(diag(covMtx));
        xFit(:, iSeries) = design(:, reconIdxs) * coeffs(reconIdxs);

        polys(:, iSeries) = coeffs(polyIdxs);
        polyCov = covMtx(polyIdxs, polyIdxs);
        if ~isempty(polyTrans)
            polys(:, iSeries) = polyTrans * polys(:, iSeries);
            polyCov = polyTrans * polyCov * polyTrans.';
            polyCov = (polyCov + polyCov.') / 2;
        end
        polyCovs(:, :, iSeries) = polyCov;
        polySigmas(:, iSeries) = sqrt(max(diag(polyCov), 0));

        [harmons(:, :, iSeries), harmonSigmas(:, :, iSeries)] = formatHarmonics( ...
            coeffs, coeffSigmas, covMtx, harmonIndxs, periods, options.PeriodicFormat, isTime);

        jumps(:, iSeries) = coeffs(jumpIndxs);
        jumpSigmas(:, iSeries) = coeffSigmas(jumpIndxs);
        relaxations(:, iSeries) = coeffs(relaxationIndxs);
        relaxationSigmas(:, iSeries) = coeffSigmas(relaxationIndxs);
        eventCov(:, :, iSeries) = covMtx(eventIndxs, eventIndxs);
    end

    xFit(~isfinite(t), :) = NaN;

    if isTrans
        xFit = xFit.';
    end

end

%% Subfunctions
function [data, transposed] = normalisedata(data, nTimes, name)
    transposed = false;

    if size(data, 1) == nTimes
        return
    elseif size(data, 2) == nTimes
        data = data.';
        transposed = true;
    else
        error('ULMO:fittimeseries:SizeMismatch', ...
            '%s must have a dimension matching the shared time axis (%d).', name, nTimes);
    end

end

function [step, relaxation] = eventWeights(t, options)
    jumps = options.JumpTimes;
    onsets = options.RelaxationTimes;
    scales = options.RelaxationTimeScales;
    bounds = options.TimeBounds;

    % Numeric axes have arbitrary units. Represent one unit as one second
    % throughout so the evaluator preserves elapsed time divided by timescale.
    if isnumeric(t)
        t = seconds(double(t));
        if ~isempty(jumps)
            jumps = seconds(double(jumps));
        end
        if ~isempty(onsets)
            onsets = seconds(double(onsets));
            scales = seconds(double(scales));
        end
        if ~isempty(bounds)
            bounds = seconds(double(bounds));
        end
    end

    [step, relaxation] = ulmo.time.evaluateEventWeights(t, JumpTimes = jumps, ...
        RelaxationTimes = onsets, RelaxationTimeScales = scales, TimeBounds = bounds);
end

function [coeffs, covMtx] = fitOneSeries(X, x, sigma, hasEvents, iSeries)
    if ~isempty(sigma)
        X = X ./ sigma;
        x = x ./ sigma;
    end

    % Check identifiability after selection and weighting. Scale the columns
    % so that the units of the polynomial do not dominate the rank test.
    columnScales = max(abs(X), [], 1);
    columnScales(columnScales == 0) = 1;
    X = X ./ columnScales;
    [nObs, nParams] = size(X);
    if hasEvents && rank(X) < nParams
        error('ULMO:fittimeseries:RankDeficient', ...
            'Series %d has linearly dependent model columns after data selection.', iSeries);
    end

    % Use the same factorisation for the fit and its residual-scaled covariance.
    [Q, R] = qr(X, "econ");
    scaledCoeffs = R \ (Q.' * x);
    residual = x - X * scaledCoeffs;
    residualVariance = sum(residual .^ 2) / (nObs - nParams);
    coeffs = scaledCoeffs ./ columnScales.';
    inverseR = (R \ eye(nParams)) ./ columnScales.';
    covMtx = residualVariance * (inverseR * inverseR.');
end

function [harmons, harmonSigmas] = formatHarmonics(coeffs, coeffSigmas, covMtx, ...
        harmonIndxs, periods, harmonFmt, isTime)
    harmons = coeffs(harmonIndxs);
    harmonSigmas = coeffSigmas(harmonIndxs);

    harmons = reshape(harmons, [2, numel(periods)])';
    harmonSigmas = reshape(harmonSigmas, [2, numel(periods)])';

    %% Post-processing coefficients
    if strcmpi(harmonFmt, "sin-cos")
        harmons = harmons(:, [2, 1]);
        harmonSigmas = harmonSigmas(:, [2, 1]);
    elseif strcmp(harmonFmt, "amp-phase")
        nPeriods = numel(periods);
        harmons = nan(nPeriods, 2);
        harmonSigmas = nan(nPeriods, 2);

        for iPeriod = 1:nPeriods
            % Indices in the original coefficient vector and full covariance.
            idx = harmonIndxs(2 * (iPeriod - 1) + [1, 2]);
            c = coeffs(idx(1));
            s = coeffs(idx(2));
            Ccs = covMtx(idx, idx);

            A = hypot(c, s);
            harmons(iPeriod, 1) = A;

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
            if isTime
                phaseScale = days(years(periods(iPeriod))) / (2 * pi);
                phi = phi * phaseScale;

                D = diag([1, phaseScale]);
                Cap = D * Cap * D.';
            end

            harmons(iPeriod, :) = [A, phi];

            % Clamp tiny negative variances caused by roundoff.
            harmonSigmas(iPeriod, :) = sqrt(max(diag(Cap), 0)).';
        end

    end

end

function mustBeCompatibleJumpTimes(value, t)
    validType = isnumeric(value) || isdatetime(value) || isduration(value);
    sameType = (isnumeric(t) && isnumeric(value)) ...
        || (isdatetime(t) && isdatetime(value)) ...
        || (isduration(t) && isduration(value));

    if ~validType || (~isempty(value) && (~sameType || ~isvector(value))) ...
            || (isnumeric(value) && ~isreal(value))
        error('ULMO:fittimeseries:InvalidJumpTimes', ...
            'JumpTimes must be a real vector of the same time type as t, or empty.');
    end

    if any(~isfinite(value(:))) || numel(unique(value)) ~= numel(value)
        error('ULMO:fittimeseries:InvalidJumpTimes', ...
            'JumpTimes must contain finite, distinct event times.');
    end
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

if ~matchesTimeType(onsets, t) || ~isvector(onsets) || any(~isfinite(onsets))
    error('ULMO:fittimeseries:InvalidRelaxationTimes', ...
        'RelaxationTimes must be a vector of finite onsets of the same time type as t.');
end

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

function mustBeTimeBounds(bounds, t)
    if isempty(bounds) && (isnumeric(bounds) || isdatetime(bounds) || isduration(bounds))
        return
    end

    if ~matchesTimeType(bounds, t) || ~isequal(size(bounds), [numel(t), 2])
        error('ULMO:fittimeseries:InvalidTimeBounds', ...
            'Supply one pair of epoch bounds per observation using the same time type as t.');
    end

    if isnumeric(bounds)
        width = diff(double(bounds), 1, 2);
    else
        width = seconds(bounds(:, 2) - bounds(:, 1));
    end

    if any(~isfinite(width) | width <= 0)
        error('ULMO:fittimeseries:InvalidTimeBounds', ...
            'Epochs must have finite, positive widths.');
    end
end

% Make sure the input time range is valid
function mustBeCompatibleRange(value, t)
    sameType = (isnumeric(t) && isnumeric(value)) ...
        || (isdatetime(t) && isdatetime(value)) ...
        || (isduration(t) && isduration(value));

    if ~sameType || (isnumeric(value) && ~isreal(value)) || any(ismissing(value), 'all')
        error('ULMO:fittimeseries:InvalidRange', ...
            'Ranges must contain real, nonmissing endpoints of the same time type as t.');
    end

    if value(1) > value(2)
        error('ULMO:fittimeseries:InvalidRange', ...
            'Range endpoints must be in ascending order.');
    end
end

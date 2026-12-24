%% SLEPT2SEISMIC - Fits co-seismic steps and optional post-seismic relaxation in a supplied Slepian basis.
% Fits all events jointly with a polynomial and periodic background in each
% mode. Output rows follow the input event order.
%
% Syntax
%   [step, stepStd] = ulmo.seismic.slept2seismic(slept, time, eventTime)
%   [step, stepStd] = ulmo.seismic.slept2seismic(slept, time, eventTime, stdSlept)
%   [step, stepStd, relax, relaxStd, stepRelaxCov] = ulmo.seismic.slept2seismic( ...
%       __, RelaxationTimeScales = tau, TimeBounds = timeBound)
%
% Input arguments
%   slept - Slepian coefficients for J retained modes.
%       Size: (nTime, J).
%   time - Observation times.
%       Size: (nTime, 1) or (1, nTime).
%   eventTime - Onsets of the steps and any associated relaxations.
%       Size: (nEvents, 1) or (1, nEvents).
%   stdSlept (optional) - Observation standard deviations for relative weighting.
%       Supply one column shared by all modes or one column per mode.
%       Size: [], (nTime, 1) or (nTime, J).
%       Unit: same as slept.
%       Default value: [] for ordinary least squares.
%   PolynomialDegree (name-value) - Degree of the background polynomial.
%       Default degree: 2.
%   Periods (name-value) - Harmonic periods of the background signal.
%       Use [] to omit harmonics.
%       Default periods: years([1, 0.5]), annual and semiannual.
%   FitRange (name-value) - Inclusive interval selecting observations to fit.
%       Size: (1, 2).
%       Default interval: earliest to latest nonmissing observation time.
%   RelaxationTimeScales (name-value) - Prescribed relaxation timescales.
%       Supply one positive finite duration for all events or one per event.
%       Default value: [] to fit steps only.
%   TimeBounds (name-value) - Start and exclusive end of each observation epoch.
%       Use epoch means for the event functions and time for the background.
%       Size: (nTime, 2).
%       Default value: [] for point samples.
%
% Output arguments
%   step - Signed step amplitudes for each event and mode.
%       Size: (nEvents, J).
%       Unit: same as slept.
%   stepStd - Standard errors of the step amplitudes from the joint fit.
%       Size: (nEvents, J).
%       Unit: same as slept.
%   relax - Signed asymptotic relaxation amplitudes for each event and mode.
%       Size: (nEvents, J).
%       Unit: same as slept.
%   relaxStd - Standard errors of the relaxation amplitudes.
%       Size: (nEvents, J).
%       Unit: same as slept.
%   stepRelaxCov - Covariance between the step and relaxation amplitudes
%       for the same event and mode.
%       Size: (nEvents, J).
%       Unit: squared units of slept.
%
% Notes
%   Uncertainties are conditional on the prescribed timescales.
%   For step-only fits, relax, relaxStd and stepRelaxCov are fixed at zero.
%
% See also
%   fittimeseries, ulmo.seismic.evaluateFitFunctions
%
% Created by
%   2026/11/12, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/24, En-Chi Lee (williameclee@gmail.com)

function [step, stepStd, relax, relaxStd, stepRelaxCov] = slept2seismic( ...
    slept, time, eventTime, stdSlept, options)

arguments (Input)
    slept (:, :) {mustBeNumeric, mustBeReal, mustBeNonempty}
    time (:, 1) {mustBeA(time, {'numeric', 'datetime'}), mustBeNonempty}
    eventTime (1, :) {mustBeA(eventTime, {'numeric', 'datetime'}), mustBeNonempty}
    stdSlept (:, :) {mustBeNumeric, mustBeReal} = []
    options.PolynomialDegree (1, 1) double {mustBeInteger, mustBeNonnegative, mustBeFinite} = 2
    options.Periods (1, :) {mustBeA(options.Periods, {'numeric', 'duration'})} = years([1, 0.5])
    options.FitRange (1, 2) {mustBeTimeRange} = ...
        [min(time, [], 'omitmissing'), max(time, [], 'omitmissing')]
    options.RelaxationTimeScales (1, :) = []
    options.TimeBounds {mustBeA(options.TimeBounds, {'numeric', 'datetime'})} = []
end

assert(size(slept, 1) == numel(time), 'ULMO:slept2seismic:SizeMismatch', ...
    'slept must have one row per observation time.');
assert(isempty(stdSlept) || isequal(size(stdSlept), size(time)) || isequal(size(stdSlept), size(slept)), ...
    'ULMO:slept2seismic:SizeMismatch', ...
    'stdSlept must be empty, a column shared by all modes, or the same size as slept.');

time = convertTime(time);
eventTime = convertTime(eventTime);
fitRange = convertTime(options.FitRange);
timeBound = convertTime(options.TimeBounds);

relaxTime = [];
if ~isempty(options.RelaxationTimeScales)
    relaxTime = eventTime;
end

[~, ~, ~, ~, ~, ~, step, stepStd, relax, relaxStd, eventCov] = fittimeseries( ...
    time, slept, stdSlept, options.PolynomialDegree, options.Periods, ...
    StepTimes = eventTime, RelaxationTimes = relaxTime, ...
    RelaxationTimeScales = options.RelaxationTimeScales, ...
    TimeBounds = timeBound, FitRange = fitRange);

stepRelaxCov = zeros(size(step));
if isempty(relaxTime)
    relax = zeros(size(step));
    relaxStd = zeros(size(step));
    return
end

% Both covariance axes list all steps followed by all relaxations.
nEvents = numel(eventTime);
for iMode = 1:size(step, 2)
    stepRelaxCov(:, iMode) = diag(eventCov(:, :, iMode), nEvents);
end
end

function time = convertTime(time)
if isnumeric(time)
    mustBeReal(time);
    time = datetime(double(time), 'ConvertFrom', 'datenum');
end
end

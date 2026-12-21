%% EVALUATEEVENTWEIGHTS - Evaluates unit steps and exponential relaxation at samples or over epochs.
% Each step changes from zero to one at its onset. Each relaxation is zero
% up to its onset and then grows as 1 - exp(-elapsedTime / timeScale).
%
% Syntax
%   [step, relaxation] = ulmo.time.evaluateEventWeights(time, JumpTimes = jumps, ...
%       RelaxationTimes = onsets, RelaxationTimeScales = tau)
%   [step, relaxation] = ulmo.time.evaluateEventWeights(__, TimeBounds = bounds)
%
% Input arguments
%   time - Observation timestamps as a numeric, datetime or duration vector.
%       Size: (nTime, 1) or (1, nTime).
%   JumpTimes (name-value) - Step onsets of the same time type as time.
%       Size: vector of nJumps entries.
%       Default value: [].
%   RelaxationTimes (name-value) - Relaxation onsets independent of JumpTimes.
%       Use the same time type as time.
%       Size: vector of nRelaxations entries.
%       Default value: [].
%   RelaxationTimeScales (name-value) - Positive finite timescales.
%       Supply one shared value or one per relaxation onset.
%       Unit: same as time for numeric input, otherwise supply durations.
%       Default value: [] for no relaxation.
%   TimeBounds (name-value) - Start and exclusive end of each epoch.
%       Use the same time type as time. Each row gives the full interval
%       over which to average the weights for the corresponding timestamp.
%       Size: (nTime, 2).
%       Default value: [] for point samples.
%
% Output arguments
%   step - Dimensionless weights in JumpTimes order.
%       Size: (nTime, nJumps).
%   relaxation - Dimensionless weights in RelaxationTimes order.
%       Size: (nTime, nRelaxations).
%
% See also
%   ulmo.time.averageTemporal, ulmo.time.buildEpochBounds

function [step, relaxation] = evaluateEventWeights(time, options)

arguments (Input)
    time {mustBeA(time, {'numeric', 'datetime', 'duration'}), mustBeVector}
    options.JumpTimes {mustBeOnsets(options.JumpTimes, time)} = []
    options.RelaxationTimes {mustBeOnsets(options.RelaxationTimes, time)} = []
    options.RelaxationTimeScales {mustBeA(options.RelaxationTimeScales, {'numeric', 'duration'})} = []
    options.TimeBounds {mustMatchTimeType(options.TimeBounds, time)} = []
end

arguments (Output)
    step (:, :) double
    relaxation (:, :) double
end

if isnumeric(time)
    mustBeReal(time);
end
time = time(:);
jumps = options.JumpTimes(:).';
onsets = options.RelaxationTimes(:).';
tau = normaliseTimeScales(options.RelaxationTimeScales, time, numel(onsets));
bounds = options.TimeBounds;

if isempty(bounds)
    step = double(elapsed(time, jumps) >= 0);
    relaxation = -expm1(-max(elapsed(time, onsets), 0) ./ tau);
    step(~isfinite(time), :) = NaN;
    relaxation(~isfinite(time), :) = NaN;
    return
end

if ~isequal(size(bounds), [numel(time), 2])
    error('ULMO:evaluateEventWeights:InvalidTimeBounds', 'Supply one pair of bounds per observation.');
end
startTime = bounds(:, 1);
endTime = bounds(:, 2);
width = elapsed(endTime, startTime);
if any(~isfinite(width) | width <= 0)
    error('ULMO:evaluateEventWeights:InvalidTimeBounds', 'Epochs must have finite, positive widths.');
end

% Clip time since onset to the epoch width to avoid subtracting two long lags.
step = min(max(elapsed(endTime, jumps), 0), width) ./ width;
active = min(max(elapsed(endTime, onsets), 0), width);
startLag = max(elapsed(startTime, onsets), 0) ./ tau;

% Average over the active part, then weight by its fraction of the epoch.
relaxation = (active ./ width) .* ...
    (-expm1(-startLag) + exp(-startLag) .* meanGrowth(active ./ tau));
end

%% Subfunctions
function growth = meanGrowth(x)
% Mean of 1 - exp(-t) on [0, x]. Near zero the two terms cancel.
small = x < 1e-3;
growth = zeros(size(x));
growth(~small) = 1 + expm1(-x(~small)) ./ x(~small);
growth(small) = x(small) .* polyval([1/720, -1/120, 1/24, -1/6, 1/2], x(small));
end

function delta = elapsed(time, origin)
if isempty(origin)
    delta = zeros(numel(time), 0);
elseif isnumeric(time)
    delta = double(time) - double(origin);
else
    delta = seconds(time - origin);
end
end

function tau = normaliseTimeScales(tau, time, nOnsets)
if nOnsets == 0 && isempty(tau)
    tau = zeros(1, 0);
    return
end
if ~isvector(tau) || nOnsets == 0 || ~(isscalar(tau) || numel(tau) == nOnsets) ...
        || isnumeric(tau) ~= isnumeric(time)
    error('ULMO:evaluateEventWeights:InvalidTimeScales', ...
        'Supply one shared timescale or one per onset, numeric for numeric times and durations otherwise.');
end
if isduration(tau)
    tau = seconds(tau(:).');
else
    tau = double(tau(:).');
end
if ~isreal(tau) || any(~isfinite(tau) | tau <= 0)
    error('ULMO:evaluateEventWeights:InvalidTimeScales', 'Timescales must be real, finite and positive.');
end
end

function mustBeOnsets(value, time)
mustMatchTimeType(value, time);
if ~isempty(value) && (~isvector(value) || any(~isfinite(value)))
    error('ULMO:evaluateEventWeights:InvalidOnsets', 'Supply a vector of finite onset times.');
end
end

function mustMatchTimeType(value, time)
if isempty(value)
    return
end
if (isnumeric(time) && isnumeric(value) && isreal(value)) ...
        || (isdatetime(time) && isdatetime(value)) || (isduration(time) && isduration(value))
    return
end
error('ULMO:evaluateEventWeights:TimeTypeMismatch', ...
    'Use the same time type as the observations for onsets and epoch bounds.');
end

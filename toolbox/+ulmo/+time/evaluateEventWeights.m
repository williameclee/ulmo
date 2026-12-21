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
%   time - Observation timestamps as MATLAB serial date numbers (datenum),
%       datetime values or durations.
%       Size: (nTime, 1) or (1, nTime).
%   JumpTimes (name-value) - Step onsets.
%       Default value: [].
%   RelaxationTimes (name-value) - Relaxation onsets.
%       Use the same time type as time.
%       Default value: [].
%   RelaxationTimeScales (name-value) - Relaxation timescales.
%       Unit: years for numeric values. Durations are accepted with any time type.
%       Default value: [] for no relaxation.
%   TimeBounds (name-value) - Start and exclusive end of each epoch.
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
%
% Created by
%   2026/12/21, En-Chi Lee (williameclee@gmail.com)

function [step, relaxation] = evaluateEventWeights(time, options)

arguments (Input)
    time (:, 1) {mustBeA(time, {'numeric', 'datetime', 'duration'}), mustBeNonempty}
    options.JumpTimes (1, :) {mustBeOnsets(options.JumpTimes, time)} = []
    options.RelaxationTimes (1, :) {mustBeOnsets(options.RelaxationTimes, time)} = []
    options.RelaxationTimeScales (1, :) {mustBeA(options.RelaxationTimeScales, {'numeric', 'duration'})} = []
    options.TimeBounds {mustMatchTimeType(options.TimeBounds, time)} = []
end

arguments (Output)
    step (:, :) double
    relaxation (:, :) double
end

[time, timeBound, jumps, onsets, relaxTscale] = normaliseTimes(time, options);

% Without epoch bounds, evaluate the weights at each timestamp.
if isempty(timeBound)
    step = double(time >= jumps);
    relaxation = -expm1(-max(time - onsets, seconds(0)) ./ relaxTscale);
    step(~isfinite(time), :) = NaN;
    relaxation(~isfinite(time), :) = NaN;
    return
end

startTime = timeBound(:, 1);
endTime = timeBound(:, 2);
width = endTime - startTime;
assert(all(isfinite(width) & width > seconds(0)), ...
    'ULMO:evaluateEventWeights:InvalidTimeBounds', ...
    'Epochs must have finite, positive widths.')

% Clip time since onset to the epoch width to avoid subtracting two long lags.
step = min(max(endTime - jumps, seconds(0)), width) ./ width;
active = min(max(endTime - onsets, seconds(0)), width);
startLag = max(startTime - onsets, seconds(0)) ./ relaxTscale;

% Average over the active part, then weight by its fraction of the epoch.
relaxation = (active ./ width) .* ...
    (-expm1(-startLag) + exp(-startLag) .* meanGrowth(active ./ relaxTscale));
end

%% Subfunctions
function growth = meanGrowth(x)
% Mean of 1 - exp(-t) on [0, x]. Near zero the two terms cancel.
small = x < 1e-3;
growth = zeros(size(x));
growth(~small) = 1 + expm1(-x(~small)) ./ x(~small);
growth(small) = x(small) .* polyval([1/720, -1/120, 1/24, -1/6, 1/2], x(small));
end

function [time, timeBound, jumps, onsets, relaxTscale] = normaliseTimes(time, options)
arguments (Output)
    time duration
    timeBound duration
    jumps duration
    onsets duration
    relaxTscale duration
end

timeBound = options.TimeBounds;
assert(isempty(timeBound) || isequal(size(timeBound), [numel(time), 2]), ...
    'ULMO:evaluateEventWeights:InvalidTimeBounds', ...
    'Supply one pair of bounds per observation.')

jumps = options.JumpTimes;
onsets = options.RelaxationTimes;

if isnumeric(time)
    mustBeReal(time);
    time = datetime(time, "ConvertFrom", "datenum");
    timeBound = datetime(timeBound, "ConvertFrom", "datenum");
    jumps = datetime(jumps, "ConvertFrom", "datenum");
    onsets = datetime(onsets, "ConvertFrom", "datenum");
end

% Reference to a common starting time and conver to duration at the same time
if isempty(timeBound)
    timeBound = reshape(time([]), 0, 2);
    origin = time(find(isfinite(time), 1));

    if isempty(origin)
        origin = time(1);
    end
else
    origin = timeBound(1, 1);
end

if isempty(jumps)
    jumps = reshape(time([]), 1, 0);
end

if isempty(onsets)
    onsets = reshape(time([]), 1, 0);
end

time = time - origin;
timeBound = timeBound - origin;
jumps = jumps - origin;
onsets = onsets - origin;

% Deal with the relaxation timescales
relaxTscale = options.RelaxationTimeScales;
assert(numel(relaxTscale) == numel(onsets) || (isscalar(relaxTscale) && ~isempty(onsets)), ...
    'ULMO:evaluateEventWeights:InvalidTimeScales', ...
    'Supply one shared timescale or one per relaxation onset.')

if isnumeric(relaxTscale)
    assert(isreal(relaxTscale), 'ULMO:evaluateEventWeights:InvalidTimeScales', ...
        'Timescales must be real.')
    relaxTscale = years(double(relaxTscale));
end

assert(all(isfinite(relaxTscale) & relaxTscale > seconds(0)), ...
    'ULMO:evaluateEventWeights:InvalidTimeScales', ...
    'Timescales must be finite and positive.')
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

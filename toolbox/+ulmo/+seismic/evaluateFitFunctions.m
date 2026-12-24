%% EVALUATEFITFUNCTIONS - Evaluates unit steps and exponential relaxation at samples or over epochs.
% Each step changes from zero to one at its onset. Each relaxation is zero
% up to its onset and then grows as 1 - exp(-elapsedTime / timeScale).
%
% Syntax
%   [step, relax] = ulmo.seismic.evaluateFitFunctions(time, StepTimes = stepTimes, ...
%       RelaxationTimes = relaxTimes, RelaxationTimeScales = tau)
%   [step, relax] = ulmo.seismic.evaluateFitFunctions(__, TimeBounds = bounds)
%
% Input arguments
%   time - Observation timestamps as MATLAB serial date numbers (datenum),
%       datetime values or durations.
%       Size: (nTime, 1) or (1, nTime).
%   StepTimes (name-value) - Step onsets.
%       Default value: [].
%   RelaxationTimes (name-value) - Relaxation onsets.
%       Default value: [].
%   RelaxationTimeScales (name-value) - Relaxation timescales.
%       Unit: years for numeric values. Durations are accepted with any time type.
%       Default value: [] for no relaxation.
%   TimeBounds (name-value) - Start and exclusive end of each epoch.
%       Size: (nTime, 2).
%       Default value: [] for point samples.
%
% Output arguments
%   step - Values of the unit step functions in StepTimes order.
%       Size: (nTime, nSteps).
%       Unit: dimensionless.
%   relax - Values of the unit relaxation functions in RelaxationTimes order.
%       Size: (nTime, nRelaxations).
%       Unit: dimensionless.
%
% See also
%   fittimeseries, ulmo.seismic.slept2seismic, ulmo.time.mustBeTimeBounds
%
% Created by
%   2026/12/21, En-Chi Lee (williameclee@gmail.com)

function [step, relax] = evaluateFitFunctions(time, options)

arguments (Input)
    time (:, 1) {mustBeA(time, {'numeric', 'datetime', 'duration'}), mustBeNonempty}
    options.StepTimes (1, :) {mustBeOnsets(options.StepTimes, time)} = []
    options.RelaxationTimes (1, :) {mustBeOnsets(options.RelaxationTimes, time)} = []
    options.RelaxationTimeScales (1, :) {mustBeA(options.RelaxationTimeScales, {'numeric', 'duration'})} = []
    options.TimeBounds {ulmo.time.mustBeTimeBounds(options.TimeBounds, time)} = []
end

arguments (Output)
    step (:, :) double
    relax (:, :) double
end

[time, timeBound, stepTimes, relaxTimes, relaxTscale] = normaliseTimes(time, options);

% Without epoch bounds, evaluate the functions at each timestamp.
if isempty(timeBound)
    step = double(time >= stepTimes);
    relax = -expm1(-max(time - relaxTimes, seconds(0)) ./ relaxTscale);
    step(~isfinite(time), :) = NaN;
    relax(~isfinite(time), :) = NaN;
    return
end

startTime = timeBound(:, 1);
endTime = timeBound(:, 2);
width = endTime - startTime;

% Clip time since onset to the epoch width to avoid subtracting two long lags.
step = min(max(endTime - stepTimes, seconds(0)), width) ./ width;
active = min(max(endTime - relaxTimes, seconds(0)), width);
startLag = max(startTime - relaxTimes, seconds(0)) ./ relaxTscale;

% Average over the active part, then multiply by its fraction of the epoch.
relax = (active ./ width) .* ...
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

function [time, timeBound, stepTimes, relaxTimes, relaxTscale] = normaliseTimes(time, options)
arguments (Output)
    time duration
    timeBound duration
    stepTimes duration
    relaxTimes duration
    relaxTscale duration
end

timeBound = options.TimeBounds;

stepTimes = options.StepTimes;
relaxTimes = options.RelaxationTimes;

if isnumeric(time)
    mustBeReal(time);
    time = datetime(time, "ConvertFrom", "datenum");
    if ~isempty(timeBound)
        timeBound = datetime(timeBound, "ConvertFrom", "datenum");
    end
    stepTimes = datetime(stepTimes, "ConvertFrom", "datenum");
    relaxTimes = datetime(relaxTimes, "ConvertFrom", "datenum");
end

% Express all times as durations relative to a common origin.
if isempty(timeBound)
    timeBound = reshape(time([]), 0, 2);
    origin = time(find(isfinite(time), 1));

    if isempty(origin)
        origin = time(1);
    end
else
    origin = timeBound(1, 1);
end

if isempty(stepTimes)
    stepTimes = reshape(time([]), 1, 0);
end

if isempty(relaxTimes)
    relaxTimes = reshape(time([]), 1, 0);
end

time = time - origin;
timeBound = timeBound - origin;
stepTimes = stepTimes - origin;
relaxTimes = relaxTimes - origin;

% Convert numeric timescales from years to durations.
relaxTscale = options.RelaxationTimeScales;
assert(numel(relaxTscale) == numel(relaxTimes) || (isscalar(relaxTscale) && ~isempty(relaxTimes)), ...
    'ULMO:evaluateFitFunctions:InvalidTimeScales', ...
    'Supply one shared timescale or one per relaxation onset.')

if isnumeric(relaxTscale)
    assert(isreal(relaxTscale), 'ULMO:evaluateFitFunctions:InvalidTimeScales', ...
        'Timescales must be real.')
    relaxTscale = years(double(relaxTscale));
end

assert(all(isfinite(relaxTscale) & relaxTscale > seconds(0)), ...
    'ULMO:evaluateFitFunctions:InvalidTimeScales', ...
    'Timescales must be finite and positive.')
end

function mustBeOnsets(value, time)
if isempty(value)
    return
end
sameType = (isnumeric(time) && isnumeric(value) && isreal(value)) ...
    || (isdatetime(time) && isdatetime(value)) || (isduration(time) && isduration(value));
if ~sameType
    error('ULMO:evaluateFitFunctions:TimeTypeMismatch', ...
        'Use the same time type for onsets and observations.');
end
if ~isvector(value) || any(~isfinite(value))
    error('ULMO:evaluateFitFunctions:InvalidOnsets', 'Supply a vector of finite onset times.');
end
end

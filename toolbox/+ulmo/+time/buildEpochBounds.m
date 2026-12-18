%% BUILDEPOCHBOUNDS - Builds the time bounds of epochs.
% Monthly and GRACE epochs are selected by midpoint. Fixed-step epochs
% are selected by start time. The time limits never clip an epoch.
%
% Syntax
%   timeBound = ulmo.time.buildEpochBounds(inTime, timeStep, timeRange)
%
% Input arguments
%   inTime - Native sample times.
%       Data type: DATETIME | DOUBLE (datenum)
%       Dimension: [M x 1] | [1 x M]
%   timeStep - Averaging step size or epoch splitting method.
%       "midmonth" uses calendar months.
%       "GRACE" uses CSR RL06 degree-60 epochs, including gaps filled
%       by graceepochs.
%   timeRange - Inclusive time limits.
%       Use [] for the interval from the earliest to the latest sample.
%       The first fixed-step epoch starts at the lower limit.
%
% Output arguments
%   timeBound - One row per epoch with bounds [start, end).
%       Data type: DATETIME
%       Dimension: [N x 2]
%
% See also
%   ulmo.time.averageTemporal, graceepochs
%
% Created by
%   2026/11/01, En-Chi Lee (williameclee@arizona.edu)

function timeBound = buildEpochBounds(inTime, timeStep, timeRange)

arguments (Input)
    inTime {mustBeA(inTime, {'datetime', 'numeric'}), mustBeVector}
    timeStep
    timeRange {mustBeTimeRange}
end

arguments (Output)
    timeBound (:, 2) datetime
end

if isnumeric(inTime)
    inTime = datetime(inTime, "ConvertFrom", "datenum");
end

inRange = [min(inTime), max(inTime)];

if isempty(timeRange)
    timeRange = inRange;
elseif isnumeric(timeRange)
    timeRange = datetime(timeRange, "ConvertFrom", "datenum");
end

% Clip infinite time ranges
unbounded = ~isfinite(timeRange);
timeRange(unbounded) = inRange(unbounded);

if strcmpi(timeStep, 'GRACE')
    timeRange = [max(inRange(1), timeRange(1)), min(inRange(2), timeRange(2))];
    if timeRange(1) > timeRange(2)
        % If requested time range and the range of input data don't overlap, there are no valid epochs to be constructed
        timeBound = NaT(0,2);
        return
    elseif inRange(1) == inRange(2)
        % A single sample needs a nonzero range for graceepochs
        monthStart = dateshift(inRange(1), 'start', 'month');
        inRange = [monthStart, monthStart + calmonths(1)];
    end

    % Build gaps over the full native span before selecting midpoints.
    timeBound = graceepochs({'CSR', 'RL06', 60}, inRange);
    inTime = mean(timeBound, 2);
elseif strcmpi(timeStep, 'midmonth')
    inTime = midmonth(inRange);
    epochStarts = dateshift(inTime(:), 'start', 'month');
    timeBound = [epochStarts, epochStarts + calmonths(1)];
else
    inTime = (timeRange(1):timeStep:timeRange(2))';
    timeBound = [inTime, inTime + timeStep];
end

keep = inTime >= timeRange(1) & inTime <= timeRange(2);
timeBound = timeBound(keep, :);
end

%% Subfunctions
function months = midmonth(range)
start = datetime(year(range(1)), month(range(1)), 1);
last = datetime(year(range(2)), month(range(2)), 1) + calmonths(1);
dmonths = ceil((last - start) / days(28));
startMonth = start + calmonths(0:dmonths - 1);
endMonth = start + calmonths(1:dmonths);
months = startMonth + (endMonth - startMonth) / 2;
months = months(months >= range(1) & months <= range(2));
end

%% AVERAGETEMPORAL - Averages gridded samples or epoch means over target epochs.
% Target epochs [start, end) can overlap. Timestamps give equal weight to
% nonmissing samples in each cell. A cell without samples returns NaN.
% For input epoch means, the weight is the overlap duration divided by the
% target duration. A missing cell propagates only from contributing epochs.
% Incomplete coverage gives an all-NaN grid and retains the target midpoint.
%
% Syntax
%   [values, time] = ulmo.time.averageTemporal(inTime, inValues, timeBound)
%   [values, time] = ulmo.time.averageTemporal(inTimeBound, inValues, timeBound)
%
% Input arguments
%   inTime - Sample timestamps as datetime values or serial date numbers.
%       Size: (nTime, 1) or (1, nTime).
%   inTimeBound - Input epoch bounds in place of sample timestamps.
%       Use the same format as timeBound. Contributing epochs must not overlap.
%       Size: (nTime, 2).
%       A row of two times represents two timestamps for two grids and
%       one pair of bounds for one grid.
%   inValues - Gridded samples or epoch means with time along the third dimension.
%       Size: (nX, nY, nTime).
%   timeBound - Finite start and exclusive end of each target epoch.
%       Use datetime values or serial date numbers. Each end must follow its start.
%       Size: (nEpochs, 2).
%
% Output arguments
%   values - Mean grid for each target epoch.
%       Integer data produces double averages. Floating-point data keeps its precision.
%       Size: (nX, nY, nEpochs).
%   time - Midpoint of each target epoch as a datetime.
%       Size: (nEpochs, 1).
%
% See also
%   ulmo.time.buildEpochBounds, GRACEEPOCHS, FILLGRACEEPOCHS,
%   SSH2LONLATT, STERIC2LONLATT, INTERPTEMPORAL
%
% Created by
%   2026/09/25, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/18, En-Chi Lee (williameclee@gmail.com)

function [values, time] = averageTemporal(inTime, inValues, timeBound)

arguments (Input)
    inTime {mustBeA(inTime, {'datetime', 'numeric'})}
    inValues {mustBeNumeric}
    timeBound {mustBeA(timeBound, {'datetime', 'numeric'}), mustBeTimeBounds}
end

arguments (Output)
    values (:, :, :) {mustBeNumeric}
    time (:, 1) datetime
end

% A 1-by-2 row is a pair of bounds only when there is a single grid.
nTime = size(inValues, 3);
isTimeBound = isequal(size(inTime), [nTime, 2]);
isTimestamp = isvector(inTime) && numel(inTime) == nTime;
if ndims(inValues) > 3
    error('ULMO:Epochs:DimensionMismatch', ...
        'Gridded values must have at most two spatial dimensions and one time dimension.');
end
if ~isTimeBound && ~isTimestamp
    error('ULMO:Epochs:DimensionMismatch', ...
        'Supply one timestamp or one pair of bounds for each grid along dimension three.');
end

if isnumeric(inTime)
    inTime = datetime(inTime, 'ConvertFrom', 'datenum');
end
if isnumeric(timeBound)
    timeBound = datetime(timeBound, 'ConvertFrom', 'datenum');
end

if isTimeBound
    [values, time] = averageDurationWeighted(inTime, inValues, timeBound);
else
    [values, time] = averageUnweighted(inTime, inValues, timeBound);
end

end

%% Subfunctions
function [values, time] = averageUnweighted(inTime, inValues, timeBound)
inTime = inTime(:);
time = timeBound(:, 1) + (timeBound(:, 2) - timeBound(:, 1)) / 2;
outputSize = [size(inValues, 1), size(inValues, 2), numel(time)];
if isinteger(inValues)
    values = nan(outputSize);
else
    values = nan(outputSize, 'like', inValues);
end

for iEpoch = 1:size(timeBound, 1)
    selected = inTime >= timeBound(iEpoch, 1) & inTime < timeBound(iEpoch, 2);
    if any(selected)
        values(:, :, iEpoch) = mean(inValues(:, :, selected), 3, 'omitmissing');
    end
end

end

function [values, time] = averageDurationWeighted(inTimeBound, inValues, timeBound)
mustBeTimeBounds(inTimeBound);

% Rows correspond to target epochs and columns to input epochs.
epochDuration = seconds(timeBound(:, 2) - timeBound(:, 1));
overlapStart = max(timeBound(:, 1), inTimeBound(:, 1).');
overlapEnd = min(timeBound(:, 2), inTimeBound(:, 2).');
overlap = max(0, seconds(overlapEnd - overlapStart));

% Sort only for the overlap check. Keep the weights aligned with the grids.
contributing = sortrows(inTimeBound(any(overlap > 0, 1), :), 1);
if any(contributing(2:end, 1) < contributing(1:end-1, 2))
    error('ULMO:averageTemporal:OverlappingEpochs', ...
        'Contributing input epochs must not overlap.');
end
isCovered = any(overlap > 0, 2) & abs(sum(overlap, 2) - epochDuration) < 1e-6;

% Sparse multiplication excludes missing cells in noncontributing grids.
weights = sparse(overlap ./ epochDuration);
if isinteger(inValues)
    inValues = double(inValues);
end
[nX, nY, nTime] = size(inValues);
values = reshape(inValues, nX * nY, nTime) * weights.';
values(:, ~isCovered) = NaN;
values = reshape(values, nX, nY, size(timeBound, 1));
time = mean(timeBound, 2);
end

function mustBeTimeBounds(bounds)
if ~ismatrix(bounds) || size(bounds, 2) ~= 2
    error('ULMO:Epochs:InvalidTimeBound', ...
        'Epoch time bounds must be specified as an N-by-2 array.');
elseif any(~isfinite(bounds), 'all') || any(bounds(:, 2) <= bounds(:, 1))
    error('ULMO:Epochs:InvalidTimeBound', ...
        'Epochs must have two finite bounds with end > start.');
end
end

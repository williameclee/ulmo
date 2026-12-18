%% AVERAGETEMPORAL - Averages gridded samples within each epoch [start, end).
% Overlapping epochs share samples. Each grid cell uses the mean of its
% nonmissing samples. Cells without samples return NaN.
%
% Syntax
%   [values, time] = ulmo.time.averageTemporal(inTime, inValues, timeBound)
%
% Input arguments
%   inTime - Sample timestamps as datetime values or serial date numbers.
%       Size: (nTime, 1) or (1, nTime).
%       A row of two times represents two samples for two grids and
%       one pair of epoch bounds for one grid. Averaging input epoch
%       means is not yet supported.
%   inValues - Gridded samples with time along the third dimension.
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
    timeBound {mustBeA(timeBound, {'datetime', 'numeric'})}
end

arguments (Output)
    values {mustBeNumeric}
    time (:, 1) datetime
end

% A 1-by-2 row is a pair of bounds only when there is a single grid.
nTime = size(inValues, 3);
hasBounds = isequal(size(inTime), [nTime, 2]);
hasTimestamps = isvector(inTime) && numel(inTime) == nTime;
if ndims(inValues) > 3
    error('ULMO:Epochs:DimensionMismatch', ...
        'Gridded values must have at most two spatial dimensions and one time dimension.');
end
if ~hasBounds && ~hasTimestamps
    error('ULMO:Epochs:DimensionMismatch', ...
        'Supply one timestamp or one pair of bounds for each grid along dimension three.');
end

if isnumeric(inTime)
    inTime = datetime(inTime, 'ConvertFrom', 'datenum');
end
if isnumeric(timeBound)
    timeBound = datetime(timeBound, 'ConvertFrom', 'datenum');
end

validateBounds(timeBound, 'Target');
if hasBounds
    validateBounds(inTime, 'Input');
    error('ULMO:averageTemporal:UnsupportedInputBounds', ...
        'Averaging input epoch means is not yet supported.');
end

inTime = inTime(:);
time = timeBound(:, 1) + (timeBound(:, 2) - timeBound(:, 1)) / 2;
outputSize = [size(inValues, 1), size(inValues, 2), size(timeBound, 1)];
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

%% Subfunctions
function validateBounds(bounds, kind)
if ~ismatrix(bounds) || size(bounds, 2) ~= 2 || any(~isfinite(bounds), 'all') || ...
        any(bounds(:, 2) <= bounds(:, 1))
    error('ULMO:Epochs:InvalidWindows', ...
        '%s epochs must have two finite bounds per row with end > start.', kind);
end
end

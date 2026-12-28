%% MATCHEPOCHS - Matches each epoch to the source timestamp nearest its midpoint.
% Only timestamps strictly inside the epoch qualify. Ties select the first
% entry in source order. Missing source timestamps are ignored.
%
% Syntax
%   [idx, offset] = ulmo.time.matchEpochs(timeBound, sourceTime)
%   [idx, offset] = ulmo.time.matchEpochs(__, MaxDifference=days(5), MustBeUnique=true)
%
% Input arguments
%   timeBound - Start and end of each target epoch.
%       Size: (nEpoch, 2).
%   sourceTime - Source timestamps in any order.
%       Size: (nSource, 1).
%   MaxDifference (name-value) - Inclusive upper limit on the absolute
%       difference between the source timestamp and the epoch midpoint.
%       Default duration: seconds(Inf).
%   MustBeUnique (name-value) - Whether to reject reuse of a source index.
%       Default value: false.
%
% Output arguments
%   idx - Index in sourceTime, or zero for an unmatched epoch.
%       Size: (nEpoch, 1).
%   offset - Absolute difference from the midpoint, missing if unmatched.
%       Size: (nEpoch, 1) duration.
%
% Created by
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function [idx, offset] = matchEpochs(timeBound, sourceTime, options)
arguments (Input)
    timeBound (:, 2) datetime {ulmo.time.mustBeTimeBounds}
    sourceTime (:, 1) datetime
    options.MaxDifference (1, 1) duration = seconds(Inf)
    options.MustBeUnique (1, 1) logical = false
end

assert(options.MaxDifference >= seconds(0), 'ULMO:matchEpochs:InvalidMaxDifference', ...
    'MaxDifference must be a nonnegative duration.');

if isempty(timeBound) || isempty(sourceTime)
    idx = zeros(size(timeBound, 1), 1);
    offset = seconds(nan(size(idx)));
    return
end

% A timestamp outside the epoch cannot be closer than an interior timestamp
time = mean(timeBound, 2);
[offset, idx] = min(abs(time - sourceTime.'), [], 2, 'omitmissing');
matched = sourceTime(idx) > timeBound(:, 1) & sourceTime(idx) < timeBound(:, 2) & ...
    offset <= options.MaxDifference;
idx(~matched) = 0;
offset(~matched) = seconds(NaN);

if options.MustBeUnique
    assert(numel(unique(idx(matched))) == nnz(matched), ...
        'ULMO:matchEpochs:RepeatedMatch', ...
        'Multiple target epochs matched the same source timestamp index.');
end
end

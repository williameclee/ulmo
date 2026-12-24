%% SELECTTIMERANGE - Selects timestamps or epochs that intersect inclusive time limits.
%
% Syntax
%   [time, idxs] = ulmo.time.selectTimeRange(time, timeRange)
%   [time, idxs] = ulmo.time.selectTimeRange(time, timeRange, AllowEmpty = false)
%
% Input arguments
%   time - Timestamps or epoch bounds.
%   timeRange - Inclusive limits. Supply [] to select all rows.
%   AllowEmpty (name-value) - Whether the selection may contain zero rows.
%       Set to false to raise ULMO:selectTimeRange:EmptyTimeSelection for an empty result.
%       Default value: true.
%
% Output arguments
%   time - Selected timestamps/bounds.
%   idxs - Corresponding timestamp/bound indices in the original order.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/24, En-Chi Lee (williameclee@gmail.com)

function [time, idxs] = selectTimeRange(time, timeRange, options)
arguments (Input)
    time (:, :) datetime
    timeRange {mustBeTimeRange}
    options.AllowEmpty (1, 1) logical = true
end

if isvector(time) || isequal(size(time), [0, 0])
    time = time(:);
elseif size(time, 2) ~= 2
    error('ULMO:selectTimeRange:InvalidTime', ...
        'Supply a vector of timestamps or a two-column matrix of epoch bounds.');
end

if isempty(timeRange)
    idxs = (1:size(time, 1)).';
else
    if isnumeric(timeRange)
        timeRange = datetime(timeRange, 'ConvertFrom', 'datenum');
    end

    % For a timestamp, the first and last columns are the same.
    idxs = find(time(:, 1) <= timeRange(2) & time(:, end) >= timeRange(1));
    time = time(idxs, :);
end

assert(options.AllowEmpty || ~isempty(idxs), 'ULMO:selectTimeRange:EmptyTimeSelection', ...
    'No timestamps or epochs intersect the requested time range.');
end

%% SELECTTIMERANGE - Selects time stamps within time range.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function [time, idxs] = selectTimeRange(time, timeRange)
arguments (Input)
    time (:, 1) datetime
    timeRange {mustBeTimeRange}
end

if isempty(timeRange)
    idxs = (1:numel(time)).';
    return
end
if isnumeric(timeRange)
    timeRange = datetime(timeRange, 'ConvertFrom', 'datenum');
end
idxs = find(time >= timeRange(1) & time <= timeRange(2));
time = time(idxs, :);
end

%% SELECTTIMERANGE - Selects timestamps within inclusive time limits.
%
% Syntax
%   [time, idxs] = ulmo.time.selectTimeRange(time, timeRange)
%
% Input arguments
%   time - Datetime vector of timestamps.
%   timeRange - Two datetime values or serial date numbers, or [] for all timestamps.
%       Numeric limits may be infinite.
%
% Output arguments
%   time - Selected timestamps as a column vector.
%   idxs - Corresponding indices in the original vector.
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

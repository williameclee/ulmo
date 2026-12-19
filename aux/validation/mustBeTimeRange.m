%% MUSTBETIMERANGE - Validates the bounds of a time range.
%
% Syntax
%   mustBeTimeRange(timeRange)
%
% Input arguments
%   timeRange - Empty for the full record, or two datetime values or serial
%       date numbers in nondecreasing order. Infinite bounds are permitted.
%
% Created by
%   2025/10/01, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/18, En-Chi Lee (williameclee@gmail.com)

function mustBeTimeRange(timeRange)
    eid = 'ULMO:notValidTimeRange';

    if isempty(timeRange)
        return
    end

    if ~(isnumeric(timeRange) || isdatetime(timeRange))
        error(eid, 'Time range must be a numeric or datetime array.');
    elseif numel(timeRange) ~= 2
        error(eid, 'Time range must be a two-element array.');
    elseif ~(timeRange(2) >= timeRange(1))
        error(eid, 'The end date must be on or after the start date.');
    end

    if ~isfinite(timeRange(1)) && timeRange(1) == timeRange(2)
        error(eid, 'The time range cannot consist of two identical infinite endpoints.');
    end
end

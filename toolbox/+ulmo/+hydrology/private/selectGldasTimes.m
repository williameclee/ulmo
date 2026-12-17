%% SELECTGLDASTIMES - Selects GLDAS midpoints within inclusive datetime or datenum limits.

function [time, idxs] = selectGldasTimes(time, timeRange)
if isempty(timeRange)
    idxs = (1:numel(time)).';
else
    if isnumeric(timeRange)
        timeRange = datetime(timeRange, 'ConvertFrom', 'datenum');
    end
    idxs = find(time >= timeRange(1) & time <= timeRange(2));
    time = time(idxs, :);
end
end

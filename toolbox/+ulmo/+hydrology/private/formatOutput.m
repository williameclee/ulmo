%% FORMATOUTPUT - Truncates the processed GLDAS grids to the requested time range.
%
% Syntax
%   [gldas, times] = formatOutput(gldas, times, timelim)
%
% Input arguments
%   gldas - Processed surface load.
%       Size: (nLon, nLat, nTimes).
%       Unit: kg/m^2.
%   times - Midpoints of the processed epochs.
%       Size: (nTimes, 1).
%   timelim (optional) - Inclusive start and end times as datetime or datenum.
%       Default range: [] (full record).
%
% Output arguments
%   gldas - Surface load for the requested epochs.
%       Size: (nLon, nLat, nOutputTimes).
%       Unit: kg/m^2.
%   times - Midpoints within the requested time range.
%       Size: (nOutputTimes, 1).
%
% See also
%   processGldasTime

function [gldas, times] = formatOutput(gldas, times, timelim)

arguments (Input)
    gldas (:, :, :) double
    times (:, 1) datetime
    timelim {mustBeTimeRange} = []
end

if isempty(timelim)
    return
end
if isnumeric(timelim)
    timelim = datetime(timelim, 'ConvertFrom', 'datenum');
end

isValidTime = times >= timelim(1) & times <= timelim(2);
gldas = gldas(:, :, isValidTime);
times = times(isValidTime, :);
end

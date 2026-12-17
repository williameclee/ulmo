%% FORMATOUTPUT - Applies GLDAS time limits, units and grid layout.
% Call after reading or saving the full processed record.
%
% Syntax
%   [gldas, gldasSigma, times, lon, lat] = formatOutput(gldas, times, lon, lat, timelim)
%   [gldas, gldasSigma, times, lon, lat] = formatOutput(__, "Name", value)
%
% Input arguments
%   gldas - Processed surface load.
%       Size: (nLon, nLat, nTimes).
%       Unit: kg/m^2.
%   times - Column of processed epoch midpoints.
%   lon - Longitude column vector in degrees east.
%   lat - Latitude row vector in degrees north.
%   timelim (optional) - Inclusive start and end times as datetime or datenum.
%       Default range: [] (full record).
%   Unit (name-value) - Surface load in "kg/m^2" or water height in "mm" or "m".
%       Default unit: "kg/m^2".
%   OutputFormat (name-value) - "meshgrid" or "ndgrid".
%       Default layout: "meshgrid".
%
% Output arguments
%   gldas - Grids in the requested units and layout.
%       Size: (nLat, nLon, nTimes) for meshgrid or (nLon, nLat, nTimes) for ndgrid.
%   gldasSigma - Empty because Noah supplies no uncertainty grids.
%   times - Column of midpoints within the requested time range.
%   lon - Longitude in degrees east, a row for meshgrid or a column for ndgrid.
%   lat - Latitude in degrees north, a column for meshgrid or a row for ndgrid.

function [gldas, gldasSigma, times, lon, lat] = formatOutput(gldas, times, lon, lat, timelim, options)

arguments (Input)
    gldas (:, :, :) double
    times (:, 1) datetime
    lon (:, 1) double
    lat (1, :) double
    timelim {mustBeTimeRange} = []
    options.Unit (1, 1) string {mustBeMember(options.Unit, ["kg/m^2", "mm", "m"])} = "kg/m^2"
    options.OutputFormat (1, 1) MeshFormat = "meshgrid"
end

if ~isempty(timelim)
    if isnumeric(timelim)
        timelim = datetime(timelim, 'ConvertFrom', 'datenum');
    end
    isValidTime = times >= timelim(1) & times <= timelim(2);
    gldas = gldas(:, :, isValidTime);
    times = times(isValidTime, :);
end

% One kg/m^2 is equivalent to one millimetre of water.
if options.Unit == "m"
    gldas = gldas / 1000;
end

if options.OutputFormat == MeshFormat.meshgrid
    gldas = permute(gldas, [2, 1, 3]);
    lon = lon.';
    lat = lat.';
end
gldasSigma = [];
end

%% READGLDAS - Reads absolute surface load from monthly GLDAS Noah 2.1 grids.
%
% Syntax
%   [gldas, timeBounds, times, lon, lat] = readGldas(filePaths, component)
%
% Input arguments
%   filePaths - Monthly NetCDF files in any order.
%       Size: (nMonths, 1).
%   component (optional) - "soil", "canopy", "snow" or "total".
%       Default component: "total".
%
% Input file content
%   time - One timestamp in days since 2000-01-01 00:00:00.
%       The bounds attribute identifies the two calendar month boundaries.
%   lon, lat - Native 1-degree cell centres in degrees east and north.
%   SoilMoi0_10cm_inst, SoilMoi10_40cm_inst, SoilMoi40_100cm_inst,
%   SoilMoi100_200cm_inst, CanopInt_inst, SWE_inst - Soil moisture, canopy water and snow water equivalent.
%       Size: (360, 150, 1) in longitude, latitude, time order.
%       Unit: kg/m^2.
%       All six fields must share one missing-data mask across all months.
%
% Output arguments
%   gldas - Absolute surface load in chronological order with NaN in missing cells.
%       Size: (360, 150, nMonths) in longitude, latitude, time order.
%       Unit: kg/m^2.
%   timeBounds - Month starts and exclusive ends in UTC, with gaps preserved.
%       Size: (nMonths, 2).
%   times - Midpoints of the monthly epochs in UTC.
%       Size: (nMonths, 1).
%   lon - Longitude column vector in degrees east.
%   lat - Latitude row vector in degrees north.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function [gldas, timeBounds, times, lon, lat] = readGldas(filePaths, component)

arguments (Input)
    filePaths (:, 1) string {mustBeNonempty}
    component (1, 1) string {mustBeMember(component, ["total", "soil", "canopy", "snow"])} = "total"
end

arguments (Output)
    gldas (:, :, :) double
    timeBounds (:, 2) datetime
    times (:, 1) datetime
    lon (:, 1) double
    lat (1, :) double
end

% Determine all epochs before reading any of the six fields.
timeBounds = NaT(numel(filePaths), 2);
for iFile = 1:numel(filePaths)
    timeBounds(iFile, :) = readTimeBounds(filePaths(iFile));
end
[timeBounds, order] = sortrows(timeBounds, 1);
assert(all(diff(timeBounds(:, 1)) > seconds(0)), 'ULMO:readGldas:DuplicateMonth', ...
    'Multiple GLDAS files cover the same month.');
times = mean(timeBounds, 2);
filePaths = filePaths(order);

% Read the fields directly into chronological order.
names = ["SoilMoi0_10cm_inst", "SoilMoi10_40cm_inst", "SoilMoi40_100cm_inst", ...
    "SoilMoi100_200cm_inst", "CanopInt_inst", "SWE_inst"];
components = ["soil", "soil", "soil", "soil", "canopy", "snow"];
selected = component == "total" | components == component;

requiredVars = ["lon", "lat", names];
for iMonth = 1:numel(filePaths)
    filePath = filePaths(iMonth);
    info = ncinfo(filePath);
    [found, idxs] = ismember(requiredVars, string({info.Variables.Name}));
    assert(all(found), 'ULMO:readGldas:MissingVariable', ...
        'Missing %s in %s.', strjoin(requiredVars(~found), ', '), filePath);

    fileVars = info.Variables(idxs);
    fileLon = double(ncread(filePath, 'lon'));
    fileLat = double(ncread(filePath, 'lat')).';

    if iMonth == 1
        lon = fileLon;
        lat = fileLat;
        gldas = zeros(numel(lon), numel(lat), numel(filePaths));
    else
        assert(numel(fileLon) == numel(lon) && numel(fileLat) == numel(lat), ...
            'ULMO:readGldas:InconsistentInputFileDimensions', ...
            'Grid size in %s (lat: %d, lon: %d) differs from the first month (lat: %d, lon: %d).', ...
            filePath, numel(fileLat), numel(fileLon), numel(lat), numel(lon));
    end

    fields = fileVars(3:end);
    for iField = 1:numel(fields)

        if ~ismember(fields(iField).Name, names)
            continue
        elseif ~selected(iField)
            continue
        end

        gldas(:, :, iMonth) = gldas(:, :, iMonth) + readField(filePath, fields(iField));
    end
end
end

%% Subfunctions
function timeBound = readTimeBounds(filePath)
info = ncinfo(filePath, 'time');
assert(isequal({info.Dimensions.Name}, {'time'}) && isequal(info.Size, 1), ...
    'ULMO:readGldas:Dimensions', 'Expected one monthly time in %s.', filePath);

attrs = info.Attributes;
names = string({attrs.Name});
assert(any(names == "units") && strcmp(attrs(names == "units").Value, 'days since 2000-01-01 00:00:00') && ...
    (~any(names == "calendar") || strcmp(attrs(names == "calendar").Value, 'standard')), ...
    'ULMO:readGldas:TimeUnits', 'Unsupported Noah time units or calendar in %s.', filePath);
assert(any(names == "bounds"), 'ULMO:readGldas:TimeBounds', ...
    'Missing bounds attribute for time in %s.', filePath);
offsets = double(ncread(filePath, attrs(names == "bounds").Value));
assert(numel(offsets) == 2 && all(isfinite(offsets(:))), 'ULMO:readGldas:TimeBounds', ...
    'Expected two finite time bounds in %s.', filePath);

origin = datetime(2000, 1, 1);
timeBound = origin + days(offsets);
end

function values = readField(filePath, field)
name = field.Name;
assert(isequal({field.Dimensions.Name}, {'lon', 'lat', 'time'}) && ...
    field.Size(3) == 1, 'ULMO:readGldas:Dimensions', ...
    'Expected %s in %s to have dimensions lon, lat and one monthly time.', name, filePath);

attrs = field.Attributes;
attrNames = string({attrs.Name});

% ncread handles _FillValue and unpacks the data. Compare any separate
% missing_value marker in the same units as the unpacked values.
values = double(ncread(filePath, name));
if any(attrNames == "missing_value")
    marker = double(attrs(attrNames == "missing_value").Value);
    if any(attrNames == "scale_factor")
        marker = marker .* double(attrs(attrNames == "scale_factor").Value);
    end
    if any(attrNames == "add_offset")
        marker = marker + double(attrs(attrNames == "add_offset").Value);
    end
    values(ismember(values, marker)) = NaN;
end

assert(~any(isinf(values), 'all') && any(isfinite(values), 'all'), ...
    'ULMO:readGldas:InvalidValues', ...
    'The field %s in %s contains infinities or has no valid cells.', name, filePath);
end

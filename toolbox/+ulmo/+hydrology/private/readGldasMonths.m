%% READGLDASMONTHS - Reads absolute monthly storage from GLDAS Noah 2.1 grids.
%
% Syntax
%   [storage, lon, lat] = readGldasMonths(filePaths, component)
%
% Input arguments
%   filePaths - Monthly NetCDF files in the requested order.
%       Size: (nMonths, 1).
%   component (optional) - "soil", "canopy", "snow" or "total".
%       Default component: "total".
%
% Input file content
%   lon, lat - Native 1-degree cell centres in degrees east and north.
%   SoilMoi0_10cm_inst, SoilMoi10_40cm_inst, SoilMoi40_100cm_inst,
%   SoilMoi100_200cm_inst, CanopInt_inst, SWE_inst - Water storage fields.
%       Size: (360, 150, 1) in longitude, latitude, time order.
%       Unit: kg/m^2.
%       All six fields must share one missing-data mask across all months.
%
% Output arguments
%   storage - Surface load with NaN in missing cells.
%       Size: (360, 150, nMonths) in longitude, latitude, time order.
%       Unit: kg/m^2.
%   lon - Longitude column vector in degrees east.
%   lat - Latitude row vector in degrees north.
%
% See also
%   locateRawGldasFiles

function [storage, lon, lat] = readGldasMonths(filePaths, component)

arguments (Input)
    filePaths (:, 1) string {mustBeNonempty}
    component (1, 1) string {mustBeMember(component, ["total", "soil", "canopy", "snow"])} = "total"
end

arguments (Output)
    storage (360, 150, :) double
    lon (360, 1) double
    lat (1, 150) double
end

lon = (-179.5:179.5).';
lat = -59.5:89.5;
names = ["SoilMoi0_10cm_inst", "SoilMoi10_40cm_inst", "SoilMoi40_100cm_inst", ...
    "SoilMoi100_200cm_inst", "CanopInt_inst", "SWE_inst"];
components = ["soil", "soil", "soil", "soil", "canopy", "snow"];
selected = component == "total" | components == component;
storage = zeros(numel(lon), numel(lat), numel(filePaths));
missingMask = [];

for iMonth = 1:numel(filePaths)
    [storage(:, :, iMonth), missingMask] = readMonth( ...
        filePaths(iMonth), names, selected, missingMask, lon, lat);
end
end

function [storage, missingMask] = readMonth(filePath, names, selected, missingMask, lon, lat)
% Open each monthly file once for all six storage fields.
ncid = netcdf.open(filePath, 'NOWRITE');
cleanup = onCleanup(@() netcdf.close(ncid));
[~, nVars] = netcdf.inq(ncid);
available = strings(1, nVars);
for iVar = 1:nVars
    available(iVar) = netcdf.inqVar(ncid, iVar - 1);
end
required = ["lon", "lat", names];
[found, indices] = ismember(required, available);
assert(all(found), 'ULMO:readGldasMonths:MissingVariable', ...
    'Missing %s in %s.', strjoin(required(~found), ', '), filePath);
varIds = indices - 1; % NetCDF variable IDs start at zero.

lonId = netcdf.inqDimID(ncid, 'lon');
latId = netcdf.inqDimID(ncid, 'lat');
timeId = netcdf.inqDimID(ncid, 'time');
[~, ~, lonDims] = netcdf.inqVar(ncid, varIds(1));
[~, ~, latDims] = netcdf.inqVar(ncid, varIds(2));
assert(isequal(lonDims, lonId) && isequal(latDims, latId) && ...
    isequal(netcdf.getVar(ncid, varIds(1), 'double'), lon) && ...
    isequal(netcdf.getVar(ncid, varIds(2), 'double'), lat.'), ...
    'ULMO:readGldasMonths:Grid', 'Expected the native Noah 1-degree grid in %s.', filePath);
[~, nTimes] = netcdf.inqDim(ncid, timeId);
assert(nTimes == 1, 'ULMO:readGldasMonths:Dimensions', 'Expected one monthly time in %s.', filePath);

% Validate even the fields excluded from the requested component.
storage = zeros(numel(lon), numel(lat));
fieldIds = varIds(3:end);
for iField = 1:numel(names)
    values = readStorageField(ncid, fieldIds(iField), [lonId, latId, timeId], filePath);
    missing = isnan(values);
    if isempty(missingMask)
        missingMask = missing;
    end
    assert(isequal(missing, missingMask), 'ULMO:readGldasMonths:Mask', ...
        'The missing-data mask for %s in %s differs from the first field.', names(iField), filePath);
    if selected(iField)
        storage = storage + values;
    end
end
end

function values = readStorageField(ncid, varId, expectedDims, filePath)
[name, ~, dims, nAttributes] = netcdf.inqVar(ncid, varId);
assert(isequal(dims, expectedDims), 'ULMO:readGldasMonths:Dimensions', ...
    'Expected lon, lat and time dimensions for %s in %s.', name, filePath);
attributes = strings(1, nAttributes);
for iAttribute = 1:nAttributes
    attributes(iAttribute) = netcdf.inqAttName(ncid, varId, iAttribute - 1);
end
assert(any(attributes == "units") && ismember(regexprep( ...
    string(netcdf.getAtt(ncid, varId, 'units')), '\s', ''), ["kgm-2", "kg/m^2", "kgm^-2"]), ...
    'ULMO:readGldasMonths:Unit', 'Expected %s in %s to use kg/m^2.', name, filePath);

% Apply missing-value flags before unpacking the stored values.
values = netcdf.getVar(ncid, varId, 'double');
for marker = ["_FillValue", "missing_value"]
    if any(attributes == marker)
        sentinel = netcdf.getAtt(ncid, varId, marker, 'double');
        values(ismember(values, sentinel)) = NaN;
    end
end
if any(attributes == "scale_factor")
    values = values * netcdf.getAtt(ncid, varId, 'scale_factor', 'double');
end
if any(attributes == "add_offset")
    values = values + netcdf.getAtt(ncid, varId, 'add_offset', 'double');
end
assert(~any(isinf(values), 'all') && any(isfinite(values), 'all'), ...
    'ULMO:readGldasMonths:InvalidValues', ...
    'The field %s in %s contains infinities or has no valid cells.', name, filePath);
end

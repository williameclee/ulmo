%% READGLDASMONTHS - Reads absolute surface load from monthly GLDAS Noah 2.1 grids.
%
% Syntax
%   [gldas, lon, lat] = readGldasMonths(filePaths, component)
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
%   SoilMoi100_200cm_inst, CanopInt_inst, SWE_inst - Soil moisture, canopy water and snow water equivalent.
%       Size: (360, 150, 1) in longitude, latitude, time order.
%       Unit: kg/m^2.
%       All six fields must share one missing-data mask across all months.
%
% Output arguments
%   gldas - Absolute surface load with NaN in missing cells.
%       Size: (360, 150, nMonths) in longitude, latitude, time order.
%       Unit: kg/m^2.
%   lon - Longitude column vector in degrees east.
%   lat - Latitude row vector in degrees north.
%
% See also
%   locateRawGldasFiles

function [gldas, lon, lat] = readGldasMonths(filePaths, component)

arguments (Input)
    filePaths (:, 1) string {mustBeNonempty}
    component (1, 1) string {mustBeMember(component, ["total", "soil", "canopy", "snow"])} = "total"
end

arguments (Output)
    gldas (360, 150, :) double
    lon (360, 1) double
    lat (1, 150) double
end

lon = (-179.5:179.5).';
lat = -59.5:89.5;
names = ["SoilMoi0_10cm_inst", "SoilMoi10_40cm_inst", "SoilMoi40_100cm_inst", ...
    "SoilMoi100_200cm_inst", "CanopInt_inst", "SWE_inst"];
components = ["soil", "soil", "soil", "soil", "canopy", "snow"];
selected = component == "total" | components == component;
gldas = zeros(numel(lon), numel(lat), numel(filePaths));
missingMask = [];

required = ["lon", "lat", names];
for iMonth = 1:numel(filePaths)
    filePath = filePaths(iMonth);
    info = ncinfo(filePath);
    [found, idxs] = ismember(required, string({info.Variables.Name}));
    assert(all(found), 'ULMO:readGldasMonths:MissingVariable', ...
        'Missing %s in %s.', strjoin(required(~found), ', '), filePath);

    variables = info.Variables(idxs);
    assert(isequal({variables(1).Dimensions.Name}, {'lon'}) && ...
        isequal({variables(2).Dimensions.Name}, {'lat'}) && ...
        isequal(double(ncread(filePath, 'lon')), lon) && ...
        isequal(double(ncread(filePath, 'lat')), lat.'), ...
        'ULMO:readGldasMonths:Grid', 'Expected the native Noah 1-degree grid in %s.', filePath);

    % Validate all six fields even when only one component is requested.
    fields = variables(3:end);
    for iField = 1:numel(fields)
        values = readField(filePath, fields(iField));
        missing = isnan(values);
        if isempty(missingMask)
            missingMask = missing;
        end
        assert(isequal(missing, missingMask), 'ULMO:readGldasMonths:Mask', ...
            'The missing-data mask for %s in %s differs from the first field.', names(iField), filePath);
        if selected(iField)
            gldas(:, :, iMonth) = gldas(:, :, iMonth) + values;
        end
    end
end
end

function values = readField(filePath, field)
name = field.Name;
assert(isequal({field.Dimensions.Name}, {'lon', 'lat', 'time'}) && ...
    isequal(field.Size, [360, 150, 1]), 'ULMO:readGldasMonths:Dimensions', ...
    'Expected %s in %s to have dimensions lon, lat and one monthly time.', name, filePath);

attributes = field.Attributes;
attrNames = string({attributes.Name});
units = attributes(attrNames == "units");
assert(~isempty(units) && ismember(regexprep(string(units.Value), '\s', ''), ...
    ["kgm-2", "kg/m^2", "kgm^-2"]), 'ULMO:readGldasMonths:Unit', ...
    'Expected %s in %s to use kg/m^2.', name, filePath);

% ncread handles _FillValue and unpacks the data. Compare any separate
% missing_value marker in the same units as the unpacked values.
values = double(ncread(filePath, name));
if any(attrNames == "missing_value")
    marker = double(attributes(attrNames == "missing_value").Value);
    if any(attrNames == "scale_factor")
        marker = marker .* double(attributes(attrNames == "scale_factor").Value);
    end
    if any(attrNames == "add_offset")
        marker = marker + double(attributes(attrNames == "add_offset").Value);
    end
    values(ismember(values, marker)) = NaN;
end
assert(~any(isinf(values), 'all') && any(isfinite(values), 'all'), ...
    'ULMO:readGldasMonths:InvalidValues', ...
    'The field %s in %s contains infinities or has no valid cells.', name, filePath);
end

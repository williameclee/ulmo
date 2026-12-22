%% IMPORTDT2024 - Imports daily DUACS DT2024 anomaly and formal mapping error maps.
% Rebuilds one netCDF file on the native grid. The two fields may have
% different file boundaries. Repeated dates must have identical maps.
%
% Syntax
%   outPath = ulmo.ssh.importDt2024(inFolder)
%   outPath = ulmo.ssh.importDt2024(inFolder, BeQuiet=true)
%
% Input arguments
%   inFolder - Folder containing Copernicus Marine daily all-satellite
%       DT2024 subsets with separate P1D_sla_ and P1D_err_sla_ files.
%   BeQuiet (name-value) - Whether to suppress progress and completion messages.
%       Default value: false.
%
% Input file content
%   sla, err_sla - Sea level anomaly and formal mapping error in metres.
%       netCDF size: (nTime, nLat, nLon).
%   longitude, latitude - Native coordinates in degrees east and north.
%   time - Days since 1950-01-01.
%
% Output arguments
%   outPath - Path to the aggregate at $IFILES/SSH/DT2024.nc.
%
% Output file content
%   ssh, ssh_std - Sea level anomaly and formal mapping error in metres.
%       netCDF size: (nTime, nLon, nLat). MATLAB size: (nLat, nLon, nTime).
%       Both retain the source integer packing. ncread returns metres and NaNs.
%   lon, lat - Native longitude and latitude in degrees east and north.
%   time - Distinct source timestamps in chronological order.
%       Unit: seconds since 2000-01-01 00:00:00 UTC.
%   date_created - Global attribute with the cache creation time in ISO 8601 UTC text.
%   Global attributes record the Copernicus Marine dataset and gridding method.
%
% Notes
%   The subsets provide no per-map bounds. Gaps and entirely missing maps
%   are preserved. Use a native date range in ssh2lonlatt to limit memory use.
%
% See also
%   ulmo.ssh.importMeasures, ulmo.ssh.importNasassh, ssh2lonlatt

function outPath = importDt2024(inFolder, options)

arguments (Input)
    inFolder (1, 1) string {mustBeFolder}
    options.BeQuiet (1, 1) logical = false
end

arguments (Output)
    outPath (1, 1) string
end

product = "cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D";
[sla, grid] = indexFiles(inFolder, product, "sla");
[err, errGrid] = indexFiles(inFolder, product, "err_sla");
assert(isequal(grid, errGrid), 'ULMO:importDt2024:InvalidGrid', ...
    'Anomaly and formal mapping error grids differ.');
assert(isequal(sla.time, err.time), 'ULMO:importDt2024:InvalidTime', ...
    'Anomaly and formal mapping error dates differ.');

dataRoot = getenv('IFILES');
assert(~isempty(dataRoot), 'ULMO:importDt2024:MissingDataRoot', ...
    'Set IFILES before importing DT2024 maps.');
outFolder = fullfile(dataRoot, "SSH");
if ~isfolder(outFolder)
    mkdir(outFolder);
end
outPath = fullfile(outFolder, "DT2024.nc");
assert(~isfolder(outPath), 'ULMO:importDt2024:OutputExists', ...
    'The output path is a folder: %s.', outPath);

tmpPath = string(tempname(outFolder)) + ".nc";
cleanup = onCleanup(@() deletefileifpresent(tmpPath));
createOutputGrid(tmpPath, grid, product, sla, err);
copyField(tmpPath, "ssh", sla, options.BeQuiet);
copyField(tmpPath, "ssh_std", err, options.BeQuiet);
ulmo.nc.writeCreationTime(tmpPath);
movefile(tmpPath, outPath, 'f');
if ~options.BeQuiet
    fprintf('[ULMO>%s] Saved %s (%d maps).\n', mfilename, outPath, numel(sla.time));
end
end

%% Subfunctions
function [field, grid] = indexFiles(folder, product, name)
files = dir(fullfile(folder, product + "_" + name + "_*.nc"));
files = files(~[files.isdir]);
assert(~isempty(files), 'ULMO:importDt2024:MissingData', ...
    'No daily DT2024 %s files found in %s.', name, folder);
field.name = name;
field.paths = fullfile(folder, string({files.name}).');
dates = cell(numel(files), 1);
for iFile = 1:numel(files)
    path = field.paths(iFile);
    assert(contains(ncreadatt(path, '/', 'software_version'), 'MIOST_DT2024') && ...
        strcmp(ncreadatt(path, '/', 'time_coverage_resolution'), 'P1D'), ...
        'ULMO:importDt2024:InvalidProduct', 'Expected daily DUACS DT2024 data in %s.', path);
    assert(strcmp(ncreadatt(path, name, 'units'), 'm') && ...
        strcmp(ncreadatt(path, 'longitude', 'units'), 'degrees_east') && ...
        strcmp(ncreadatt(path, 'latitude', 'units'), 'degrees_north') && ...
        strcmp(ncreadatt(path, 'time', 'units'), 'days since 1950-01-01') && ...
        strcmp(ncreadatt(path, 'time', 'calendar'), 'gregorian'), ...
        'ULMO:importDt2024:InvalidUnits', 'Unexpected field or coordinate units in %s.', path);

    % Global coverage dates describe a single map, even in multi-year subsets.
    offset = double(ncread(path, 'time'));
    assert(~isempty(offset) && all(isfinite(offset) & offset == fix(offset)) && ...
        all(diff(offset) > 0), 'ULMO:importDt2024:InvalidTime', ...
        'Expected increasing daily timestamps at midnight in %s.', path);
    dates{iFile} = offset;
    lon = ncread(path, 'longitude');
    lat = ncread(path, 'latitude');
    info = ncinfo(path, name);
    scale = ncreadatt(path, name, 'scale_factor');
    if iFile == 1
        grid.lon = lon;
        grid.lat = lat;
        field.fill = info.FillValue;
        field.scale = scale;
    end
    assert(isequal({info.Dimensions.Name}, {'longitude', 'latitude', 'time'}) && ...
        isequal(info.Size, [numel(lon), numel(lat), numel(offset)]) && ...
        all(isfinite(lon)) && all(isfinite(lat)) && all(diff(lon) > 0) && all(diff(lat) > 0) && ...
        isequal(grid.lon, lon) && isequal(grid.lat, lat), ...
        'ULMO:importDt2024:InvalidGrid', 'Invalid or inconsistent grid in %s.', path);
    assert(strcmp(info.Datatype, 'int32') && isscalar(info.FillValue) && ...
        isequal(info.FillValue, field.fill) && isscalar(scale) && isfinite(scale) && ...
        scale > 0 && isequal(scale, field.scale) && ~ismember('add_offset', {info.Attributes.Name}), ...
        'ULMO:importDt2024:InvalidPacking', 'Unexpected or inconsistent packing in %s.', path);
end

[offset, ~, index] = unique(vertcat(dates{:}));
field.time = datetime(1950, 1, 1) + days(offset);
field.indices = mat2cell(index, cellfun(@numel, dates), 1);
end

function createOutputGrid(path, grid, product, sla, err)
ulmo.nc.writeCoordinate(path, 'lon', grid.lon, 'longitude', 'degrees_east', StandardName = 'longitude');
ulmo.nc.writeCoordinate(path, 'lat', grid.lat, 'latitude', 'degrees_north', StandardName = 'latitude');
ulmo.nc.writeTimeCoordinate(path, sla.time);
nLat = numel(grid.lat);
nLon = numel(grid.lon);
args = {'Dimensions', {'lat', nLat, 'lon', nLon, 'time', numel(sla.time)}, ...
    'Datatype', 'int32', 'ChunkSize', [nLat, nLon, 1], 'DeflateLevel', 4, 'Shuffle', true};
ulmo.nc.createVariable(path, 'ssh', args{:}, FillValue = sla.fill, ...
    Attributes = {'long_name', 'geocentric sea level above mean sea level', ...
    'standard_name', 'sea_surface_height_above_mean_sea_level', 'units', 'm', ...
    'ancillary_variables', 'ssh_std', 'scale_factor', sla.scale});
ulmo.nc.createVariable(path, 'ssh_std', args{:}, FillValue = err.fill, ...
    Attributes = {'long_name', 'formal mapping error of sea level anomaly', ...
    'units', 'm', 'scale_factor', err.scale});
ncwriteatt(path, '/', 'product_short_name', char(product));
ncwriteatt(path, '/', 'gridding_method', 'MIOST');
end

function copyField(path, name, field, beQuiet)
% Low-level reads and writes preserve the source integers and fill value.
outId = netcdf.open(path, 'WRITE');
closeOutput = onCleanup(@() netcdf.close(outId));
outVar = netcdf.inqVarID(outId, name);
[~, nLat] = netcdf.inqDim(outId, netcdf.inqDimID(outId, 'lat'));
[~, nLon] = netcdf.inqDim(outId, netcdf.inqDimID(outId, 'lon'));
written = false(size(field.time));
for iFile = 1:numel(field.paths)
    inId = netcdf.open(field.paths(iFile), 'NOWRITE');
    closeInput = onCleanup(@() netcdf.close(inId));
    inVar = netcdf.inqVarID(inId, field.name);
    indices = field.indices{iFile};
    for iMap = 1:numel(indices)
        iTime = indices(iMap);
        map = netcdf.getVar(inId, inVar, [0, 0, iMap - 1], [nLon, nLat, 1]).';
        start = [0, 0, iTime - 1];
        if written(iTime)
            assert(isequal(map, netcdf.getVar(outId, outVar, start, [nLat, nLon, 1])), ...
                'ULMO:importDt2024:ConflictingMaps', ...
                'Conflicting %s maps for %s in %s.', field.name, string(field.time(iTime)), field.paths(iFile));
        else
            netcdf.putVar(outId, outVar, start, [nLat, nLon, 1], map);
            written(iTime) = true;
        end
        if ~beQuiet && (mod(iMap, 365) == 0 || iMap == numel(indices))
            fprintf('[ULMO>%s] %s file %d/%d, map %d/%d.\n', ...
                mfilename, field.name, iFile, numel(field.paths), iMap, numel(indices));
        end
    end
    clear closeInput
end
% Report pending write errors before the temporary file can replace the cache.
netcdf.sync(outId);
end

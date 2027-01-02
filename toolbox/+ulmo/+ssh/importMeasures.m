%% IMPORTMEASURES - Imports native MEaSUREs v2205 anomaly maps into one netCDF file.
% Rebuilds the aggregate on each call without regridding or corrections.
% Missing cells become NaN. Entirely missing maps retain their timestamps.
%
% Syntax
%   outPath = ulmo.ssh.importMeasures(inFolder)
%   outPath = ulmo.ssh.importMeasures(inFolder, BeQuiet=true)
%
% Input arguments
%   inFolder - Folder containing ssh_grids_v2205_YYYYMMDDHH.nc files.
%   BeQuiet (name-value) - Whether to suppress the completion message.
%       Default value: false.
%
% Input file content
%   SLA, SLA_ERR - Sea level anomaly and kriging standard error in metres.
%       netCDF size: (1, nLat, nLon).
%   Longitude, Latitude - Native 1/6-degree grid coordinates.
%   Time, Time_bounds - Interpolation time and bounds in days since 1985-01-01.
%
% Output arguments
%   outPath - Path to the aggregate at $IFILES/SSH/MEaSUREs.nc.
%
% Output file content
%   ssh, ssh_std - Sea level anomaly and kriging standard error in metres.
%       netCDF size: (nTime, nLon, nLat). MATLAB size: (nLat, nLon, nTime).
%   lon, lat - Native longitude and latitude in degrees east and north.
%   time - Interpolation timestamps at noon UTC in chronological order.
%       Unit: seconds since 2000-01-01 00:00:00 UTC.
%   time_bounds - Numeric bounds supplied by JPL in the same units as time.
%       netCDF size: (nTime, 2).
%   date_created - Global attribute with the cache creation time in ISO 8601 UTC text.
%   Global attributes record the product identifier, DOI and gridding method.
%
% Notes
%   Maps are interpolated at five-day intervals. The source bounds overlap
%   and do not indicate temporal averages.
%
% Data sources
%   JPL MEaSUREs gridded sea surface height anomalies. https://doi.org/10.5067/SLREF-CDRV3
%
% See also
%   ulmo.ssh.importNasassh, ulmo.nc.readTimeCoordinate
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

function outPath = importMeasures(inFolder, options)

arguments (Input)
    inFolder (1, 1) string {mustBeFolder}
    options.BeQuiet (1, 1) logical = false
end

arguments (Output)
    outPath (1, 1) string
end

[inPaths, outPath] = locateInputOutputPaths(inFolder);

nTimes = numel(inPaths);
time = NaT(nTimes, 1);
timeBound = NaT(nTimes, 2);

tmpPath = string(tempname(fileparts(outPath))) + ".nc";
cleanup = onCleanup(@() ulmo.util.deleteFileIfPresent(tmpPath));

for iFile = 1:nTimes
    path = inPaths(iFile);
    [lon, lat, product, doi] = readInputMetadata(path);
    if iFile == 1
        gridLon = lon;
        gridLat = lat;
        createOutputGrid(tmpPath, lon, lat, nTimes, product, doi);
    else
        assert(isequal(lon, gridLon) && isequal(lat, gridLat), ...
            'ULMO:importMeasures:InvalidGrid', 'Grid differs from the first map in %s.', path);
    end
    [time(iFile), timeBound(iFile, :)] = readInputTime(path);
    ncwrite(tmpPath, 'ssh', readInputGrid(path, 'SLA'), [1, 1, iFile]);
    ncwrite(tmpPath, 'ssh_std', readInputGrid(path, 'SLA_ERR'), [1, 1, iFile]);
end

ulmo.nc.writeTimeCoordinate(tmpPath, time, timeBound);
ulmo.nc.writeCreationTime(tmpPath);
movefile(tmpPath, outPath, 'f');
if ~options.BeQuiet
    fprintf('[ULMO>%s] Saved %s (%d maps).\n', mfilename, outPath, nTimes);
end
end

%% Subfunctions
function [inPaths, outPath] = locateInputOutputPaths(inFolder)
inFiles = dir(fullfile(inFolder, "ssh_grids_v2205_*.nc"));
inFiles = string({inFiles(~[inFiles.isdir]).name}).';
inFiles = inFiles(matches(inFiles, "ssh_grids_v2205_" + digitsPattern(10) + ".nc"));
assert(~isempty(inFiles), 'ULMO:importMeasures:MissingData', ...
    'No raw MEaSUREs v2205 files found in %s.', inFolder);

inPaths = fullfile(inFolder, sort(inFiles));

dataRoot = getenv('IFILES');
assert(~isempty(dataRoot), 'ULMO:importMeasures:MissingDataRoot', ...
    'Set IFILES before importing MEaSUREs maps.');
outFolder = fullfile(dataRoot, "SSH");
if ~isfolder(outFolder)
    mkdir(outFolder);
end

outPath = fullfile(outFolder, "MEaSUREs.nc");
assert(~isfolder(outPath), 'ULMO:importMeasures:OutputExists', ...
    'The output path is a folder: %s.', outPath);
end

function createOutputGrid(path, lon, lat, nTimes, product, doi)
ulmo.nc.writeCoordinate(path, 'lon', lon, 'longitude', 'degrees_east', StandardName = 'longitude');
ulmo.nc.writeCoordinate(path, 'lat', lat, 'latitude', 'degrees_north', StandardName = 'latitude');
gridArgs = {'Dimensions', {'lat', numel(lat), 'lon', numel(lon), 'time', nTimes}, ...
    'Datatype', 'single', 'FillValue', single(NaN), 'ChunkSize', [numel(lat), numel(lon), 1], ...
    'DeflateLevel', 4, 'Shuffle', true};
ulmo.nc.createVariable(path, 'ssh', gridArgs{:}, ...
    Attributes = {'long_name', 'geocentric sea level above mean sea level', ...
    'standard_name', 'sea_surface_height_above_mean_sea_level', 'units', 'm', ...
    'ancillary_variables', 'ssh_std'});
ulmo.nc.createVariable(path, 'ssh_std', gridArgs{:}, ...
    Attributes = {'long_name', 'kriging standard error of sea level anomaly', 'units', 'm'});
ncwriteatt(path, '/', 'product_short_name', product);
ncwriteatt(path, '/', 'doi', doi);
ncwriteatt(path, '/', 'gridding_method', 'kriging');
end

function [lon, lat, product, doi] = readInputMetadata(path)
product = ncreadatt(path, '/', 'short_name');
doi = ncreadatt(path, '/', 'DOI');
assert(strcmp(product, 'SEA_SURFACE_HEIGHT_ALT_GRIDS_L4_2SATS_5DAY_6THDEG_V_JPL2205') && ...
    strcmp(doi, '10.5067/SLREF-CDRV3'), 'ULMO:importMeasures:InvalidProduct', ...
    'Unexpected MEaSUREs product in %s.', path);
timeUnits = 'Days since 1985-01-01 00:00:00';
assert(strcmp(ncreadatt(path, 'SLA', 'units'), 'm') && ...
    strcmp(ncreadatt(path, 'SLA_ERR', 'units'), 'm') && ...
    strcmp(ncreadatt(path, 'Longitude', 'units'), 'degrees_east') && ...
    strcmp(ncreadatt(path, 'Latitude', 'units'), 'degrees_north') && ...
    strcmp(ncreadatt(path, 'Time', 'units'), timeUnits) && ...
    strcmp(ncreadatt(path, 'Time_bounds', 'units'), timeUnits), ...
    'ULMO:importMeasures:InvalidUnits', ...
    'Unexpected anomaly, error or coordinate units in %s.', path);

lon = ncread(path, 'Longitude');
lat = ncread(path, 'Latitude');
assert(all(isfinite(lon)) && all(isfinite(lat)) && all(diff(lon) > 0) && all(diff(lat) > 0), ...
    'ULMO:importMeasures:InvalidGrid', 'Invalid grid coordinates in %s.', path);
for name = ["SLA", "SLA_ERR"]
    info = ncinfo(path, name);
    assert(isequal({info.Dimensions.Name}, {'Longitude', 'Latitude', 'Time'}) && ...
        isequal(info.Size, [numel(lon), numel(lat), 1]), ...
        'ULMO:importMeasures:InvalidGrid', 'Invalid %s grid in %s.', name, path);
end
end

function [time, timeBound] = readInputTime(path)
% Use the numeric bounds. The global coverage dates omit the time of day.
offset = double(ncread(path, 'Time'));
bounds = double(ncread(path, 'Time_bounds')).';
assert(isscalar(offset) && isequal(size(bounds), [1, 2]) && all(isfinite(bounds)) && ...
    bounds(1) <= offset && offset < bounds(2), 'ULMO:importMeasures:InvalidTime', ...
    'Expected one timestamp within the bounds in %s.', path);
origin = datetime(1985, 1, 1);
time = origin + days(offset);
timeBound = origin + days(bounds);
assert(timeofday(time) == hours(12) && endsWith(path, string(time, 'yyyyMMddHH') + ".nc"), ...
    'ULMO:importMeasures:InvalidTime', ...
    'Expected a noon timestamp matching the filename in %s.', path);
end

function grid = readInputGrid(path, name)
% ncread applies the source fill value, scale factor and offset.
grid = single(ncread(path, name).');
grid(~isfinite(grid)) = NaN;
end

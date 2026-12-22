%% IMPORTNASASSH - Imports native weekly NASA-SSH anomaly maps into one netCDF file.
% Preserves the native 0.5-degree grid and applies no additional corrections.
% Invalid cells become NaN. Entirely missing maps retain their timestamps.
%
% Syntax
%   outPath = ulmo.ssh.importNasassh(inputFolder)
%   outPath = ulmo.ssh.importNasassh(inputFolder, BeQuiet=true)
%
% Input arguments
%   inputFolder - Folder containing NASA-SSH_alt_ref_simple_grid_v1_YYYYMMDD.nc files.
%   BeQuiet (name-value) - Whether to suppress progress and completion messages.
%       Default value: false.
%
% Output arguments
%   outPath - Path to the aggregate at $IFILES/SSH/NASASSH.nc.
%       Set the IFILES environment variable to the ULMO data directory.
%
% Output file content
%   ssh - Double-precision sea level anomaly relative to DTU21, in metres.
%       Size: (time, lon, lat) in netCDF, (nLat, nLon, nTimes) in MATLAB.
%   lon, lat - Native single-precision longitude and latitude values in degrees.
%   time - Central timestamps in chronological order.
%       Unit: seconds since 2000-01-01 00:00:00 UTC.
%   time_bounds - Source coverage intervals, in the same units as time.
%       Size: (time, bnds) in netCDF, (2, nTimes) in MATLAB.
%   creation_time - File creation time in seconds since 1970-01-01 00:00:00 UTC.
%   Global attributes record the product identifier, DOI, mean sea surface
%   and source mapping parameters (gridding_method).
%
% Notes
%   Each weekly map spans ten days. Adjacent maps share observations.
%   Read central timestamps and coverage intervals with
%   [time, timeBound] = ulmo.nc.readTimeCoordinate(outPath).
%   Read the first map with ncread(outPath, 'ssh', [1 1 1], [Inf Inf 1]).
%   Each call rebuilds the file and replaces the previous file only after
%   all maps and metadata have been written.
%
%   When comparing altimetry products, align the anomaly reference, time span,
%   spatial coverage and averaging procedure. Shared satellite observations
%   limit the independence of the products.
%
% Data sources
%   NASA-SSH reference-mission simple grid, version 1. https://doi.org/10.5067/NSREF-SG0V1
%
% See also
%   ulmo.nc.readTimeCoordinate, ulmo.time.averageTemporal
%
% Created by
%   2026/12/21, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/22, En-Chi Lee (williameclee@gmail.com)

function outPath = importNasassh(inputFolder, options)

arguments (Input)
    inputFolder (1, 1) string {mustBeFolder}
    options.BeQuiet (1, 1) logical = false
end

arguments (Output)
    outPath (1, 1) string
end

root = getenv('IFILES');
assert(~isempty(root), 'ULMO:importNasassh:MissingDataRoot', 'Set IFILES before importing NASA-SSH.');
outFolder = fullfile(root, "SSH");
outPath = fullfile(outFolder, "NASASSH.nc");
assert(~isfolder(outPath), 'ULMO:importNasassh:OutputExists', ...
    'The output path is a folder: %s.', outPath);

prefix = "NASA-SSH_alt_ref_simple_grid_v1_";
files = dir(fullfile(inputFolder, prefix + "*.nc"));
files = files(~[files.isdir]);
assert(~isempty(files), 'ULMO:importNasassh:MissingData', 'No NASA-SSH maps found in %s.', inputFolder);
% The fixed-width date suffix sorts in chronological order.
names = sort(string({files.name}).');
nTimes = numel(names);
time = NaT(nTimes, 1);
timeBound = NaT(nTimes, 2);
first = fullfile(inputFolder, names(1));
lon = ncread(first, 'longitude');
lat = ncread(first, 'latitude');
assert(all(isfinite(lon)) && all(isfinite(lat)) && all(diff(lon) > 0) && all(diff(lat) > 0), ...
    'ULMO:importNasassh:InvalidGrid', 'Expected finite increasing coordinates in %s.', first);
method = ncreadatt(first, '/', 'gridding_method');

if ~isfolder(outFolder)
    mkdir(outFolder);
end
tmpPath = string(tempname(outFolder)) + ".nc";
cleanup = onCleanup(@() deleteTemporaryFile(tmpPath));

createGrid(tmpPath, lon, lat, nTimes, method);
for iTime = 1:nTimes
    path = fullfile(inputFolder, names(iTime));
    [ssh, time(iTime), timeBound(iTime, :)] = readMap(path, lon, lat, method);
    expectedName = prefix + string(time(iTime), 'yyyyMMdd') + ".nc";
    assert(names(iTime) == expectedName && time(iTime) == dateshift(time(iTime), 'start', 'day'), ...
        'ULMO:importNasassh:InvalidTime', 'Central timestamp does not match %s.', path);

    % The raw MATLAB array has longitude first. The aggregate has latitude first.
    ncwrite(tmpPath, 'ssh', ssh.', [1, 1, iTime]);
    if ~options.BeQuiet && mod(iTime, 100) == 0
        fprintf('[ULMO>%s] Imported %d/%d maps.\n', mfilename, iTime, nTimes);
    end
end

ulmo.nc.writeTimeCoordinate(tmpPath, time, timeBound);
ulmo.nc.writeCreationTime(tmpPath);
movefile(tmpPath, outPath, 'f');
if ~options.BeQuiet
    fprintf('[ULMO>%s] Saved %s (%d maps).\n', mfilename, outPath, nTimes);
end
end

%% Subfunctions
function deleteTemporaryFile(path)
if isfile(path)
    delete(path);
end
end

function createGrid(path, lon, lat, nTimes, method)
ulmo.nc.writeCoordinate(path, 'lon', single(lon), 'longitude', 'degrees_east', StandardName = 'longitude');
ulmo.nc.writeCoordinate(path, 'lat', single(lat), 'latitude', 'degrees_north', StandardName = 'latitude');
ulmo.nc.createVariable(path, 'ssh', Dimensions = {'lat', numel(lat), 'lon', numel(lon), 'time', nTimes}, ...
    Datatype = 'double', FillValue = NaN, ChunkSize = [numel(lat), numel(lon), 1], ...
    DeflateLevel = 4, Shuffle = true, ...
    Attributes = {'long_name', 'geocentric sea level above mean sea level', ...
    'standard_name', 'sea_surface_height_above_mean_sea_level', 'units', 'm'});
ncwriteatt(path, '/', 'product_short_name', 'NASA_SSH_REF_SIMPLE_GRID_V1');
ncwriteatt(path, '/', 'doi', '10.5067/NSREF-SG0V1');
ncwriteatt(path, '/', 'mean_sea_surface', 'DTU21');
ncwriteatt(path, '/', 'gridding_method', method);
end

function [ssh, time, timeBound] = readMap(path, lon, lat, method)
assert(strcmp(ncreadatt(path, '/', 'product_short_name'), 'NASA_SSH_REF_SIMPLE_GRID_V1') && ...
    strcmp(ncreadatt(path, '/', 'mean_sea_surface'), 'DTU21') && ...
    strcmp(ncreadatt(path, '/', 'gridding_method'), method), ...
    'ULMO:importNasassh:InvalidProduct', 'Unexpected product, reference surface or gridding method in %s.', path);
assert(strcmp(ncreadatt(path, 'ssha', 'units'), 'm') && ...
    strcmp(ncreadatt(path, 'longitude', 'units'), 'degrees_east') && ...
    strcmp(ncreadatt(path, 'latitude', 'units'), 'degrees_north') && ...
    strcmp(ncreadatt(path, 'time', 'units'), 'seconds since 1990-01-01'), ...
    'ULMO:importNasassh:InvalidUnits', 'Unexpected SSH or coordinate units in %s.', path);
info = ncinfo(path, 'ssha');
assert(isequal({info.Dimensions.Name}, {'longitude', 'latitude'}) && ...
    isequal(info.Size, [numel(lon), numel(lat)]) && ...
    isequal(lon, ncread(path, 'longitude')) && isequal(lat, ncread(path, 'latitude')), ...
    'ULMO:importNasassh:InvalidGrid', 'Inconsistent SSH grid in %s.', path);

time = datetime(1990, 1, 1) + seconds(ncread(path, 'time'));
coverage = [string(ncreadatt(path, '/', 'time_coverage_start')), ...
    string(ncreadatt(path, '/', 'time_coverage_end'))];
timeBound = datetime(coverage, 'InputFormat', "yyyy-MM-dd'T'HH:mm:ss");
assert(isscalar(time) && timeBound(1) <= time && time < timeBound(2), ...
    'ULMO:importNasassh:InvalidTime', 'Expected one central timestamp within the coverage of %s.', path);

ssh = ncread(path, 'ssha');
ssh(~isfinite(ssh) | ssh < ncreadatt(path, 'ssha', 'valid_min') | ...
    ssh > ncreadatt(path, 'ssha', 'valid_max')) = NaN;
end

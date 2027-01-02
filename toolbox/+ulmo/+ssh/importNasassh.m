%% IMPORTNASASSH - Imports native weekly NASA-SSH anomaly maps into one netCDF file.
% Preserves the native 0.5-degree grid and applies no additional corrections.
% Invalid cells become NaN. Entirely missing maps retain their timestamps.
%
% Syntax
%   outPath = ulmo.ssh.importNasassh(inFolder)
%   outPath = ulmo.ssh.importNasassh(inFolder, BeQuiet=true)
%
% Input arguments
%   inFolder - Folder containing NASA-SSH_alt_ref_simple_grid_v1_YYYYMMDD.nc files.
%   BeQuiet (name-value) - Whether to suppress progress and completion messages.
%       Default value: false.
%
% Output arguments
%   outPath - Path to the aggregate at $IFILES/SSH/NASASSH.nc.
%
% Output file content
%   ssh - Sea level anomaly.
%       netCDF size: (nTime, nLon, nLat).
%   lon, lat - Longitude and latitude.
%   time - Central timestamps in chronological order.
%   time_bounds - Source coverage intervals.
%       netCDF size: (nTime, 2).
%   date_created - Global attribute with the cache creation time in ISO 8601 UTC text.
%   Global attributes record the product identifier, DOI, mean sea surface
%   and source mapping parameters (gridding_method).
%
% Notes
%   Each weekly map spans ten days. Adjacent maps share observations.
%
% Data sources
%   NASA-SSH reference-mission simple grid, version 1. https://doi.org/10.5067/NSREF-SG0V1
%
% Created by
%   2026/12/22, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

function outPath = importNasassh(inFolder, options)

arguments (Input)
    inFolder (1, 1) string {mustBeFolder}
    options.BeQuiet (1, 1) logical = false
end

arguments (Output)
    outPath (1, 1) string
end

[inPaths, outPath] = locateInputOutputPaths(inFolder);

[lon, lat, method, validRange] = readInputMetadata(inPaths(1));
nTimes = numel(inPaths);
time = NaT(nTimes, 1);
timeBound = NaT(nTimes, 2);

tmpPath = string(tempname(fileparts(outPath))) + ".nc";
cleanup = onCleanup(@() ulmo.util.deleteFileIfPresent(tmpPath));

createOutputGrid(tmpPath, lon, lat, nTimes, method);

for iFile = 1:nTimes
    [ssh, time(iFile), timeBound(iFile, :)] = readInputGrid(inPaths(iFile), validRange);
    ncwrite(tmpPath, 'ssh', ssh.', [1, 1, iFile]);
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
inFiles = dir(fullfile(inFolder, "NASA-SSH_alt_ref_simple_grid_v1_*.nc"));
inFiles = inFiles(~[inFiles.isdir]);
assert(~isempty(inFiles), 'ULMO:importNasassh:MissingData', ...
    'No raw NASA-SSH files found in %s.', inFolder);

inFiles = sort(string({inFiles.name}).');
inPaths = fullfile(inFolder, inFiles);

outFolder = fullfile(getenv('IFILES'), "SSH");
if ~isfolder(outFolder)
    mkdir(outFolder);
end

outPath = fullfile(outFolder, "NASASSH.nc");
assert(~isfolder(outPath), 'ULMO:importNasassh:OutputExists', ...
    'The output path is a folder: %s.', outPath);
end

function createOutputGrid(path, lon, lat, nTimes, method)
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

function [lon, lat, method, validRange] = readInputMetadata(path)
assert(strcmp(ncreadatt(path, '/', 'product_short_name'), 'NASA_SSH_REF_SIMPLE_GRID_V1') && ...
    strcmp(ncreadatt(path, '/', 'mean_sea_surface'), 'DTU21'), ...
    'ULMO:importNasassh:InvalidProduct', ...
    'Unexpected product or reference surface in %s.', path);
assert(strcmp(ncreadatt(path, 'ssha', 'units'), 'm') && ...
    strcmp(ncreadatt(path, 'longitude', 'units'), 'degrees_east') && ...
    strcmp(ncreadatt(path, 'latitude', 'units'), 'degrees_north') && ...
    strcmp(ncreadatt(path, 'time', 'units'), 'seconds since 1990-01-01'), ...
    'ULMO:importNasassh:InvalidUnits', ...
    'Unexpected SSH or coordinate units in %s.', path);
lon = ncread(path, 'longitude');
lat = ncread(path, 'latitude');
info = ncinfo(path, 'ssha');
assert(isequal({info.Dimensions.Name}, {'longitude', 'latitude'}) && ...
    isequal(info.Size, [numel(lon), numel(lat)]) && ...
    all(isfinite(lon)) && all(isfinite(lat)) && ...
    all(diff(lon) > 0) && all(diff(lat) > 0), ...
    'ULMO:importNasassh:InvalidGrid', ...
    'Invalid SSH grid in %s.', path);
method = ncreadatt(path, '/', 'gridding_method');
validRange = [ncreadatt(path, 'ssha', 'valid_min'), ncreadatt(path, 'ssha', 'valid_max')];
end

function [ssh, time, timeBound] = readInputGrid(path, validRange)
time = datetime(1990, 1, 1) + seconds(ncread(path, 'time'));
coverage = [string(ncreadatt(path, '/', 'time_coverage_start')), ...
    string(ncreadatt(path, '/', 'time_coverage_end'))];
timeBound = datetime(coverage, 'InputFormat', "yyyy-MM-dd'T'HH:mm:ss");
assert(isscalar(time) && timeBound(1) <= time && time < timeBound(2), ...
    'ULMO:importNasassh:InvalidTime', ...
    'Expected one central timestamp within the coverage of %s.', path);
assert(time == dateshift(time, 'start', 'day'), ...
    'ULMO:importNasassh:InvalidTime', ...
    'Expected a central timestamp at midnight in %s.', path);

ssh = ncread(path, 'ssha');
ssh(~isfinite(ssh) | ssh < validRange(1) | ssh > validRange(2)) = NaN;
end

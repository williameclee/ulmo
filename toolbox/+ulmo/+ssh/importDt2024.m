%% IMPORTDT2024 - Imports daily DUACS DT2024 anomaly and formal mapping error maps.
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
%   sla, err_sla - Sea level anomaly and formal mapping error.
%       netCDF size: (nTime, nLat, nLon).
%   longitude, latitude - Longitude and latitude.
%   time - Days since 1950-01-01.
%
% Output arguments
%   outPath - Path to the aggregate at $IFILES/SSH/DT2024.nc.
%
% Output file content
%   ssh, ssh_std - Sea level anomaly and formal mapping error.
%       netCDF size: (nTime, nLon, nLat). MATLAB size: (nLat, nLon, nTime).
%       Both retain the source INT32 packing. The data_type attribute
%       specifies SINGLE precision after decoding.
%   lon, lat - Longitude and latitude.
%   time - Source timestamps.
%   date_created (global attribute) - Cache creation time.
%   Global attributes record the Copernicus Marine dataset and gridding method.
%
% See also
%   ulmo.ssh.ssh2lonlatt
%
% Created by
%   2026/12/23, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

function outPath = importDt2024(inFolder, options)

arguments (Input)
    inFolder (1, 1) string {mustBeFolder}
    options.BeQuiet (1, 1) logical = false
end

arguments (Output)
    outPath (1, 1) string
end

product = "cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D";
[slaPaths, time, slaIdxs] = indexFiles(inFolder, product, "sla");
[errPaths, errTime, errIdxs] = indexFiles(inFolder, product, "err_sla");
assert(isequal(time, errTime), 'ULMO:importDt2024:InvalidTime', ...
    'Anomaly and formal mapping error dates differ.');

outPath = locateOutputPath();

tmpPath = string(tempname(fileparts(outPath))) + ".nc";
cleanup = onCleanup(@() ulmo.util.deleteFileIfPresent(tmpPath));
createOutputGrid(tmpPath, product, time, slaPaths, errPaths);
copyField(tmpPath, "ssh", "sla", slaPaths, slaIdxs, time, options.BeQuiet);
copyField(tmpPath, "ssh_std", "err_sla", errPaths, errIdxs, time, options.BeQuiet);
ulmo.nc.writeCreationTime(tmpPath);

movefile(tmpPath, outPath, 'f');

if ~options.BeQuiet
    fprintf('[ULMO>%s] Saved %s (%d time slices).\n', mfilename, ...
        ulmo.util.formatFileLink(outPath, 'aggregated DT2024 SSH data'), numel(time));
end
end

%% Subfunctions
function outPath = locateOutputPath()
outFolder = fullfile(getenv('IFILES'), "SSH");
if ~isfolder(outFolder)
    mkdir(outFolder);
end
outPath = fullfile(outFolder, "DT2024.nc");
assert(~isfolder(outPath), 'ULMO:importDt2024:OutputExists', ...
    'The output path is a folder: %s.', outPath);
end

function [paths, time, idxs] = indexFiles(folder, product, name)
files = dir(fullfile(folder, product + "_" + name + "_*.nc"));
files = files(~[files.isdir]);
assert(~isempty(files), 'ULMO:importDt2024:MissingData', ...
    'No daily DT2024 %s files found in %s.', name, folder);
paths = fullfile(folder, string({files.name}).');

assert(strcmp(ncreadatt(paths(1), name, 'units'), 'm') && ...
    strcmp(ncreadatt(paths(1), 'longitude', 'units'), 'degrees_east') && ...
    strcmp(ncreadatt(paths(1), 'latitude', 'units'), 'degrees_north') && ...
    strcmp(ncreadatt(paths(1), 'time', 'units'), 'days since 1950-01-01') && ...
    strcmp(ncreadatt(paths(1), 'time', 'calendar'), 'gregorian'), ...
    'ULMO:importDt2024:InvalidUnits', 'Unexpected field or coordinate units in %s.', paths(1));

% Use the time coordinate to index/order the fields
offsets = cell(numel(paths), 1);
for iFile = 1:numel(paths)
    offsets{iFile} = double(ncread(paths(iFile), 'time'));
end
% Map each input slice to its position in the chronological output
[timeOffset, ~, idxs] = unique(vertcat(offsets{:}));
time = datetime(1950, 1, 1) + days(timeOffset);
idxs = mat2cell(idxs, cellfun(@numel, offsets), 1);
end

function [lon, lat] = readGridCoordinates(paths)
lon = ncread(paths(1), 'longitude');
lat = ncread(paths(1), 'latitude');
for iFile = 2:numel(paths)
    path = paths(iFile);
    assert(isequal(ncread(path, 'longitude'), lon) && isequal(ncread(path, 'latitude'), lat), ...
        'ULMO:importDt2024:InvalidGrid', 'Grid differs from the first map in %s.', path);
end
end

function [fillVal, scale] = readPacking(paths, name)
% Raw integers from all files for one field share the output packing
for iFile = 1:numel(paths)
    path = paths(iFile);
    info = ncinfo(path, name);
    fileScale = ncreadatt(path, name, 'scale_factor');

    if iFile == 1
        assert(isequal({info.Dimensions.Name}, {'longitude', 'latitude', 'time'}), ...
            'ULMO:importDt2024:InvalidGrid', ...
            'Unexpected dimension order in %s.', path);
        fillVal = info.FillValue;
        scale = fileScale;
    end

    assert(strcmp(info.Datatype, 'int32') && isequal(info.FillValue, fillVal) && ...
        isequal(fileScale, scale) && ~ismember('add_offset', {info.Attributes.Name}), ...
        'ULMO:importDt2024:InvalidPacking', ...
        'Unexpected or inconsistent packing in %s.', path);
end
end

function createOutputGrid(path, product, time, slaPaths, errPaths)
% Check both fields before copying any maps
[lon, lat] = readGridCoordinates([slaPaths; errPaths]);
[slaFill, slaScale] = readPacking(slaPaths, "sla");
[errFill, errScale] = readPacking(errPaths, "err_sla");

ulmo.nc.writeCoordinate(path, 'lon', lon, 'longitude', 'degrees_east', StandardName = 'longitude');
ulmo.nc.writeCoordinate(path, 'lat', lat, 'latitude', 'degrees_north', StandardName = 'latitude');
ulmo.nc.writeTimeCoordinate(path, time);
nLat = numel(lat);
nLon = numel(lon);
args = {'Dimensions', {'lat', nLat, 'lon', nLon, 'time', numel(time)}, ...
    'Datatype', 'int32', 'ChunkSize', [nLat, nLon, 1], 'DeflateLevel', 4, 'Shuffle', true};
ulmo.nc.createVariable(path, 'ssh', args{:}, FillValue = slaFill, ...
    Attributes = {'long_name', 'geocentric sea level above mean sea level', ...
    'standard_name', 'sea_surface_height_above_mean_sea_level', 'units', 'm', ...
    'ancillary_variables', 'ssh_std', 'scale_factor', slaScale, 'data_type', 'single'});
ulmo.nc.createVariable(path, 'ssh_std', args{:}, FillValue = errFill, ...
    Attributes = {'long_name', 'formal mapping error of sea level anomaly', ...
    'units', 'm', 'scale_factor', errScale, 'data_type', 'single'});
ncwriteatt(path, '/', 'product_short_name', char(product));
ncwriteatt(path, '/', 'gridding_method', 'MIOST');
end

function copyField(path, name, sourceName, paths, timeIdxs, time, beQuiet)
% Low-level copy that bypasses resolving type, fill value, scale, etc
outId = netcdf.open(path, 'WRITE');
closeOutput = onCleanup(@() netcdf.close(outId));
outVar = netcdf.inqVarID(outId, name);
[~, nLat] = netcdf.inqDim(outId, netcdf.inqDimID(outId, 'lat'));
[~, nLon] = netcdf.inqDim(outId, netcdf.inqDimID(outId, 'lon'));

written = false(size(time));
for iFile = 1:numel(paths)
    inId = netcdf.open(paths(iFile), 'NOWRITE');
    closeInput = onCleanup(@() netcdf.close(inId));
    inVar = netcdf.inqVarID(inId, sourceName);
    idxs = timeIdxs{iFile};

    % Copy one time slice at a time
    for iTimeInInfile = 1:numel(idxs)
        iTime = idxs(iTimeInInfile);
        slice = netcdf.getVar(inId, inVar, [0, 0, iTimeInInfile - 1], [nLon, nLat, 1]).';
        start = [0, 0, iTime - 1];

        if written(iTime) % In case there are duplicate records across files
            assert(isequal(slice, netcdf.getVar(outId, outVar, start, [nLat, nLon, 1])), ...
                'ULMO:importDt2024:ConflictingMaps', ...
                'Conflicting %s maps for %s in %s.', ...
                sourceName, string(time(iTime)), paths(iFile));
        else
            netcdf.putVar(outId, outVar, start, [nLat, nLon, 1], slice);
            written(iTime) = true;
        end
        if ~beQuiet && (mod(iTimeInInfile, 365) == 0 || iTimeInInfile == numel(idxs))
            fprintf('[ULMO>%s] %s file %d/%d, map %d/%d.\n', ...
                mfilename, sourceName, iFile, numel(paths), iTimeInInfile, numel(idxs));
        end
    end
    clear closeInput
end

% Report pending write errors before the temporary file can replace the cache
netcdf.sync(outId);
end

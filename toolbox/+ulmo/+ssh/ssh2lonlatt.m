%% SSH2LONLATT - Reads and resamples SSH from netCDF grids.
%
% Syntax
%   [ssh, sshStd, time, lon, lat, timeInfo] = ulmo.ssh.ssh2lonlatt()
%   [ssh, ~, time] = ulmo.ssh.ssh2lonlatt("NASASSH", timelim, TimeStep="midmonth")
%   [ssh, ~, time, ~, ~, timeInfo] = ulmo.ssh.ssh2lonlatt(product, timelim, TimeStep="GRACE")
%
% Input arguments
%   product (optional) - SSH product name.
%       Default product: "NASASSH".
%   timelim (optional) - Inclusive limits on output timestamps or epoch midpoints.
%       Default range: [] (full record).
%   TimeStep (name-value) - A positive number of days, duration, "midmonth" or "GRACE".
%       "midmonth" averages calendar months. "GRACE" averages over solution
%       epochs using the CSR RL06.3 degree-60 reference files.
%       Default interval: [] (native timestamps, also selected by "").
%   MeshSize (name-value) - Grid size or [size, longitudeCentre].
%       Unit: degrees.
%       Default size: [] (native grid, or 1/6 degree when only LonOrigin is set).
%   LonOrigin (name-value) - Longitude at the centre of the output grid in degrees.
%       Default centre: 180 degrees when a grid size is supplied.
%   Interpolation (name-value) - Spatial and fixed-step temporal interpolation method.
%       "mean" uses consecutive fixed-step windows and linear spatial interpolation.
%       Default method: "linear".
%   OutputFormat (name-value) - Grid order, "meshgrid" or "ndgrid".
%       Default format: "meshgrid".
%   TimeFormat (name-value) - Representation of time, "datetime" or "datenum".
%       timeInfo.timeBound always contains datetimes.
%       Default format: "datetime".
%   Unit (name-value) - SSH unit, "m" or "mm". Default unit: "m".
%   ForceNew (name-value) - Whether to rebuild a derived grid from the native file.
%       Default value: false.
%   SaveData (name-value) - Whether to cache the resampled full record.
%       Default value: true.
%   BeQuiet (name-value) - Use false for all messages, 0.5 for file messages
%       and true for silence. Default value: 0.5.
%   CallChain (name-value) - Calling functions for log messages. Default value: {}.
%
% Output arguments
%   ssh - Sea surface height anomalies.
%       Size: (nLat, nLon, nTime) for "meshgrid", (nLon, nLat, nTime) for "ndgrid".
%   sshStd - Uncertainties.
%       Temporal means use the root mean square of the contributing uncertainties.
%   time - Output timestamps.
%       Size: (nTime, 1).
%   lon, lat - Longitude and latitude in degrees. For "meshgrid", lon is a row
%       and lat a column. For "ndgrid", lon is a column and lat a row.
%   timeInfo - Scalar structure describing the selected grids.
%   timeInfo.timeBound - Native coverage bounds or averaging intervals.
%       Each row contains the start and exclusive end for one selected timestamp.
%       Size: (nTime, 2), or NaT(0, 2) for temporal interpolation or missing bounds.
%   timeInfo.isTimeMean - Whether the grids represent temporal means.
%       True for computed means and false for temporal interpolation.
%       At native timestamps, the source ssh variable must declare "time: mean"
%       in cell_methods for this flag to be true.
%
% Input files
%   IFILES/SSH/<product>.nc
%   ssh - Sea level anomalies.
%       Unit: metres.
%       netCDF size: (nTime, nLon, nLat).
%   ssh_std (optional) - Sea level anomaly uncertainties.
%       Unit and size: same as ssh.
%   time - Central timestamps.
%       Unit: seconds since 2000-01-01 00:00:00 UTC.
%   time_bounds (optional) - Native coverage intervals.
%       Unit: Same as time.
%       netCDF size: (nTime, 2).
%   lon, lat - Longitude and latitude coordinate.
%       Unit: degrees east and north.
%
% Output files
%   IFILES/SSH/<product>[-<timeConfig>][-H<gridSize>O<lonOrigin>_<method>].nc
%   Resampled netCDF grids use the input layout and units.
%   date_created - Global attribute with the cache creation time in ISO 8601 UTC text.
%
% Notes
%   Temporal processing (interpolation or averaging) happens before spatial interpolation.
%   NASA-SSH uses double precision. MEaSUREs and DT2024 use single precision.
%
% Data sources
%   See individual dataset import functions.
%
% See also
%   ulmo.ssh.ssh2slept
%
% Created by
%   2025/05/19, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/26, En-Chi Lee (williameclee@gmail.com)

function [ssh, sshStd, time, lon, lat, timeInfo] = ssh2lonlatt(product, timelim, options)
    arguments (Input)
        product (1, 1) ulmo.ssh.SSHProduct = "NASASSH"
        timelim {mustBeTimeRange} = []
        options.TimeStep {mustBeTimeStep} = []
        options.MeshSize = []
        options.LonOrigin {mustBeFinite, mustBeReal} = []
        options.Interpolation (1, 1) string = "linear"
        options.TimeFormat (1, :) DateFormat = "datetime"
        options.OutputFormat (1, :) MeshFormat = "meshgrid"
        options.Unit (1, 1) string {mustBeMember(options.Unit, ["mm", "m"])} = "m"
        options.ForceNew (1, 1) logical = false
        options.BeQuiet (1, 1) {mustBeNumericOrLogical} = 0.5
        options.SaveData (1, 1) logical = true
        options.CallChain cell = {}
    end

    arguments (Output)
        ssh (:, :, :) {mustBeReal}
        sshStd (:, :, :) {mustBeReal}
        time (:, 1)
        lon (:, :) {mustBeReal, mustBeVector}
        lat (:, :) {mustBeReal, mustBeVector}
        timeInfo (1, 1) struct
    end

    options.CallChain = [options.CallChain, {['ulmo.ssh.', mfilename]}];

    % Resolve spatial interpolation configurations
    [gridSize, lonOrigin] = ulmo.grid.resolveGridSpecs(options.MeshSize, options.LonOrigin);
    if isempty(gridSize) && ~isempty(lonOrigin)
        gridSize = 1/6;
    elseif ~isempty(gridSize) && isempty(lonOrigin)
        lonOrigin = 180;
    end
    isNativeSpace = isempty(gridSize);

    % Resolve temporal interpolation configurations
    [stepSize, method, useMean, timeConfig] = normalisetimeconfig(...
        options.TimeStep, options.Interpolation);
    spatialMethod = method;
    if method == "mean"
        spatialMethod = "linear";
    end
    isNativeTime = isempty(stepSize);

    [inPath, outPath] = locateCachePaths(product, timeConfig, gridSize, lonOrigin, spatialMethod);

    isNative = isNativeTime && isNativeSpace;

    reqVars = ["ssh", "time", "lon", "lat"];
    readBounds = nargout >= 6 && (isNativeTime || useMean);

    outCacheHit = ~options.ForceNew && ulmo.nc.hasVariables(outPath, reqVars) && ...
        ~isNative;

    if outCacheHit && readBounds && ~ulmo.nc.hasVariables(outPath, "time_bounds")
        % Computed means always have bounds
        % Spatial-only grids inherit native bounds when available.
        outCacheHit = ~useMean && ~ulmo.nc.hasVariables(inPath, "time_bounds");
    end

    if ~outCacheHit
        assert(isfile(inPath), 'ULMO:InputDataNotFound', 'Input data not found at %s.', inPath);
        assert(ulmo.nc.hasVariables(inPath, reqVars), 'ULMO:InputDataIncomplete', ...
            'Input data at %s must contain %s.', inPath, strjoin(reqVars, ', '));
    end

    % A spatial-only cache retains the cell method of its native grid
    isTimeMean = useMean;
    if isNative || outCacheHit
        [ssh, sshStd, time, lon, lat, timeBound] = readGrid(...
            outPath, timelim, readBounds, options.BeQuiet, options.CallChain);
        if nargout >= 6 && isNativeTime
            isTimeMean = usesTimeMean(outPath);
        end
    else
        [ssh, sshStd, time, lon, lat, timeBound] = processGridTime(...
            inPath, stepSize, method, useMean);
        if ~isNativeSpace
            [ssh, sshStd, lon, lat] = interpolateGrid(...
                ssh, sshStd, lon, lat, gridSize, lonOrigin, spatialMethod);
        end

        if isNativeTime && (options.SaveData || nargout >= 6)
            isTimeMean = usesTimeMean(inPath);
        end

        if options.SaveData
            saveGrid(outPath, ssh, sshStd, time, timeBound, lon, lat, isTimeMean);
            if options.BeQuiet <= 0.5
                fprintf('[ULMO>%s] Saved %s.\n', ...
                    callchaintext(options.CallChain), filehref(outPath, 'SSH grid'));
            end
        end

        if ~isempty(timelim)
            [time, idxs] = ulmo.time.selectTimeRange(time, timelim, AllowEmpty = false);
            if ~isempty(timeBound)
                timeBound = timeBound(idxs, :);
            end
            ssh = ssh(:, :, idxs);
            if ~isempty(sshStd)
                sshStd = sshStd(:, :, idxs);
            end
        end
    end

    if nargout >= 6
        timeInfo = struct('timeBound', timeBound, 'isTimeMean', isTimeMean);
    end

    if options.OutputFormat == MeshFormat.ndgrid
        lat = lat.';
        ssh = permute(ssh, [2, 1, 3]);
        sshStd = permute(sshStd, [2, 1, 3]);
    else
        lon = lon.';
    end

    if options.Unit == "mm"
        ssh = ssh * 1000;
        sshStd = sshStd * 1000;
    end

    if nargout == 0
        plotsealeveltseries(time, ssh, lon, lat, product, char(options.Unit), 'Global mean sea surface height');
    elseif options.TimeFormat == DateFormat.datenum
        time = datenum(time); %#ok<DATNM>
    end
end

%% Subfunctions
function [inPath, outPath] = locateCachePaths(...
    product, timeConfig, gridSize, lonOrigin, method)
dataFolder = fullfile(getenv("IFILES"), "SSH");
inPath = fullfile(dataFolder, sprintf('%s.nc', char(product)));

stem = char(product);
if ~strcmp(timeConfig, 'Tnative')
    stem = [stem, '-', timeConfig];
end
if ~isempty(gridSize)
    stem = sprintf('%s-H%sO%s_%s', stem, ...
        num2filename(gridSize), num2filename(lonOrigin), method);
end

outPath = fullfile(dataFolder, sprintf('%s.nc', stem));
end

function [ssh, sshStd, time, lon, lat, timeBound] = readGrid(...
    path, timeRange, readBounds, beQuiet, callChain)
time = ulmo.nc.readTimeCoordinate(path);
[time, idxs] = ulmo.time.selectTimeRange(time, timeRange, AllowEmpty = false);
timeBound = NaT(0, 2);
if readBounds && ulmo.nc.hasVariables(path, "time_bounds")
    timeBound = ulmo.nc.readTimeBound(path, idxs(1), numel(idxs));
end
lon = ncread(path, 'lon');
lat = ncread(path, 'lat');

start = [1, 1, idxs(1)];
count = [numel(lat), numel(lon), numel(idxs)];
ssh = ulmo.nc.readVariable(path, 'ssh', start, count);
sshStd = [];
if ulmo.nc.hasVariables(path, "ssh_std")
    sshStd = ulmo.nc.readVariable(path, 'ssh_std', start, count);
end

if beQuiet <= 0.5
    fprintf('[ULMO>%s] Loaded %s.\n', ...
        callchaintext(callChain), filehref(path, 'SSH grid'));
end
end

function [ssh, sshStd, time, lon, lat, timeBound] = processGridTime(...
    inPath, timeStep, method, useMean)
if isempty(timeStep)
    [ssh, sshStd, time, lon, lat, timeBound] = readGrid(inPath, [], true, true, {});
    return
end

lon = ncread(inPath, 'lon');
lat = ncread(inPath, 'lat');
inTime = ulmo.nc.readTimeCoordinate(inPath);
sshStd = [];
hasStd = ulmo.nc.hasVariables(inPath, "ssh_std");

% Interpolation
if ~useMean
    timeBound = NaT(0, 2);
    [ssh, time] = interptemporal(inTime, ulmo.nc.readVariable(inPath, 'ssh'), ...
        timeStep, method, BeQuiet = true);
    time = time(:);
    if hasStd
        sshStd = interptemporal(inTime, ulmo.nc.readVariable(inPath, 'ssh_std'), ...
            timeStep, method, BeQuiet = true);
    end
    return
end

% Temporal averaging
timeBound = ulmo.time.buildEpochBounds(inTime, timeStep, []);
assert(~isempty(timeBound), 'ULMO:ssh2lonlatt:EmptyTimeSelection', ...
    'The native record contains no averaging epochs for the requested TimeStep.');
time = timeBound(:, 1) + (timeBound(:, 2) - timeBound(:, 1)) / 2;
sshType = resolveType(inPath, 'ssh');
stdType = "";
if hasStd
    stdType = resolveType(inPath, 'ssh_std');
end

% Average one epoch at a time, then load only the resulting grids.
path = [tempname, '.nc'];
cleanup = onCleanup(@() deletefileifpresent(path));
createOutputGrid(path, lon, lat, time, timeBound, sshType, stdType, useMean);

ulmo.time.averageTemporalToFile(inPath, 'ssh', path, 'ssh', inTime, timeBound);
if hasStd
    ulmo.time.averageTemporalToFile(inPath, 'ssh_std', path, 'ssh_std', inTime, timeBound, Method = "rms");
end

ssh = ulmo.nc.readVariable(path, 'ssh');
if hasStd
    sshStd = ulmo.nc.readVariable(path, 'ssh_std');
end
end

function [ssh, sshStd, lon, lat] = interpolateGrid(ssh, sshStd, inLon, inLat, spacing, centre, method)
% Double coordinates preserve double-precision anomalies
% For cubic interpolation, promoting rounded 1/6-degree centres can make interp2 switch to a spline
if method ~= "cubic" || (isuniform(double(inLon)) && isuniform(double(inLat)))
    inLon = double(inLon);
    inLat = double(inLat);
end

[ssh, lon, lat] = ulmo.grid.interpSpatial(inLon, inLat, ssh, spacing, centre, method);
if ~isempty(sshStd)
    sshStd = ulmo.grid.interpSpatial(inLon, inLat, sshStd, spacing, centre, method);
end
lat = lat(:);
end

function isMean = usesTimeMean(path)
isMean = false;

attrs = ncinfo(path, 'ssh').Attributes;
if isempty(attrs)
    return
end

method = attrs(strcmp({attrs.Name}, 'cell_methods'));
isMean = ~isempty(method) && ~isempty(regexp(method.Value, '(^|\s)time:\s*mean(\s|$)', 'once'));
end

function saveGrid(outPath, ssh, sshStd, time, timeBound, lon, lat, isTimeMean)
assert(~isfolder(outPath), 'ULMO:ssh2lonlatt:OutputExists', ...
    'A folder occupies the SSH cache path %s.', outPath);
path = [tempname(fileparts(outPath)), '.nc'];
cleanup = onCleanup(@() deletefileifpresent(path));

stdType = "";
if ~isempty(sshStd)
    stdType = class(sshStd);
end
createOutputGrid(path, lon, lat, time, timeBound, class(ssh), stdType, isTimeMean);

ncwrite(path, 'ssh', ssh);
if ~isempty(sshStd)
    ncwrite(path, 'ssh_std', sshStd);
end
ulmo.nc.writeCreationTime(path);

movefile(path, outPath, 'f');
end

function dataType = resolveType(path, name)
% Resolve the decoded floating-point precision without reading variable values.
info = ncinfo(path, name);
attrs = info.Attributes;
packing = [];
if ~isempty(attrs)
    declared = attrs(strcmp({attrs.Name}, 'data_type'));
    if ~isempty(declared) && ismember(string(declared.Value), ["single", "double"])
        dataType = string(declared.Value);
        return
    end
    packing = attrs(ismember({attrs.Name}, {'scale_factor', 'add_offset'}));
end

dataType = "double";
if isempty(packing)
    if strcmp(info.Datatype, 'single')
        dataType = "single";
    end
elseif ismember(info.Datatype, ["int8", "uint8", "int16", "uint16"]) && ...
        all(arrayfun(@(attr) isa(attr.Value, 'single'), packing))
    dataType = "single";
end
end

function createOutputGrid(path, lon, lat, time, timeBound, sshType, stdType, isTimeMean)
ulmo.nc.writeTimeCoordinate(path, time, timeBound);
ulmo.nc.writeCoordinate(path, 'lon', lon, 'longitude', 'degrees_east', StandardName = 'longitude');
ulmo.nc.writeCoordinate(path, 'lat', lat, 'latitude', 'degrees_north', StandardName = 'latitude');

gridArgs = {'Dimensions', {'lat', numel(lat), 'lon', numel(lon), 'time', numel(time)}, ...
    'ChunkSize', [numel(lat), numel(lon), 1], 'DeflateLevel', 4, 'Shuffle', true};
attributes = {'units', 'm', 'long_name', 'geocentric sea level above mean sea level', ...
    'standard_name', 'sea_surface_height_above_mean_sea_level'};
if isTimeMean
    attributes(end + (1:2)) = {'cell_methods', 'time: mean'};
end
ulmo.nc.createVariable(path, 'ssh', gridArgs{:}, Datatype = sshType, FillValue = nan(sshType), ...
    Attributes = attributes);
if stdType ~= ""
    ulmo.nc.createVariable(path, 'ssh_std', gridArgs{:}, Datatype = stdType, FillValue = nan(stdType), ...
        Attributes = {'units', 'm', 'long_name', 'standard deviation of geocentric sea level above mean sea level'});
end
end

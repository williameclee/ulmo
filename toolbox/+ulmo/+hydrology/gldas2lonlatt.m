%% GLDAS2LONLATT - Reads GLDAS surface load on a longitude-latitude grid.
%
% Syntax
%   [gldas, gldasSigma, dates, lon, lat] = ulmo.hydrology.gldas2lonlatt()
%   [gldas, gldasSigma, dates, lon, lat] = ulmo.hydrology.gldas2lonlatt(product, timelim)
%   [gldas, gldasSigma, dates, lon, lat] = ulmo.hydrology.gldas2lonlatt(__, "Name", value)
%
% Input arguments
%   product (optional) - GLDAS product identifier.
%       Default product: "NOAH21" (monthly 1-degree Noah 2.1).
%   timelim (optional) - Inclusive datetime or datenum limits on output midpoints.
%       Default range: [] (full record).
%   TimeStep (name-value) - "GRACE" for CSR RL06 degree-60 epochs including
%       synthetic gaps, [] or "midmonth" for available native months, or
%       a positive number of days or duration for fixed steps.
%       Default schedule: "GRACE".
%   Interpolation (name-value) - "linear" or "mean" for fixed steps.
%       GRACE and fixed-step means weight monthly grids by overlap duration.
%       A window with incomplete coverage retains its midpoint and an all-NaN grid.
%       Default method: "linear".
%   Component (name-value) - "soil" (four layers), "canopy", "snow" or their sum.
%       Default component: "total".
%   MeshSize (name-value) - Grid spacing in degrees or [spacing, longitudeCentre].
%       Default spacing: [] (1 degree with LonOrigin alone).
%   LonOrigin (name-value) - Longitude at the centre of the grid in degrees east.
%       Default centre: [] (180 degrees with spacing alone).
%       Leave both options empty for native cell centres. Resampling is linear.
%   OutputFormat (name-value) - "meshgrid" or "ndgrid".
%       Default layout: "meshgrid".
%   ForceNew (name-value) - Whether to recompute the requested grids.
%       Default flag: false.
%   SaveData (name-value) - Whether to save processed grids. Cache reads
%       remain available when saving is disabled.
%       Default flag: true.
%   BeQuiet (name-value) - Whether to suppress messages. Use false for all
%       messages, 0.5 for cache reads and writes, or true for none.
%       Default level: 0.5.
%   CallChain (name-value) - Calling function names for diagnostic messages.
%       Default chain: {}.
%
% Output arguments
%   gldas - Absolute surface load with NaN for missing cells.
%       Size: (nLat, nLon, nTimes) for meshgrid or (nLon, nLat, nTimes) for ndgrid.
%       Unit: kg/m^2.
%   gldasSigma - Empty because Noah supplies no uncertainty grids.
%   dates - Column of epoch midpoints as datetime values.
%   lon - Longitude in degrees east, a row for meshgrid or a column for ndgrid.
%   lat - Latitude in degrees north, a column for meshgrid or a row for ndgrid.
%
% Data sources
%   Monthly NetCDF files in GLDASDATA/NOAH21 or, when GLDASDATA is unset,
%   IFILES/GLDAS/GLDAS2.1/NOAH21. If IFILES is unset, both the fallback
%   and cache paths are relative to the current folder. GRACE averaging uses graceepochs.
%
% Output file content
%   The netCDF-4 cache under IFILES/GLDAS/<product> holds the full record.
%   land_load - Absolute surface load for the selected product and component.
%       Size: (time, lon, lat).
%       Unit: kg/m^2.
%   lon, lat - Longitude and latitude.
%   time - Epoch midpoints or interpolation times.
%       Unit: seconds since 2000-01-01 00:00:00.
%   time_bounds - Start and exclusive end of each mean, including incomplete
%       windows.
%       Omitted for linearly interpolated samples.
%       Size: (time, 2).
%   creation_date - UTC time when the cache was written.
%       Size: scalar.
%       Unit: seconds since 1970-01-01 00:00:00 UTC.
%
% See also
%   graceepochs, interpSpatial
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function [gldas, gldasSigma, time, lon, lat] = gldas2lonlatt(product, timelim, options)

arguments (Input)
    product (1, 1) ulmo.hydrology.GLDASProduct = "NOAH21"
    timelim {mustBeTimeRange} = []
    options.TimeStep {mustBeTimeStep} = "GRACE"
    options.Interpolation (1, 1) string ...
        {mustBeMember(options.Interpolation, ["linear", "mean"])} = "linear"
    options.Component (1, 1) string ...
        {mustBeMember(options.Component, ["total", "soil", "canopy", "snow"])} = "total"
    options.MeshSize = []
    options.LonOrigin = []
    options.OutputFormat (1, 1) MeshFormat = "meshgrid"
    options.ForceNew (1, 1) logical = false
    options.SaveData (1, 1) logical = true
    options.BeQuiet (1, 1) {mustBeNumericOrLogical} = 0.5
    options.CallChain cell = {}
end

[meshSize, lonOrigin] = resolveGridSpatialConfig(options.MeshSize, options.LonOrigin);
% Noah already supplies monthly means, so both requests share the native cache.
if strcmpi(options.TimeStep, 'midmonth')
    options.TimeStep = [];
end
[~, ~, ~, timeConfig] = normalisetimeconfig(options.TimeStep, options.Interpolation);
outPath = getOutputPath(product, options.Component, timeConfig, meshSize, lonOrigin);
callChain = [options.CallChain, {'ulmo.hydrology.gldas2lonlatt'}];

if ~options.ForceNew && isfile(outPath) && hasGridVariables(outPath)
    if options.BeQuiet <= 0.5
        fprintf('[ULMO>%s] Loading %s\n', callchaintext(callChain), filehref(outPath, char(product)));
    end
    lon = ncread(outPath, 'lon');
    lat = ncread(outPath, 'lat').';
    time = datetime(2000, 1, 1) + seconds(ncread(outPath, 'time'));
    [time, idxs] = selectTimes(time, timelim);
    % The selected epochs are contiguous in the chronological record.
    if isempty(idxs)
        gldas = zeros(numel(lat), numel(lon), 0);
    else
        start = [1, 1, idxs(1)];
        count = [numel(lat), numel(lon), numel(idxs)];
        gldas = ncread(outPath, 'land_load', start, count);
    end
    latFirst = true;
else
    inPaths = locateRawGldasFiles(product);
    [gldas, monthlyTimeBound, time, lon, lat] = readGldas(inPaths, options.Component);
    [gldas, time, timeBound] = processGldasTime(gldas, time, monthlyTimeBound, ...
        TimeStep = options.TimeStep, Interpolation = options.Interpolation);
    if ~isempty(meshSize)
        [gldas, lon, lat] = interpSpatial(lon, lat, gldas, meshSize, lonOrigin);
    end

    if options.SaveData
        saveGridCache(outPath, gldas, time, timeBound, lon, lat, product, options.Component);
        if options.BeQuiet <= 0.5
            fprintf('[ULMO>%s] Saved %s\n', callchaintext(callChain), filehref(outPath, char(product)));
        end
    end

    if ~isempty(timelim)
        [time, idxs] = selectTimes(time, timelim);
        gldas = gldas(:, :, idxs);
    end
    latFirst = false;
end

% The cache already has meshgrid order in MATLAB. Fresh grids have ndgrid order.
useMeshgrid = options.OutputFormat == MeshFormat.meshgrid;
if latFirst ~= useMeshgrid
    gldas = permute(gldas, [2, 1, 3]);
end
if useMeshgrid
    lon = lon.';
    lat = lat.';
end
gldasSigma = [];
end

%% Subfunctions
function outPath = getOutputPath(product, component, timeConfig, meshSize, lonOrigin)
root = getenv('IFILES');

spatialConfig = '';
if ~isempty(meshSize)
    spatialConfig = sprintf('-H%.17gO%.17g', meshSize, lonOrigin);
end
outFile = sprintf('%s-%s-%s%s.nc', char(product), component, timeConfig, spatialConfig);
outPath = fullfile(root, 'GLDAS', char(product), outFile);
end

function [time, idxs] = selectTimes(time, timeRange)
if isempty(timeRange)
    idxs = (1:numel(time)).';
else
    if isnumeric(timeRange)
        timeRange = datetime(timeRange, 'ConvertFrom', 'datenum');
    end
    idxs = find(time >= timeRange(1) & time <= timeRange(2));
    time = time(idxs, :);
end
end

function complete = hasGridVariables(path)
info = ncinfo(path);
complete = all(ismember({'land_load', 'time', 'lon', 'lat'}, {info.Variables.Name}));
end

function saveGridCache(path, gldas, dates, timeBound, lon, lat, product, component)
folder = fileparts(path);
if ~isfolder(folder)
    mkdir(folder);
end
tmpPath = [tempname(folder), '.nc'];
cleanup = onCleanup(@() deletefileifpresent(tmpPath));

origin = datetime(2000, 1, 1);
writeCoordinate(tmpPath, 'lon', lon, 'longitude', 'degrees_east');
writeCoordinate(tmpPath, 'lat', lat, 'latitude', 'degrees_north');
writeCoordinate(tmpPath, 'time', seconds(dates - origin), 'time', 'seconds since 2000-01-01 00:00:00');
ncwriteatt(tmpPath, 'time', 'calendar', 'proleptic_gregorian');
ncwriteatt(tmpPath, '/', 'product', char(product));
ncwriteatt(tmpPath, '/', 'component', char(component));

% MATLAB writes (lat, lon, time). Chunk by epoch for time-range reads.
nLat = numel(lat);
nLon = numel(lon);
nTimes = numel(dates);
nccreate(tmpPath, 'land_load', 'Dimensions', {'lat', nLat, 'lon', nLon, 'time', nTimes}, ...
    'Datatype', 'double', 'FillValue', NaN, 'ChunkSize', [nLat, nLon, 1], ...
    'DeflateLevel', 4, 'Shuffle', true);
ncwriteatt(tmpPath, 'land_load', 'long_name', 'water mass per unit area over land');
ncwriteatt(tmpPath, 'land_load', 'units', 'kg m-2');
if ~isempty(timeBound)
    nccreate(tmpPath, 'time_bounds', 'Dimensions', {'bnds', 2, 'time', nTimes}, 'Datatype', 'double');
    ncwrite(tmpPath, 'time_bounds', seconds(timeBound - origin).');
    ncwriteatt(tmpPath, 'time_bounds', 'long_name', 'epoch bounds');
    ncwriteatt(tmpPath, 'time', 'bounds', 'time_bounds');
    ncwriteatt(tmpPath, 'land_load', 'cell_methods', 'time: mean');
end
ncwrite(tmpPath, 'land_load', permute(gldas, [2, 1, 3]));

nccreate(tmpPath, 'creation_date', 'Datatype', 'double');
ncwrite(tmpPath, 'creation_date', posixtime(datetime('now', 'TimeZone', 'UTC')));
ncwriteatt(tmpPath, 'creation_date', 'long_name', 'cache creation time');
ncwriteatt(tmpPath, 'creation_date', 'units', 'seconds since 1970-01-01 00:00:00 UTC');
movefile(tmpPath, path, 'f');
end

function writeCoordinate(path, name, values, longName, units)
nccreate(path, name, 'Dimensions', {name, numel(values)}, 'Datatype', 'double', 'Format', 'netcdf4');
ncwrite(path, name, values(:));
ncwriteatt(path, name, 'long_name', longName);
ncwriteatt(path, name, 'standard_name', longName);
ncwriteatt(path, name, 'units', units);
end

%% GLDAS2LONLATT - Reads GLDAS surface load on a longitude-latitude grid.
%
% Syntax
%   [gldas, gldasSigma, time, lon, lat] = ulmo.hydrology.gldas2lonlatt()
%   [gldas, gldasSigma, time, lon, lat] = ulmo.hydrology.gldas2lonlatt(product, timelim)
%   [gldas, gldasSigma, time, lon, lat, timeBound] = ulmo.hydrology.gldas2lonlatt(__, "Name", value)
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
%   time - Epoch midpoints or interpolation times as datetime values.
%       Size: (nTimes, 1).
%   lon - Longitude in degrees east, a row for meshgrid or a column for ndgrid.
%   lat - Latitude in degrees north, a column for meshgrid or a row for ndgrid.
%   timeBound - Start and exclusive end of each selected mean as datetimes.
%       Size: (nTimes, 2) for means or (0, 2) for linear interpolation.
%
% Data sources
%   Monthly NetCDF files in GLDASDATA/NOAH21 or, when GLDASDATA is unset,
%   IFILES/GLDAS/GLDAS2.1/NOAH21. If IFILES is unset, both the fallback
%   and cache paths are relative to the current folder. GRACE averaging uses graceepochs.
%
% Output file content
%   The netCDF-4 cache under IFILES/GLDAS/<product> holds the full record.
%   gldas_load - Absolute surface load for the selected product and component.
%       Size: (time, lon, lat).
%       Unit: kg/m^2.
%   lon, lat - Longitude and latitude.
%   time - Epoch midpoints or interpolation times.
%       Unit: seconds since 2000-01-01 00:00:00.
%   time_bounds - Start and exclusive end of each mean, including incomplete
%       windows.
%       Omitted for linearly interpolated samples.
%       Size: (time, 2).
%   creation_time - UTC time when the cache was written.
%       Unit: seconds since 1970-01-01 00:00:00 UTC.
%
% See also
%   graceepochs, ulmo.grid.resolveGridSpecs, ulmo.grid.interpSpatial
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

function [gldas, gldasSigma, time, lon, lat, timeBound] = gldas2lonlatt(product, timelim, options)

arguments (Input)
    product (1, 1) ulmo.hydrology.GLDASProduct = "NOAH21"
    timelim {mustBeTimeRange} = []
    options.TimeStep {mustBeTimeStep} = "GRACE"
    options.Interpolation (1, 1) string ...
        {mustBeMember(options.Interpolation, ["linear", "mean"])} = "linear"
    options.Component (1, 1) string ...
        {mustBeMember(options.Component, ["total", "soil", "canopy", "snow"])} = "total"
    options.MeshSize {mustBeFinite} = []
    options.LonOrigin = []
    options.OutputFormat (1, 1) MeshFormat = "meshgrid"
    options.ForceNew (1, 1) logical = false
    options.SaveData (1, 1) logical = true
    options.BeQuiet (1, 1) {mustBeNumericOrLogical} = 0.5
    options.CallChain cell = {}
end

% Equivalent spatial requests use the same GLDAS cache.
[gridSize, lonOrigin] = ulmo.grid.resolveGridSpecs(options.MeshSize, options.LonOrigin);
if isempty(gridSize) && ~isempty(lonOrigin)
    gridSize = 1;
elseif ~isempty(gridSize) && isempty(lonOrigin)
    lonOrigin = 180;
end
[outPath, hasBounds] = locateGldasOutputPath(product, options.Component, options.TimeStep, ...
    options.Interpolation, MeshSize = gridSize, LonOrigin = lonOrigin);
needBounds = nargout >= 6 && hasBounds;
callChain = [options.CallChain, {'ulmo.hydrology.gldas2lonlatt'}];

if ~options.ForceNew && isfile(outPath) && hasGridVariables(outPath, needBounds)
    if options.BeQuiet <= 0.5
        fprintf('[ULMO>%s] Loading %s\n', callchaintext(callChain), filehref(outPath, char(product)));
    end
    lon = ncread(outPath, 'lon');
    lat = ncread(outPath, 'lat').';
    time = datetime(2000, 1, 1) + seconds(ncread(outPath, 'time'));
    [time, idxs] = selectTimeRange(time, timelim);
    timeBound = NaT(0, 2);
    if needBounds && ~isempty(idxs)
        offsets = ncread(outPath, 'time_bounds', [1, idxs(1)], [2, numel(idxs)]);
        timeBound = datetime(2000, 1, 1) + seconds(offsets.');
    end
    % The selected epochs are contiguous in the chronological record.
    if isempty(idxs)
        gldas = zeros(numel(lat), numel(lon), 0);
    else
        start = [1, 1, idxs(1)];
        count = [numel(lat), numel(lon), numel(idxs)];
        gldas = ncread(outPath, 'gldas_load', start, count);
    end
    latFirst = true;
else
    inPaths = locateGldasInputPaths(product);
    [gldas, monthlyTimeBound, time, lon, lat] = readGldas(inPaths, options.Component);
    [gldas, time, timeBound] = processGldasTime(gldas, time, monthlyTimeBound, ...
        TimeStep = options.TimeStep, Interpolation = options.Interpolation);
    if ~isempty(gridSize)
        [gldas, lon, lat] = ulmo.grid.interpSpatial(lon, lat, gldas, gridSize, lonOrigin);
    end

    if options.SaveData
        saveGridCache(outPath, gldas, time, timeBound, lon, lat, product, options.Component);
        if options.BeQuiet <= 0.5
            fprintf('[ULMO>%s] Saved %s\n', callchaintext(callChain), filehref(outPath, char(product)));
        end
    end

    if ~isempty(timelim)
        [time, idxs] = selectTimeRange(time, timelim);
        gldas = gldas(:, :, idxs);
        if needBounds
            timeBound = timeBound(idxs, :);
        end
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
function complete = hasGridVariables(path, needBounds)
info = ncinfo(path);
required = {'gldas_load', 'time', 'lon', 'lat'};
if needBounds
    required{end + 1} = 'time_bounds';
end
complete = all(ismember(required, {info.Variables.Name}));
end

function saveGridCache(path, gldas, time, timeBound, lon, lat, product, component)
folder = fileparts(path);
if ~isfolder(folder)
    mkdir(folder);
end
tmpPath = [tempname(folder), '.nc'];
cleanup = onCleanup(@() deletefileifpresent(tmpPath));

ulmo.nc.writeTimeAxis(tmpPath, time, timeBound);
ulmo.nc.writeCoordinate(tmpPath, 'lon', lon, 'longitude', 'degrees_east', StandardName = 'longitude');
ulmo.nc.writeCoordinate(tmpPath, 'lat', lat, 'latitude', 'degrees_north', StandardName = 'latitude');
ncwriteatt(tmpPath, '/', 'product', char(product));
ncwriteatt(tmpPath, '/', 'component', char(component));

% MATLAB writes (lat, lon, time). Store one grid per chunk.
nLat = numel(lat);
nLon = numel(lon);
nccreate(tmpPath, 'gldas_load', Dimensions = {'lat', nLat, 'lon', nLon, 'time', numel(time)}, ...
    Datatype = 'double', FillValue = NaN, ChunkSize = [nLat, nLon, 1], DeflateLevel = 4, Shuffle = true);
writeGldasLoadAttributes(tmpPath, component, ~isempty(timeBound));
ncwrite(tmpPath, 'gldas_load', permute(gldas, [2, 1, 3]));

ulmo.nc.writeCreationTime(tmpPath);
movefile(tmpPath, path, 'f');
end

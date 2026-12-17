%% GLDAS2LONLATT - Reads GLDAS surface load on a longitude-latitude grid.
% %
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
%   MAT files under IFILES/GLDAS contain gldas in kg/m^2 in ndgrid order,
%   dates, lon and lat for the full record, including all-NaN grids for
%   incomplete windows. Use ForceNew after source updates.
%
% See also
%   graceepochs, interpSpatial
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function [gldas, gldasSigma, dates, lon, lat] = gldas2lonlatt(product, timelim, options)

arguments (Input)
    product (1, 1) ulmo.hydrology.GLDASProduct = "NOAH21"
    timelim {mustBeTimeRange} = []
    options.TimeStep {mustBeTimeStep} = "GRACE"
    options.Interpolation (1, 1) string {mustBeMember(options.Interpolation, ["linear", "mean"])} = "linear"
    options.Component (1, 1) string {mustBeMember(options.Component, ["total", "soil", "canopy", "snow"])} = "total"
    options.MeshSize = []
    options.LonOrigin = []
    options.OutputFormat (1, 1) MeshFormat = "meshgrid"
    options.ForceNew (1, 1) logical = false
    options.SaveData (1, 1) logical = true
    options.BeQuiet (1, 1) {mustBeNumericOrLogical} = 0.5
    options.CallChain cell = {}
end

[meshSize, lonOrigin] = resolveGridSpatialConfig(options.MeshSize, options.LonOrigin);
[~, ~, ~, timeConfig] = normalisetimeconfig(options.TimeStep, options.Interpolation);
if strcmp(timeConfig, 'midmonth')
    timeConfig = 'native';
end
path = gldasFilePath(product, options.Component, timeConfig, meshSize, lonOrigin);
callChain = [options.CallChain, {'ulmo.hydrology.gldas2lonlatt'}];
variables = {'gldas', 'dates', 'lon', 'lat'};

if ~options.ForceNew && isfile(path) && all(ismember(variables, who('-file', path)))
    if options.BeQuiet <= 0.5
        fprintf('[ULMO>%s] Loading %s\n', callchaintext(callChain), filehref(path, char(product)));
    end
    data = load(path, variables{:});
    gldas = data.gldas;
    dates = data.dates;
    lon = data.lon;
    lat = data.lat;
else
    files = locateRawGldasFiles(product);
    if options.BeQuiet == 0
        fprintf('[ULMO>%s] Reading %d monthly %s files.\n', callchaintext(callChain), numel(files), char(product));
    end
    [gldas, timeBounds, dates, lon, lat] = readGldas(files, options.Component);
    [gldas, dates] = processGldasTime(gldas, dates, timeBounds, ...
        TimeStep = options.TimeStep, Interpolation = options.Interpolation);
    if ~isempty(meshSize)
        [gldas, lon, lat] = interpSpatial(lon, lat, gldas, meshSize, lonOrigin);
    end

    if options.SaveData
        folder = fileparts(path);
        if ~isfolder(folder)
            mkdir(folder);
        end
        % Finish the full record before replacing an existing cache.
        temporary = [tempname(folder), '.mat'];
        cleanup = onCleanup(@() deletefileifpresent(temporary));
        save(temporary, variables{:}, '-v7.3');
        movefile(temporary, path, 'f');
        if options.BeQuiet <= 0.5
            fprintf('[ULMO>%s] Saved %s\n', callchaintext(callChain), filehref(path, char(product)));
        end
    end
end

[gldas, gldasSigma, dates, lon, lat] = formatOutput(gldas, dates, lon, lat, timelim, ...
    options.OutputFormat);
end

%% Subfunctions
function path = gldasFilePath(product, component, timeConfig, meshSize, lonOrigin)
root = getenv('IFILES');

spatialConfig = '';
if ~isempty(meshSize)
    spatialConfig = sprintf('-H%.17gO%.17g', meshSize, lonOrigin);
end
name = sprintf('%s-%s-%s%s.mat', char(product), component, timeConfig, spatialConfig);
path = fullfile(root, 'GLDAS', char(product), name);
end

function [gldas, gldasSigma, dates, lon, lat] = formatOutput(gldas, dates, lon, lat, timelim, outputFormat)
if ~isempty(timelim)
    if isnumeric(timelim)
        timelim = datetime(timelim, 'ConvertFrom', 'datenum');
    end
    isValidTime = dates >= timelim(1) & dates <= timelim(2);
    gldas = gldas(:, :, isValidTime);
    dates = dates(isValidTime, :);
end

if outputFormat == MeshFormat.meshgrid
    gldas = permute(gldas, [2, 1, 3]);
    lon = lon.';
    lat = lat.';
end
gldasSigma = [];
end

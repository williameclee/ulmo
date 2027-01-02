%% REGIONMASK - Computes a geographical region mask on a longitude-latitude grid.
%
% Syntax
%   [mask, lonn, latt] = ulmo.region.regionmask(region, lon, lat)
%   [mask, lonn, latt] = ulmo.region.regionmask(region, [], [], lonlim, latlim, meshsize)
%   [mask, lonn, latt] = ulmo.region.regionmask(__, "Name", value)
%
% Input arguments
%   region - Geographical region specification to compute the mask for.
%       Accepts a ulmo.GeoRegion object, a boundary-function name, a polyshape
%       object, or an N-by-2 numeric outline with columns [longitude, latitude].
%       A cell {name, arg1, arg2} calls the named boundary function with
%       zero to two numeric positional arguments in the supplied order.
%       Arctic and Antarctic region objects, names and boundary cells use
%       geographic coordinates. Their mask cache names include -rotb.
%   lon - Longitude coordinates, or [] when specifying limits and spacing.
%       Unit: degrees east.
%   lat - Latitude coordinates, or [] when specifying limits and spacing.
%       Unit: degrees north.
%   lonlim (optional) - Longitude limits [minimum, maximum].
%       Used with meshsize to construct the grid.
%       Size: (1, 2).
%       Unit: degrees east.
%       Default limits: [NaN, NaN]; inferred from regular coordinate vectors.
%   latlim (optional) - Latitude limits [minimum, maximum].
%       Used with meshsize to construct the grid.
%       Size: (1, 2).
%       Unit: degrees north.
%       Default limits: [NaN, NaN]; inferred from regular coordinate vectors.
%   meshsize (optional) - Grid spacing in both longitude and latitude.
%       Supply both lonlim and latlim when setting this argument.
%       Unit: degrees.
%       Default spacing: NaN; inferred from regular coordinate vectors.
%   Format (name-value) - Output array layout.
%       'meshgrid' uses (latitude, longitude) ordering; 'ndgrid' uses
%       (longitude, latitude) ordering.
%       Default format: 'meshgrid'.
%   exteriorBuffer (name-value) - Spherical buffer around the finished polygon.
%       Includes grid points within this angular distance of the boundary.
%       Unit: degrees of spherical arc.
%       Default width: 0.
%   Forcenew (name-value) - Whether to recompute an existing mask.
%       Default value: false.
%   SaveData (name-value) - Whether to save a cache for a regular grid.
%       Cell inputs use the boundary name and scalar arguments joined by
%       underscores. Polyshape inputs and cells with nonscalar arguments
%       are evaluated without a cache.
%       Default value: true.
%   BeQuiet (name-value) - Whether to suppress progress messages.
%       Default value: false.
%   CallChain (name-value) - Calling function names for progress messages.
%       Default value: {}.
%
% Output arguments
%   mask - Logical array identifying points in the buffered region.
%       Size: (nLat, nLon) for 'meshgrid', or (nLon, nLat) for 'ndgrid'.
%   lonn - Longitude coordinates corresponding to the mask.
%       Size: same as mask.
%       Unit: degrees east.
%   latt - Latitude coordinates corresponding to the mask.
%       Size: same as mask.
%       Unit: degrees north.
%
% See also
%   ulmo.GeoRegion, BUFFERGRIDMASK
%
% Created by
%   2025/07/25, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

function [mask, lonn, latt] = regionmask(region, lon, lat, lonlim, latlim, meshsize, options)

    arguments (Input)
        region {ulmo.region.mustBeRegionSpec(region, ...
                    AcceptLonLat = 1, AcceptPolyshape = 1, AcceptBoundaryCell = 1)}
        lon (:, :) double {mustBeFinite}
        lat (:, :) double {mustBeFinite}
        lonlim (1, 2) double {mustBeNumeric} = nan
        latlim (1, 2) double {mustBeNumeric} = nan
        meshsize (1, 1) double {mustBeNumeric} = nan
        options.Format (1, 1) string {mustBeMember(options.Format, ["meshgrid", "ndgrid"])} = "meshgrid"
        options.exteriorBuffer (1, 1) double ...
            {mustBeFinite, mustBeNonnegative, mustBeLessThanOrEqual(options.exteriorBuffer, 90)} = 0
        options.Forcenew (1, 1) logical = false
        options.BeQuiet (1, 1) logical = false
        options.SaveData (1, 1) logical = true
        options.CallChain cell = {};
    end

    arguments (Output)
        mask (:, :) logical
        lonn {mustBeFinite, mustBeMatrix}
        latt {mustBeFinite, mustBeMatrix}
    end

    callChain = [options.CallChain, {mfilename}];

    if (ischar(region) || isstring(region)) && ...
            ismember(lower(string(region)), ["arctic", "antarctica"])
        region = ulmo.GeoRegion(region);
    end

    if iscell(region)
        boundary = ulmo.region.regionFuncName(region{1});
        rotateBack = ismember(lower(boundary), ["ulmo.region.arctic", "antarctica"]);
    else
        rotateBack = isa(region, 'ulmo.region.GeoRegion') && ...
            ismember(region.Name, ["arctic", "antarctica"]);
    end

    if ~isnan(meshsize)

        if isnan(lonlim)
            lonlim = [-180, 180] + lonlim;
        end

        if isnan(latlim)
            latlim = [-1, 1] * abs(latlim);
        end

        lon = lonlim(1):meshsize:lonlim(2);
        lat = latlim(1):meshsize:latlim(2);
    elseif isempty(lon) || isempty(lat)
        error('Both LON and LAT must be provided');
    elseif isvector(lon) && isvector(lat) && ...
            all(diff(lon(:)) > 0) && all(diff(lat(:)) > 0)

        if isscalar(unique([diff(unique(lon(:))); diff(unique(lat(:)))]))
            meshsize = abs(unique([diff(unique(lon(:))); diff(unique(lat(:)))]));
            lonlim = [min(lon(:)), max(lon(:))];
            latlim = [min(lat(:)), max(lat(:))];
        end

    end

    if isvector(lon) && isvector(lat)
        lon = lon(:)';
        lat = lat(:);
        [lonn, latt] = meshgrid(lon, lat);
    elseif ~isequal(size(lon), size(lat))
        error('LON and LAT must be vectors or matrices of the same size');
    else
        lonn = lon;
        latt = lat;
    end

    %% Check for existing data
    dataPath = datapath(region, meshsize, lonlim, latlim, options.exteriorBuffer, rotateBack);
    exteriorBuffer = options.exteriorBuffer;
    cacheVars = {'mask'};

    if exteriorBuffer > 0
        cacheVars{end + 1} = 'exteriorBuffer';
    end

    vars = [cacheVars, {'lon', 'lat'}];

    if ~options.Forcenew && ~(isscalar(dataPath) && isnan(dataPath)) && ...
            exist(dataPath, 'file')
        data = load(dataPath, cacheVars{:});
    else
        data = [];
    end

    % Different exact widths can share the same num2str filename.
    if ~isempty(data) && (exteriorBuffer == 0 || data.exteriorBuffer == exteriorBuffer)

        if ~options.BeQuiet
            fprintf('[ULMO>%s] Loaded %s.\n', ...
                ulmo.util.formatCallChain(callChain), ulmo.util.formatFileLink(dataPath, 'region mask'));
        end

        mask = data.mask;

        if nargout > 0

            if options.Format == "ndgrid"
                mask = mask';
                lonn = lonn';
                latt = latt';
            end

        else
            plotregionmask(mask, lonn, latt)
        end

        return
    end

    %% Main
    if isa(region, 'ulmo.region.GeoRegion')
        % Native grids require geographic coordinates for rotated polar regions.
        regionPoly = ...
            region.Lonlat(180, ...
            "RotateBack", rotateBack, "OutputFormat", 'polyshape');
    elseif ismatrix(region) && isnumeric(region) && size(region, 2) == 2
        regionPoly = polyshape(region);
    elseif ischar(region) || isstring(region)
        regionPoly = polyshape(feval(ulmo.region.regionFuncName(region)));
    elseif iscell(region)

        if rotateBack
            outline = feval(boundary, region{2:end}, "RotateBack", true);
            % Split the geographic outline at the same meridian as GeoRegion.Lonlat.
            [latitudes, longitudes] = flatearthpoly(outline(:, 2), outline(:, 1), 180);
            regionPoly = polyshape(longitudes, latitudes);
        else
            regionPoly = polyshape(feval(boundary, region{2:end}));
        end

    elseif isa(region, 'polyshape')
        regionPoly = region;
    else
        error('Unsupported region specification type: %s', class(region));
    end

    regionPoly = wrapPolygon(regionPoly);
    queryLonn = mod(lonn, 360);

    if numel(lonn) < 1e4
        % Run all at once for small grids
        mask = isinterior(regionPoly, queryLonn(:), latt(:));
        mask = reshape(mask, size(lonn));
    else
        % For large grids, use arrayfyn (can be parallelised)
        if ~options.BeQuiet
            t = tic;
            msg = 'this may take a while ... ';
            fprintf('[ULMO>%s] Computing region mask in parts, %s\n', ...
                ulmo.util.formatCallChain(callChain), msg);
        end

        mask = false(size(lonn));
        mask = arrayfun(@(i) isinterior(regionPoly, queryLonn(:, i), latt(:, i)), 1:size(mask, 2), ...
            "UniformOutput", false);
        mask = reshape(cell2mat(mask), size(lonn));

        if ~options.BeQuiet
            fprintf(repmat('\b', 1, length(msg) + 1));
            fprintf('took %.1f seconds.\n', toc(t));
        end

    end

    % A boundary at 360 degrees is physically the same as one at zero.
    seam = queryLonn == 0;

    if any(seam, 'all')
        mask(seam) = mask(seam) | isinterior(regionPoly, 360 * ones(nnz(seam), 1), latt(seam));
    end

    if exteriorBuffer > 0
        mask = buffergridmask(regionPoly, queryLonn, latt, mask, exteriorBuffer);
    end

    if ischar(dataPath) && options.SaveData
        folder = fileparts(dataPath);

        if ~isfolder(folder)
            mkdir(folder);
        end

        tmp = [tempname(folder), '.mat'];
        cleanup = onCleanup(@() ulmo.util.deleteFileIfPresent(tmp));
        creationDate = datetime('now', 'TimeZone', 'UTC');
        save(tmp, vars{:}, 'creationDate', '-v7.3');
        movefile(tmp, dataPath, 'f');

        if ~options.BeQuiet
            fprintf('[ULMO>%s] Saved %s.\n', ...
                ulmo.util.formatCallChain(callChain), ulmo.util.formatFileLink(dataPath, 'region mask'));
        end

    end

    if nargout > 0

        if options.Format == "ndgrid"
            mask = mask';
            lonn = lonn';
            latt = latt';
        end

    else
        plotregionmask(mask, lonn, latt)
    end

end

%% Subfunctions
function wrapped = wrapPolygon(polygon)
    % Clip translated copies as polygons so holes and full-width bands survive.
    vertices = polygon.Vertices;

    if isempty(vertices)
        wrapped = polygon;
        return
    end

    west = min(vertices(:, 1));
    east = max(vertices(:, 1));

    if west >= 0 && east <= 360
        wrapped = polygon;
        return
    end

    south = min(vertices(:, 2));
    north = max(vertices(:, 2));
    window = polyshape([0, 360, 360, 0], [south, south, north, north]);
    wrapped = polyshape();

    for iCopy = (floor(-east / 360) + 1):(ceil((360 - west) / 360) - 1)
        piece = intersect(translate(polygon, [360 * iCopy, 0]), window);
        wrapped = union(wrapped, piece);
    end

end

function dataPath = datapath(regionSpec, meshSize, lonLim, latLim, exteriorBuffer, rotateBack)

    if isnan(meshSize)
        % Data cannot be saved if irregular
        dataPath = nan;
        return
    end

    dataFolder = fullfile(getenv('IFILES'), 'REGIONMASK');

    if isa(regionSpec, 'ulmo.region.GeoRegion')
        regionId = regionSpec.Id;
    elseif iscell(regionSpec) && all(cellfun(@isscalar, regionSpec(2:end)))
        regionId = strjoin(string(regionSpec(:)), '_');
    elseif ischar(regionSpec) || isstring(regionSpec)
        regionId = char(regionSpec);
    elseif isnumeric(regionSpec) && exteriorBuffer > 0
        regionId = hash(regionSpec, 'sha1');
    else
        dataPath = nan;
        return
    end

    if rotateBack
        regionId = sprintf('%s-rotb', regionId);
    end

    if exteriorBuffer > 0
        regionId = sprintf('%s-E%s', regionId, num2str(exteriorBuffer));
    end

    dataFile = sprintf('REGIONMASK-%s-H%s-Box%s_%s_%s_%s.mat', ...
        regionId, num2str(meshSize), ...
        num2str(lonLim(1)), num2str(lonLim(2)), num2str(latLim(1)), num2str(latLim(2)));
    dataPath = fullfile(dataFolder, dataFile);
end

function plotregionmask(mask, lonn, latt)
    figure()

    set(gcf, "Name", 'Region mask', 'NumberTitle', 'off');

    imagesc(lonn(1, :), latt(:, 1), double(mask));

    set(gca, "YDir", 'normal')
    axis equal tight

end

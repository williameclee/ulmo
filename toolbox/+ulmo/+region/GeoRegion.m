%% ulmo.GeoRegion - Stores the parameters of a geographical region.
%
% Syntax
%   region = ulmo.GeoRegion(name)
%   region = ulmo.GeoRegion(name, upscale, buf, latlim, moreBuffers, nearBy)
%   region = ulmo.GeoRegion(name, Buffer=value, Latlim=limits)
%
% Input arguments
%   name - Name of the region.
%       The region name should be the name of a function that returns the
%       coordinates of the region boundary.
%   Upscale (optional) - Resolution of the region boundary.
%       The upscale value is the number of times the region boundary is
%       upscaled.
%       Default value: 0.
%   buf (optional) - Buffer from the region boundary.
%       The buffer is the distance from the region boundary to the coastlines.
%       Unit: degrees of spherical arc.
%       Default value: 0.
%   Latlim (optional) - Latitude limits of the region.
%       The latitudes are specified as a 1-by-2 vector.
%       Size: (1, 2).
%       Unit: degrees north.
%       Default limits: [-90, 90].
%   MoreBuffers (optional) - Additional buffers to apply to the coastlines.
%       Use a shared list of alternating region names and scalar widths
%       in degrees, such as {'earthquakes', 5}. Use 'default' to select
%       each region's default buffers. For separate specifications, supply
%       one cell per region, such as {'default'; {'earthquakes', 5}}.
%       Default value: {}.
%   NearBy (optional) - Whether to subtract nearby islands from Greenland.
%       Default value: false.
%       The option is only supported for Greenland.
%   DefaultParams (name-value) - Whether to apply region-specific defaults.
%       - For 'spacific', 'satlantic' and 'indian', the default latitude
%         limits are [-60, 60].
%       - For 'oceans', 'npacific' and 'indian', the default additional
%         buffers are {'earthquakes', 10}.
%       Default value: false.
%
% Properties
%   Name - Name of the boundary function used for the region.
%
% Methods
%   Id - The identifier for the region
%       It is useful for finding region-specific files.
%       NearBy=true appends -nearby to the identifier.
%   DisplayName - The display name of the region
%       The display name is the name of the region in a human-readable form.
%   Lonlat - The longitude and latitude coordinates of the region
%       The coordinates are in the form of a closed-curved polygon.
%   Lon, Lat - The longitude or latitude coordinates of the region
%       The coordinates are in the form of a closed-curved polygon.
%   SphArea - The fractional area of the region relative to the sphere
%   Area - The total area of the region in square metres
%
% Examples
%   >>  region = ulmo.GeoRegion('indian', 'Upscale', 1, 'Buffer', 1);
%   >>  region.DisplayName
%   >>  lonlat = region.Lonlat;
%   >>  area = region.Area;
%
% See also
%   SPHAREA
%
% Last modified
%   2026/12/11, En-Chi Lee (williameclee@gmail.com)

classdef GeoRegion < matlab.mixin.CustomElementSerialization

    properties
        Name string
        Upscale(1, 1) double {mustBeNumeric}
        Buffer(1, 1) double {mustBeNumeric}
        Latlim(1, 2) double {mustBeNumeric}
        MoreBuffers cell
        NearBy(1, 1) logical
    end

    methods (Static, Access = protected)
        function modifyIncomingSerializationContent(content)
            % Older MAT files stored the boundary name in Domain.
            if content.hasNameValue("Domain")
                content.addNameValue("Name", content.Domain);
                content.remove("Domain");
            end
        end
    end

    methods

        % Constructor
        function obj = GeoRegion(varargin)
            if nargin == 0
                return
            end

            % Parse inputs
            Inputs = parseinputs(varargin{:});

            % Empty region for preallocation
            if isempty(Inputs.Name)
                return
            end

            % Expand the constructor inputs to the region array size.
            [nObjects, domain, upscale, buf, latlim, moreBuf, nearby] = ...
                noutputs(lower(Inputs.Name), Inputs.Upscale, ...
                Inputs.Buffer, Inputs.Latlim, ...
                Inputs.MoreBuffers, Inputs.NearBy);

            % Whether to use default parameters
            useDefaultParams = Inputs.DefaultParams;

            obj(nObjects, 1) = ulmo.region.GeoRegion();
            for iRegion = 1:nObjects
                obj(iRegion) = assigndomainvalues(domain(iRegion), upscale(iRegion), ...
                    buf(iRegion), latlim(iRegion, :), nearby(iRegion), moreBuf{iRegion}, ...
                    useDefaultParams);
            end

        end

        % The identifier for file names, etc.
        function id = Id(obj)

            arguments (Input)
                obj (1, 1) ulmo.region.GeoRegion
            end

            arguments (Output)
                id (1, :) char
            end

            id = ...
                [capitalise(char(obj.Name)), dataattrchar( ...
                 "Upscale", obj.Upscale, "Buffer", obj.Buffer, ...
                 "Latlim", obj.Latlim, "MoreBuffers", obj.MoreBuffers)];

            if obj.NearBy
                id = [id, '-nearby'];
            end

        end

        % Display name
        function displayName = DisplayName(obj, fmt)

            arguments (Input)
                obj (1, 1) ulmo.region.GeoRegion
                fmt (1, 1) string {mustBeMember(fmt, {'abbreviation', 'abbr', 'short', 'long'})} = 'short'
            end

            arguments (Output)
                displayName (1, :) char
            end

            displayName = domainname(obj.Name, fmt);

        end

        % Longitude and latitude arrays
        function varargout = Lonlat(obj, lonOrigin, options)

            arguments (Input)
                obj (1, 1) ulmo.region.GeoRegion
                lonOrigin {mustBeScalarOrEmpty, mustBeFinite} = []
                options.RotateBack (1, 1) {mustBeNumericOrLogical} = false
                options.Anchors (1, 1) {mustBeNumericOrLogical} = false
                options.Inverse (1, 1) {mustBeNumericOrLogical} = false
                options.OutputFormat (1, :) ...
                    {mustBeTextScalar, mustBeMember(options.OutputFormat, {'lonlat', 'latlon', 'polyshape'})} = 'lonlat'
            end

            if options.RotateBack && ...
                    ~ismember(obj.Name, {'antarctica', 'arctic'})
                options.RotateBack = false;
                warning('ULMO:GeoRegion:unsupportedRotateBack', ...
                'RotateBack is only supported for Antarctica and the Arctic');
            end

            boundaryFunction = ulmo.region.regionFuncName(obj.Name);
            try
                [lonlat, lonc, latc] = feval(boundaryFunction, "Upscale", obj.Upscale, ...
                    "Buffer", obj.Buffer, "Latlim", obj.Latlim, ...
                    "NearBy", obj.NearBy, "LonOrigin", lonOrigin, ...
                    "MoreBuffers", obj.MoreBuffers, "RotateBack", options.RotateBack, ...
                    'BeQuiet', true);
            catch
                lonlat = feval(boundaryFunction, "Upscale", obj.Upscale, ...
                    "Buffer", obj.Buffer, "Latlim", obj.Latlim, ...
                    "NearBy", obj.NearBy, "LonOrigin", lonOrigin, ...
                    "MoreBuffers", obj.MoreBuffers, "RotateBack", options.RotateBack, ...
                    'BeQuiet', true);
            end

            if ~isempty(lonOrigin)
                [lat, lon] = flatearthpoly(lonlat(:, 2), lonlat(:, 1), lonOrigin);

                while max(lon) <= lonOrigin - 180
                    lon = lon + 360;
                end

                lonlat = [lon, lat];
            end

            if options.Inverse
                lonlatP = polyshape(lonlat);
                boxP = polyshape([-180, 180, 180, -180] + lonOrigin, ...
                    [-90, -90, 90, 90]);
                lonlatP = subtract(boxP, lonlatP);
                lonlat = lonlatP.Vertices;
            end

            if options.Anchors
                lonlat = addanchors(lonlat);
            end

            lon = lonlat(:, 1);
            lat = lonlat(:, 2);

            lonlatXY = lonlat;

            switch options.OutputFormat
                case 'lonlat'
                    % Do nothing
                case 'latlon'
                    lonlat = [lat, lon];
                case 'polyshape'
                    lonlat = polyshape(lonlat);
                otherwise
                    error('Invalid output format: %s', options.OutputFormat)
            end

            if nargout > 0

                if nargout == 1
                    varargout = {lonlat};
                elseif nargout == 2
                    varargout = {lon, lat};
                elseif nargout == 3
                    varargout = {lonlat, lonc, latc};
                elseif nargout == 4
                    varargout = {lon, lat, lonc, latc};
                else
                    error('Invalid number of outputs')
                end

                return
            end

            plotlonlat(lonlatXY, obj, options.RotateBack)

        end

        % Longitude only
        function lon = Lon(obj, varargin)
            lonlat = obj.Lonlat(varargin{:}, "OutputFormat", 'lonlat');
            lon = lonlat(:, 1);
        end

        % Latitude only
        function lat = Lat(obj, varargin)
            lonlat = obj.Lonlat(varargin{:}, "OutputFormat", 'lonlat');
            lat = lonlat(:, 2);
        end

        % Fractional area relative to the sphere
        function area = SphArea(obj)

            arguments (Input)
                obj (1, 1) ulmo.region.GeoRegion
            end

            arguments (Output)
                area (1, 1) double {mustBeFinite, mustBeBetween(area, 0, 1)}
            end

            area = spharea(obj.Lonlat);
        end

        % Total area in square metres
        function area = Area(obj)

            arguments (Input)
                obj (1, 1) ulmo.region.GeoRegion
            end

            arguments (Output)
                area (1, 1) double {mustBeFinite, mustBeNonnegative}
            end

            earthRadius = 6371e3;
            area = spharea(obj.Lonlat) * (4 * pi * earthRadius ^ 2);
        end

    end

end

%% Subfunctions
% Parse inputs
function Inputs = parseinputs(varargin)
    p = inputParser;
    p.KeepUnmatched = true;
    addRequired(p, 'Name', ...
        @(x) ischar(x) || isstring(x) || iscell(x));
    addOptional(p, 'Upscale', [], @(x) isnumeric(x) || isempty(x));
    addOptional(p, 'Buffer', [], @(x) isnumeric(x) || isempty(x));
    addOptional(p, 'Latlim', [], ...
        @(x) (isnumeric(x) && length(x) <= 2) ...
        || isempty(x) || strcmpi(x, 'default'));
    addOptional(p, 'MoreBuffers', {}, ...
        @(x) iscell(x) || isempty(x) || strcmpi(x, 'default'));
    addOptional(p, 'NearBy', false, ...
        @(x) (isnumeric(x) && x <= 1) || istruefalse(x));
    addParameter(p, 'DefaultParams', false, @istruefalse);
    parse(p, varargin{:});

    Inputs = p.Results;
end

% Find out how many elements are should be in the object
function [nObjects, domain, upscale, buf, latlim, moreBuf, nearby] = ...
        noutputs(domain, upscale, buf, latlim, moreBuf, nearby)

    if iscell(domain) || isstring(domain)
        nDomains = length(domain);

        if iscell(domain)
            domain = string(domain(:));
        end

    else
        nDomains = 1;
        domain = string(domain);
    end

    nUpscales = length(upscale);

    if isempty(upscale)
        upscale = nan;
    elseif all(strcmpi(upscale, 'default'))
        upscale = nan;
    end

    nBuffers = length(buf);

    if isempty(buf)
        buf = nan;
    elseif all(strcmpi(buf, 'default'))
        buf = nan;
    end

    if isempty(latlim) || strcmpi(latlim, 'default')
        latlim = [nan, nan];
        nLatlims = 1;
    else

        if ~isscalar(latlim)

            if size(latlim, 1) > 1
                nLatlims = size(latlim, 1);

                if size(latlim, 2) == 1
                    latlim = latlim * [-1, 1];
                end

            elseif size(latlim, 1) == 2 && size(latlim, 2) > 2
                nLatlims = size(latlim, 2);
                latlim = latlim';
            elseif isequal(size(latlim), [1, 2])
                nLatlims = 1;
            else
                error('The latitude limits must be a 1x2 or 2xN array');
            end

        else
            nLatlims = 1;
            latlim = [-1, 1] * latlim;
        end

    end

    % A single specification expands across regions. Otherwise each entry
    % must itself be a complete specification.
    if isBufferSpecification(moreBuf)
        moreBuf = {moreBuf};
    elseif ~iscell(moreBuf) || ~all(cellfun(@isBufferSpecification, moreBuf), 'all')
        error('ULMO:GeoRegion:InvalidMoreBuffers', ...
            'Supply an empty list, ''default'', or region name and width pairs for each region.');
    end
    nMoreBuffers = numel(moreBuf);

    nNearby = length(nearby);

    counts = [nDomains, nUpscales, nBuffers, nLatlims, nMoreBuffers, nNearby];
    nObjects = max(counts);
    if any(counts > 1 & counts ~= nObjects)
        error('ULMO:GeoRegion:IncompatibleArraySizes', ...
            'Supply one value or one value per region for each constructor option.');
    end

    if nDomains < nObjects
        domain = repmat(domain, nObjects, 1);
    end

    if nUpscales < nObjects
        upscale = repmat(upscale, nObjects, 1);
    end

    if nBuffers < nObjects
        buf = repmat(buf, nObjects, 1);
    end

    if nLatlims < nObjects
        latlim = repmat(latlim, nObjects, 1);
    end

    if nMoreBuffers < nObjects
        moreBuf = repmat(moreBuf, nObjects, 1);
    end

    if nNearby < nObjects
        nearby = repmat(nearby, nObjects, 1);
    end

end

% Check one empty list, default, or list of boundary names and widths.
function tf = isBufferSpecification(value)
    if iscell(value) && isscalar(value) && ~iscell(value{1})
        value = value{1}; % Accept a default or empty value in a single cell.
    end
    if isempty(value) || ~iscell(value)
        tf = isempty(value) || ((ischar(value) || isStringScalar(value)) && strcmpi(value, 'default'));
        return
    end
    names = value(1:2:end);
    widths = value(2:2:end);
    tf = isvector(value) && numel(names) == numel(widths) && ...
        all(cellfun(@(name) (ischar(name) && isrow(name)) || isStringScalar(name), names)) && ...
        all(cellfun(@(width) isnumeric(width) && isscalar(width), widths));
end

% Assign the domain values (in case of multiple domains)
function obj = ...
        assigndomainvalues(domain, upscale, buf, latlim, nearby, ...
        moreBuf, useDefaultParams)
    defaultUpscale = 0;
    dafaultBuffer = 0;
    defaultLatlim = [-90, 90];
    defaultNearby = false;
    obj = ulmo.region.GeoRegion();
    obj.Name = domain;

    if ~ulmo.region.isRegion(obj.Name)
        warning('ULMO:GeoRegion:regionNotFound', ...
            'Region %s might not exist', upper(obj.Name));
    end

    if isnan(upscale)
        upscale = [];
    end

    obj.Upscale = conddefval(upscale, defaultUpscale);

    if obj.Upscale < 0
        warning('ULMO:GeoRegion:invalidUpscaleValue', ...
            ['Upscale must be non-negative', newline, ...
             sprintf('Changed from %d to 0', obj.Upscale)]);
        obj.Upscale = 0;
    elseif obj.Upscale == 1
        obj.Upscale = 0;
    end

    if isnan(buf)
        buf = [];
    end

    obj.Buffer = conddefval(buf, dafaultBuffer);

    if strcmpi(latlim, 'default') || any(isnan(latlim)) || ...
            (useDefaultParams && isempty(latlim))

        switch obj.Name
            case {'spacific', 'satlantic', 'indian'}
                latlim = [-60, 60];
            otherwise
                latlim = [-90, 90];
        end

    else
        latlim = conddefval(latlim, defaultLatlim);
    end

    if latlim(1) == latlim(2)
        error('%s\nThe given range is: [%i, %i]', ...
            'The upper and lower bounds of the latitude limits must be different', ...
            latlim(1), latlim(2));
    else
        obj.Latlim = latlim;
    end

    if ~iscell(moreBuf)
        moreBuf = {moreBuf};
    end
    if (isscalar(moreBuf) && strcmpi(moreBuf{1}, 'default')) || ...
            (useDefaultParams && all(cellfun(@isempty, moreBuf)))

        switch obj.Name
            case {'oceans', 'npacific', 'indian'}
                moreBuf = {'earthquakes', 10};
            otherwise
                moreBuf = {};
        end

    end

    % Sort the more buffers
    if ~all(cellfun(@isempty, moreBuf))
        moreBufDomain = cellfun(@(name) lower(char(name)), moreBuf(1:2:end), ...
            'UniformOutput', false);
        moreBufWidth = moreBuf(2:2:end);
        [moreBuf(1:2:end), moreBufSortId] = sort(moreBufDomain);
        moreBuf(2:2:end) = moreBufWidth(moreBufSortId);
    else
        moreBuf = {};
    end

    obj.MoreBuffers = moreBuf;

    obj.NearBy = conddefval(nearby, defaultNearby);

    if ~strcmp(obj.Name, 'greenland') && obj.NearBy
        obj.NearBy = false;
        warning('ULMO:GeoRegion:unsupportedNearBy', ...
            ['Option NEARBY is only supported for Greenland', ...
             newline, 'Changed from true to false']);
    end

end

% Plot a dirty map of the boundary
function plotlonlat(lonlat, obj, rotateBack)
    figure(999)
    set(gcf, 'Name', obj.DisplayName, 'NumberTitle', 'off')
    clf

    plotqdm(lonlat)

    if obj.Buffer == 0
        return
    end

    lonlatnb = feval(ulmo.region.regionFuncName(obj.Name), "Upscale", obj.Upscale, "Buffer", 0, ...
        "Latlim", obj.Latlim, "MoreBuffers", obj.MoreBuffers, ...
        "RotateBack", rotateBack);
    hold on
    plot(lonlatnb(:, 1), lonlatnb(:, 2), 'b', ...
        "DisplayName", "Unbuffered")
    plot(lonlat(:, 1), lonlat(:, 2), 'k', ...
        "DisplayName", "Buffered")
    hold off
end

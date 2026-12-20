%% ulmo.region.gshhscoastline - Returns GSHHS coastline vertices and land polygons.
%
% Syntax
%   xy = ulmo.region.gshhscoastline(dataQuality)
%   [xy, polygon, coasts] = ulmo.region.gshhscoastline(__, 'Name', value)
%   ulmo.region.gshhscoastline(__)
%
% Input arguments
%   dataQuality (optional) - GSHHS resolution.
%       Use 'c' (crude), 'l' (low), 'i' (intermediate), 'h' (high) or 'f' (full).
%       Default resolution: 'c'.
%   LatLim, LonLim (optional) - Clipping limits [minimum, maximum] in degrees.
%       Default limits: [-90, 90] and [0, 360].
%   MinLandArea (optional) - Minimum area for the returned structures in km².
%       The source polygons are first filtered at 8100 km².
%       Default minimum area: 30 km².
%   Upscale (optional) - Bézier interpolation factor for the source outlines.
%       Default factor: 0 (no interpolation).
%   Buffer (optional) - Width of the outward land buffer in degrees of arc.
%       Default width: 0.
%   Tolerence (optional) - Legacy value used in the coastline cache filename.
%       Default value: 0.2.
%   LonOrigin (name-value) - Central meridian in degrees east.
%       Default meridian: 180.
%   ForceNew (name-value) - Whether to rebuild both products from raw data.
%       Default value: false.
%   SaveData (name-value) - Whether to save the structures and coastline.
%       Default value: true.
%   BeQuiet (name-value) - Whether to suppress progress messages.
%       Default value: false.
%   CallChain (name-value) - Cell array of caller names for progress messages.
%       Default value: {}.
%
% Output arguments
%   xy - Closed outlines with columns [longitude, latitude] in degrees.
%       Rows of NaNs separate the outlines.
%   polygon - Land polyshape clipped to LatLim and LonLim.
%   coasts - Source structures with individual polygons before clipping.
%
% Notes
%   Set GSHHS to the folder containing gshhs_<resolution>.b and the MAT
%   caches. Requires Mapping Toolbox, slepian_alpha and the ULMO aux folder.
%   With no outputs, the function plots the coastline.
%
% See also
%   ulmo.region.region2geopoly, ulmo.region.alloceans
%
% Last modified
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function varargout = gshhscoastline(varargin)
    %% Initialisation
    % Suppress warnings
    warning('off', 'MATLAB:polyshape:repairedBySimplify')
    % Parse inputs
    [dataQuality, latlim, lonlim, minLandArea, ...
         upscale, buf, ~, lonOrigin, ...
         gshhsFileName, gshhsFileExists, ...
         forcenew, saveData, beQuiet, callChain] = parseinputs(varargin);

    %% Retrieving the original data
    vars = {'GshhsCoasts', 'gshhsCoastXY', 'gshhsCoastPoly'};

    if gshhsFileExists && ~forcenew && ...
            all(ismember(vars, who('-file', gshhsFileName)))
        load(gshhsFileName, vars{:})

        if ~beQuiet
            fprintf('[ULMO>%s] Loaded %s.\n', ...
                callchaintext(callChain), filehref(gshhsFileName, 'GSHHS coastline data'));
        end

    else
        GshhsCoasts = gshhsstruct('DataQuality', dataQuality, ...
            'Upscale', upscale, 'Buffer', buf, ...
            'Quiet', true, 'ForceNew', forcenew, 'SaveData', saveData);

        if ~beQuiet
            tic;
            msg = 'this may take a while...';
            fprintf('[ULMO>%s] Generating the coastline polygon, %s\n', ...
                callchaintext(callChain), msg)
        end

        segmentsToInclude = 1:length(GshhsCoasts);
        segmentsToInclude = ...
            segmentsToInclude(all(segmentsToInclude ~= [57, 77, 78]'));
        gshhsCoastPoly = union([GshhsCoasts(segmentsToInclude).Polygon]);

        gshhsCoastXY = poly2xy(gshhsCoastPoly); %#ok<NASGU>

        if ~beQuiet
            t = toc;
            fprintf(repmat('\b', 1, length(msg) + 1));
            fprintf('took %.2f seconds.\n', t)
        end

        % Save the data if requested
        if saveData

            if gshhsFileExists
                save(gshhsFileName, vars{:}, '-append')

                if ~beQuiet
                    fprintf('[ULMO>%s] Updated %s.\n', ...
                        callchaintext(callChain), filehref(gshhsFileName, 'GSHHS coastline data'));
                end

            else
                save(gshhsFileName, vars{:})

                if ~beQuiet
                    fprintf('[ULMO>%s] Saved %s.\n', ...
                        callchaintext(callChain), filehref(gshhsFileName, 'GSHHS coastline data'));
                end

            end

        end

    end

    %% Cropping the data to the desired limits
    % Leave only the land with a minimum area
    GshhsCoasts = GshhsCoasts([GshhsCoasts.Area] >= minLandArea);

    % Crop the data to the desired limits
    gshhsCoastPoly = croptolims(gshhsCoastPoly, ...
        latlim, lonlim, lonOrigin);

    % Make sure the coastline is closed
    gshhsCoastXY = closecoastline(gshhsCoastPoly.Vertices);

    %% Returning requested data
    varargout = {gshhsCoastXY, gshhsCoastPoly, GshhsCoasts};

    if nargout > 0
        return
    end

    figure(10)
    set(gcf, "Name", sprintf('Coastline (%s)', upper(mfilename)), ...
        "NumberTitle", "off")
    clf

    ulmo.plot.plotqdm(gshhsCoastXY, 'k.-')

end

%% Subfunctions
function varargout = parseinputs(inputArguments)
    %% Defining the input parser
    ip = inputParser;
    addOptional(ip, 'dataQuality', 'c', ...
        @(x) ischar(x) && ismember(x, 'cfhil'));
    addOptional(ip, 'LatLim', [-90, 90], ...
        @(x) isnumeric(x) && length(x) == 2);
    addOptional(ip, 'LonLim', [0, 360], ...
        @(x) isnumeric(x) && length(x) == 2);
    addOptional(ip, 'MinLandArea', 30, @isnumeric);
    addOptional(ip, 'Upscale', 0, @isnumeric);
    addOptional(ip, 'Buffer', 0, @isnumeric);
    addOptional(ip, 'Tolerence', 0.2, @isnumeric);
    addParameter(ip, 'LonOrigin', 180, @isnumeric);
    addParameter(ip, 'ForceNew', false, @(x) islogical(x) || isnumeric(x));
    addParameter(ip, 'SaveData', true, @(x) islogical(x) || isnumeric(x));
    addParameter(ip, 'BeQuiet', false, @(x) islogical(x) || isnumeric(x));
    addParameter(ip, 'CallChain', {}, @iscell);
    parse(ip, inputArguments{:});

    %% Assigning the inputs
    dataQuality = ip.Results.dataQuality;
    latlim = ip.Results.LatLim;
    lonlim = ip.Results.LonLim;
    minLandArea = ip.Results.MinLandArea;
    upscale = ip.Results.Upscale;
    buf = ip.Results.Buffer;
    tol = ip.Results.Tolerence;
    lonOrigin = ip.Results.LonOrigin;
    forcenew = logical(ip.Results.ForceNew);
    saveData = logical(ip.Results.SaveData);
    beQuiet = logical(ip.Results.BeQuiet);
    callChain = [ip.Results.CallChain, {'ulmo.region.gshhscoastline'}];

    %% Additional parameters
    [gshhsFileName, ~, gshhsFileExists] = gshhsfilename( ...
        'DataQuality', dataQuality, ...
        'Upscale', upscale, 'Buffer', buf, ...
        'MinLandArea', minLandArea, 'Tolerence', tol);

    %% Returning the inputs
    varargout = ...
        {dataQuality, latlim, lonlim, minLandArea, ...
         upscale, buf, tol, lonOrigin, ...
         gshhsFileName, gshhsFileExists, ...
         forcenew, saveData, beQuiet, callChain};
end

%% Subfunctions
function p = croptolims(p, latlim, lonlim, lonOrigin)
    %% Shifting
    XY = poly2xy(p);
    [Y, X] = ...
        flatearthpoly(XY(:, 2), XY(:, 1), lonOrigin);

    while max(X) <= min(lonlim)
        X = X + 360;
    end

    p = polyshape([X, Y]);

    %% Cropping
    bbox = polyshape( ...
        [lonlim(1), lonlim(2), lonlim(2), lonlim(1), lonlim(1)], ...
        [latlim(1), latlim(1), latlim(2), latlim(2), latlim(1)]);
    p = intersect(p, bbox);
end

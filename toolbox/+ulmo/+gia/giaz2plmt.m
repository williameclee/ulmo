%% GIAZ2PLMT - Reads GIA vertical displacement as spherical harmonic coefficients.
%
% Syntax
%   plm = ulmo.gia.giaz2plmt(model, L)
%   plm = ulmo.gia.giaz2plmt(years, model, L)
%   plmt = ulmo.gia.giaz2plmt(time, model, L)
%   [plmt, plmtU, plmtL] = ulmo.gia.giaz2plmt(__, 'Name', Value)
%
% Omit time to obtain the vertical displacement in mm over one year.
%
% Input arguments
%   model - GIA model identifier, such as 'ICE6GD', 'Purcell2016',
%       'Caron18', 'Caron19' or 'LM17.3'. For a Steffen model, use its
%       name, a three-element cell array such as {'Steffen','ice6g','vm5a'},
%       or the path to the Steffen file.
%       Default value: 'Steffen_ice6g_vm5a'.
%   years - Elapsed time in years for a single change.
%   time - Datetime values or serial date numbers relative to the first
%       date, or durations measured from the reference epoch.
%   L (optional) - Requested maximum spherical harmonic degree.
%       Default value: 18.
%   BeQuiet (name-value) - Whether to suppress output messages.
%       Default value: true.
%   MakePlot (name-value) - Whether to plot displacement when the caller
%       requests no outputs.
%       Default value: true.
%
% Output arguments
%   plm - GIA change in the given duration in spherical harmonic format
%       Size: (nModes, 4).
%       Unit: mm.
%   plmt - GIA change at the given dates in spherical harmonic format
%       Size: (nModes, 4, nDates).
%       Unit: mm.
%   plmtU, plmtL - Upper and lower bounds, or [] if unavailable.
%
% Notes
%   ICE6GD (Peltier et al., 2018) and Purcell2016 (ICE6G_ANU) use
%   $GIA/<model>/<model>_VLM.mat, containing lmcosiM in mm/year.
%   ICE-6G_D and case variants resolve to ICE6GD. Files are always loaded
%   from the canonical model directory to keep the model identity explicit.
%   The reader zero-pads coefficients above the stored degree. For most
%   models nModes is addmup(L). Steffen files retain all stored degrees
%   when L is smaller. If the file contains only the grid z, the reader
%   computes coefficients to degree 96 and appends plm to that file.
%
% Data sources
%   Steffen, H. (2021). Surface Deformations from Glacial Isostatic
%       Adjustment Models with Laterally Homogeneous, Compressible Earth
%       Structure (1.0) [Dataset]. Zenodo. doi: 10.5281/zenodo.5560862.
%   Steffen, H., Li, T., Wu, P., Gowan, E. J., Ivins, E., Lecavalier, B.,
%       Tarasov, L., Whitehouse, P. L. (2021). LM17.3 - a global vertical
%       land motion model of glacial isostatic adjustment [dataset].
%       PANGAEA, doi: 10.1594/PANGAEA.932462
%
% See also
%   ulmo.gia.gia2plmt, ulmo.gia.giaz2slept, ulmo.gia.preprocess.lm17_vup
%
% Created by
%   2024/08/15, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/25, En-Chi Lee (williameclee@gmail.com)

function varargout = giaz2plmt(varargin)
    %% Initialisation
    % Parse the inputs
    [model, L, dYear, beQuiet, makePlot] = parseinputs(varargin{:});

    % Loading the model
    if ~isempty(getenv('GIA'))
        inputBaseFolder = getenv('GIA');
    elseif ~isempty(getenv('IFILES'))
        inputBaseFolder = fullfile(getenv('IFILES'), 'GIA');
    end

    if contains(lower(model), 'steffen')
        wPlmt = findsteffendata(model);
        wUPlmt = [];
        wLPlmt = [];
    elseif strcmpi(model, 'lm17.3')
        wPlmt = ulmo.gia.preprocess.lm17_vup;
        wPlmt = wPlmt(wPlmt(:, 1) <= L, :);
        wUPlmt = [];
        wLPlmt = [];
    elseif contains(lower(model), 'caron')
        % Load the Caron model
        inputFolder = fullfile(inputBaseFolder, capitalise(model));
        inputPath = fullfile(inputFolder, [capitalise(model), '_VLM.mat']);
        load(inputPath, 'lmcosiM', 'lmcosiU', 'lmcosiL');
        wPlmt = lmcosiM(lmcosiM(:, 1) <= L, :);
        wUPlmt = lmcosiU(lmcosiU(:, 1) <= L, :);
        wLPlmt = lmcosiL(lmcosiL(:, 1) <= L, :);
    elseif ~isempty(regexp(lower(model), '^ice[-]?6g[_-]?d$', 'once')) || ...
            ~isempty(regexp(lower(model), '^purcell[-_]?2016$', 'once'))
        if startsWith(lower(model), 'ice')
            model = 'ICE6GD';
        else
            model = 'Purcell2016';
        end
        inputPath = fullfile(inputBaseFolder, model, [model, '_VLM.mat']);
        data = load(inputPath, 'lmcosiM');
        wPlmt = data.lmcosiM(data.lmcosiM(:, 1) <= L, :);
        wUPlmt = [];
        wLPlmt = [];
    elseif strncmpi(model, 'selen-', 6) || strncmpi(model, 'selen_', 6)
        model = regexprep(model, 'selen[-_]', '', 'ignorecase');
        inputFolder = fullfile(inputBaseFolder, 'Selen', sprintf("RUN_%s", model));
        inputPath = fullfile(inputFolder, sprintf('%s_VLM.mat', model));

        if ~exist(inputPath, 'file')
            convertSelenModel(inputFolder);
        end

        load(inputPath, 'lmcosiM');
        wPlmt = lmcosiM(lmcosiM(:, 1) <= L, :);
        wUPlmt = [];
        wLPlmt = [];
    else
        error('ULMO:LoadData:FileNotFound', 'Unrecognised model name %s', upper(model));
    end

    if (size(wPlmt, 1) < addmup(L) || ...
            (~isempty(wUPlmt) && size(wUPlmt, 1) < addmup(L)) || ...
            (~isempty(wLPlmt) && size(wLPlmt, 1) < addmup(L))) && ~beQuiet
        warning('Model %s resolution lower than the requested degree %d', model, L);
    end

    if size(wPlmt, 1) < addmup(L)
        [order, degree] = addmon(L);
        wPlmt(1:addmup(L), 1) = degree;
        wPlmt(1:addmup(L), 2) = order;
    end

    if ~isempty(wUPlmt) && size(wUPlmt, 1) < addmup(L)
        [order, degree] = addmon(L);
        wUPlmt(1:addmup(L), 1) = degree;
        wUPlmt(1:addmup(L), 2) = order;
    end

    if ~isempty(wLPlmt) && size(wLPlmt, 1) < addmup(L)
        [order, degree] = addmon(L);
        wLPlmt(1:addmup(L), 1) = degree;
        wLPlmt(1:addmup(L), 2) = order;
    end

    %% Converting the model
    if isscalar(dYear)
        wPlmt(:, 3:4) = dYear .* wPlmt(:, 3:4);
    else
        wPlmt = plm2plmt(wPlmt, dYear);
    end

    if ~isempty(wUPlmt) && ~isempty(wLPlmt)

        if isscalar(dYear)
            wUPlmt(:, 3:4) = dYear .* wUPlmt(:, 3:4);
            wLPlmt(:, 3:4) = dYear .* wLPlmt(:, 3:4);
        else
            wUPlmt = plm2plmt(wUPlmt, dYear);
            wLPlmt = plm2plmt(wLPlmt, dYear);
        end

    end

    %% Collecting and displaying outputs
    varargout = {wPlmt, wUPlmt, wLPlmt};

    if nargout > 0 || ~makePlot
        return
    end

    plotdispmap(wPlmt, dYear, model)
end

%% Subfunctions
function varargout = parseinputs(varargin)
    % Allow skipping the time argument
    if nargin > 0 && ...
            (ischar(varargin{1}) || isstring(varargin{1}) || iscell(varargin{1}))
        varargin(2:end + 1) = varargin;
        varargin{1} = [];
    end

    % Parse the inputs
    modelD = 'Steffen_ice6g_vm5a';
    LD = 18;
    p = inputParser;
    addOptional(p, 'Time', [], ...
        @(x) isnumeric(x) || isdatetime(x) || isduration(x) || isempty(x));
    addOptional(p, 'Model', modelD, ...
        @(x) ischar(x) || (iscell(x) && length(x) == 3) || isempty(x));
    addOptional(p, 'L', LD, ...
        @(x) isnumeric(x) || isempty(x));
    % Quiet by default because this function itself does not display anything
    addParameter(p, 'BeQuiet', true, @(x) istruefalse(x));
    addParameter(p, 'MakePlot', true, @(x) istruefalse(x));

    parse(p, varargin{:});
    time = p.Results.Time;
    model = conddefval(p.Results.Model, modelD);
    L = conddefval(p.Results.L, LD);
    beQuiet = logical(p.Results.BeQuiet);
    makePlot = logical(p.Results.MakePlot);

    % Format the time into change in years
    if isempty(time)
        dYear = 1;
    elseif isscalar(time) && isnumeric(time)
        dYear = time;
    elseif isvector(time) && isnumeric(time)
        dYear = (time - time(1)) / days(years(1));
    elseif isvector(time) && isdatetime(time)
        dYear = years(time - time(1));
    elseif isduration(time)
        dYear = years(time);
    end

    % Format the model name
    if iscell(model)

        if ~strcmpi(model{1}, 'Steffen')
            error('Unrecognised model name %s, only STEFFEN is supported at the moment', ...
                upper(model{1}));
        elseif ~ismember(model{2}, {'anu-ice', 'ice6g', 'ice7g'})
            error('Unrecognised ice model %s', upper(model{2}));
        end

        % Make sure the model name is capitalised
        model{1} = capitalise(model{1});
        % Assemble the model name
        model = sprintf('%s_%s_%s', model{1}, model{2}, model{3});

    end

    varargout = {model, L, dYear, beQuiet, makePlot};

end

function plm = findsteffendata(model)
    %% Finding the model data
    if isfile(model)
        % If the model is a path, load it directly
        inputPath = model;
    else
        % Otherwise, find the model in the GIA folder
        % Find if the GIA folder exists
        if ~isempty(getenv('GIA'))
            inputFolder = getenv('GIA');
        elseif ~isempty(getenv('IFILES'))
            inputFolder = fullfile(getenv('IFILES'), 'GIA');
        else
            error( ...
                ['GIA folder not found', newline, ...
                 'It should be kept at $IFILES/GIA/ or $GIA/', newline, ...
             'Use SETENV to specify the environment path']);
        end

        inputFolder = fullfile(inputFolder, 'Steffen21');

        % Get the appropriate file name
        model = replace(model, 'Steffen_', '');
        model = replace(model, 'steffen_', '');
        model = [model, '_vup.mat'];
        inputFile = model;

        inputPath = fullfile(inputFolder, inputFile);

        % Make sure the file exists
        if exist(inputPath, 'file') ~= 2
            error('Slepian:LoadData:FileNotFound', ...
                'Model %s not found at %s', upper(model), inputPath);
        end

    end

    %% Loading the model
    load(inputPath, 'z', 'plm');

    if exist('plm', 'var')
        return
    else
        plm = xyz2plm_new(flip(z'), 96, "BeQuiet", true);
        save(inputPath, 'plm', '-append');
    end

end

function plmt = plm2plmt(plm, multplicationFactor)
    % Put the time dimension in the third dimension
    tShape = [1, 1, length(multplicationFactor)];
    multplicationFactor = reshape(multplicationFactor, tShape);

    % Preallocate the output
    plmt = zeros([size(plm), length(multplicationFactor)]);
    % Copy the degree and order
    plmt(:, 1:2, :) = repmat(plm(:, 1:2), tShape);
    % Multiply the coefficients by the year change
    plmt(:, 3:4, :) = multplicationFactor .* plm(:, 3:4);
end

function plotdispmap(wPlmt, dYear, model)
    % Get the change rate
    if ~isscalar(dYear)
        wPlmt = squeeze(wPlmt(:, :, end));
        dYear = dYear(end);
    end

    meshSize = 1;
    [wXY, lon, lat] = plm2xyz(wPlmt, meshSize, "BeQuiet", true);

    % Get the coastlines
    coastLonlat = ulmo.region.gshhscoastline('c', 'LonOrigin', 180, "BeQuiet", true);

    % Get the colour scheme and limits
    [cLim, cStep] = optimalclim(wXY, 'Percentile', 1);
    wXY = max(min(wXY, cLim(2)), cLim(1));

    % Protect underscore in model name
    model = strrep(model, '_', '\_');

    figTitle = sprintf('GIA vertical displacement in %s year(s)', num2str(dYear));

    figure(999)
    clf
    set(gcf, "NumberTitle", "off", "Name", ...
        sprintf('%s (%s)', figTitle, upper(mfilename)))
    title([figTitle, newline, sprintf('Model: %s', model)])

    [~, cLevels] = loadcbar(cLim, cStep, ...
        "Title", 'Vertical displacement [mm]', ...
        "Colormap", 'temperature anomaly');

    hold on
    contourf(lon, lat, wXY, cLevels, "LineStyle", 'none');
    ulmo.plot.plotqdm(coastLonlat, 'k');
    hold off
end

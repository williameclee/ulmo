%% GIA2PLMT - Reads GIA surface load or geoid height as spherical harmonic coefficients.
%
% Syntax
%   plmt = ulmo.gia.gia2plmt(model)
%   plmt = ulmo.gia.gia2plmt(days, model)
%   plmt = ulmo.gia.gia2plmt(time, model)
%   plmt = ulmo.gia.gia2plmt(time, model, L)
%   plmt = ulmo.gia.gia2plmt(__, 'Name', Value)
%   [plmt, plmtU, plmtL] = ulmo.gia.gia2plmt(__)
%
% Omit time to obtain the change over one year.
%
% Input arguments
%   model - Name of the GIA model
%         - 'ICE6GD': Peltier et al. (2018) ICE-6G_D (VM5a).
%         - 'Purcell2016': Purcell et al. (2016) ICE6G_ANU.
%         - 'Steffen_ice6g_vm5a': A model computed by H. Steffen using the
%           ice6g ice model and vm5a viscosity profile. Other models from
%           this dataset are also available and use the original naming
%           scheme. For example, 'Steffen_anu-ice_i72'.
%           This family of models can also be specified as a cell array,
%           e.g. {'Steffen', 'ice6g', 'vm5a'}.
%         - 'LM17.3': A model based on the data from the LM17.3 dataset.
%         - 'SELEN-modelname': A model from the SELEN software.
%         - 'Paulson07': A model based on the ICE-5G ice load model of
%           Peltier (2004). Suitable for both Antarctica and Greenland. As
%           corrected by Geruo A and J. Wahr.
%           Please avoid using this model for oceans.
%         - 'Wangetal08': A model based on the older ICE-4G ice model, and
%           viscosity which varies laterally. Suitable for Greenland.
%         - 'IJ05_R2': A model based on the Ivins et al. (2013) ice model.
%           Suitable for Antarctica.
%         - 'IJ05': A model based on the Ivins and James (2005) ice model.
%           Suitable for Antarctica.
%         - 'W12a_v1': A 'best' model from Whitehouse et al. (2012).
%           Suitable only for Antarctica.
%       The input can also be the path to the model file.
%       Default model: 'Caron18'.
%   days - Elapsed time in days for a single change.
%   time - Dates as a datetime or serial date number vector. Changes
%       are relative to the first date.
%   L (optional) - Maximum spherical harmonic degree. The reader truncates
%       or zero-pads the coefficients and bounds to this degree.
%       Default value: [] (native degree).
%   Unit (name-value) - Output quantity. Use 'SD' or 'massdensity' for
%       surface load and 'POT' or 'geoid' for geoid height.
%       Default value: 'SD'.
%   OutputFormat (name-value) - Position of the time dimension.
%       Default value: 'timefirst'.
%   BeQuiet (name-value) - Whether to suppress progress messages.
%       Default value: false.
%
% Output arguments
%   plmt - Degree, order, cosine and sine coefficients. For a time
%       series, nModes is the number of degree and order pairs.
%       Size: (nModes, 4) for a single change in 'timefirst' format.
%       Size: (4, 1, nModes) for a single change in 'traditional' format.
%       Size: (nDates, nModes, 4) for 'timefirst' time series.
%       Size: (nModes, 4, nDates) for 'traditional' time series.
%       Unit: kg/m^2 for surface load or m for geoid height.
%   plmtU, plmtL - Upper and lower bounds in the same layout, or []
%       when the model provides no bounds.
%
% Input files
%   Model MAT files contain lmcosiM and optional lmcosiU and lmcosiL.
%   The reader searches $GIA or, if unset, $IFILES/GIA.
%
% Output files
%   If only the other quantity is available, the reader saves the
%   converted coefficients and available bounds at the requested path.
%
% Data sources
%   Paulson, A., S. Zhong, and J. Wahr. (2007). Inference of mantle
%       viscosity from GRACE and relative sea level data, Geophys. J. Int.
%       171, 497–508. doi: 10.1111/j.1365-246X.2007.03556.x
%   Geruo, A., Wahr, J. & Zhong, S. (2013). Computations of the
%       viscoelastic response of a 3-D compressible Earth to surface
%       loading: An application to Glacial Isostatic Adjustment in
%       Antarctica and Canada. Geophys. J. Int. 192, 557-572.
%   Ivins, E. R., T. S. James, J. Wahr, E. J. O. Schrama, F. W. Landerer,
%       and K. M. Simon. (2013). Antarctic contribution to sea level rise
%       observed by GRACE with improved GIA correction, Journal of
%       Geophysical Research: Solid Earth, vol. 118, 3126-3141, doi:
%       10.1002/jgrb.50208
%   Ivins, E. R., T. S. James. (2005). Antarctic glacial isostatic
%       adjustment: a new assessment, Antarctic Science, vol. 17(4),
%       541-553,  doi: 10.1017/S0954102005002968
%   Wang, H., P. Wu, and W. van der Wal. (2018). Using postglacial sea
%       level, crustal velocities and gravity-rate-of-change to constrain
%       the influence of thermal effects on mantle lateral heterogeneities,
%       Journal of Geodynamics 46, 104-117. doi: 10.1016/j.jog.2008.03.003
%   Whitehouse, P. L., Bentley, M. J., Milne, G. A., King, M. A., Thomas,
%       I. D. (2012). A new glacial isostatic adjustment model for
%       Antarctica: calibrated and tested using observations of relative
%       sea-level change and present-day uplift rates. Geophysical Journal
%       International 190, 1464-1482. doi:10.1111/j.1365-246X.2012.05557.x
%   Steffen, H. (2021). Surface Deformations from Glacial Isostatic
%       Adjustment Models with Laterally Homogeneous, Compressible Earth
%       Structure (1.0) [dataset]. Zenodo. doi: 10.5281/zenodo.5560862.
%   Steffen, H., Li, T., Wu, P., Gowan, E. J., Ivins, E., Lecavalier, B.,
%       Tarasov, L., Whitehouse, P. L. (2021). LM17.3 - a global vertical
%       land motion model of glacial isostatic adjustment [dataset].
%       PANGAEA, doi: 10.1594/PANGAEA.932462
%
% See also
%   ulmo.gia.gia2slept, ulmo.gia.giaz2plmt
%
% Created by
%   2024/08/15, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

function varargout = gia2plmt(varargin)
    %% Initialisation
    [time, model, L, unit, outputFmt, beQuiet, callChain] = ...
        parseinputs(varargin{:});

    %% Loading the model
    % Load this data (saved as lmcosiM)

    inputPath = finddatafile(model, unit);
    inputUnit = unit;

    if exist(inputPath, 'file')

        if beQuiet
            warning('off', 'MATLAB:load:variableNotFound');
        end

        data = load(inputPath, 'lmcosiM', 'lmcosiU', 'lmcosiL');

        if ~beQuiet
            fprintf('[Slepian>%s] Loaded %s\n', ...
                ulmo.util.formatCallChain(callChain), ...
                ulmo.util.formatFileLink(inputPath, sprintf('%s GIA model', upper(model))));
        end

    else

        switch unit
            case 'SD'
                inputUnit = 'POT';
            case 'POT'
                inputUnit = 'SD';
        end

        altInputPath = finddatafile(model, inputUnit);

        if ~exist(altInputPath, 'file')
            error('ULMO:LoadData:FileNotFound', ...
                'GIA model %s not found at expected location:\n%s or %s', ...
                upper(model), inputPath, altInputPath);
        end

        data = load(altInputPath, 'lmcosiM', 'lmcosiU', 'lmcosiL');

        if ~beQuiet
            fprintf('[Slepian>%s] Loaded %s\n', ...
                ulmo.util.formatCallChain(callChain), ...
                ulmo.util.formatFileLink(altInputPath, sprintf('%s GIA model', upper(model))));
        end

    end

    if strcmp(unit, 'SD')
        data.lmcosiM(1, 3) = 0; % Ensure the mean is zero
    end

    hasBounds = isfield(data, 'lmcosiU') && isfield(data, 'lmcosiL');

    %% Some additional processing
    % Convert unit
    if ~strcmp(unit, inputUnit)
        data.lmcosiM = convertgravity(data.lmcosiM, inputUnit, unit);

        if hasBounds
            data.lmcosiU = convertgravity(data.lmcosiU, inputUnit, unit);
            data.lmcosiL = convertgravity(data.lmcosiL, inputUnit, unit);
        end

    end

    % Convert to SSH (i.e. find spatially constant term)
    if strcmp(unit, 'POT')

        if abs(data.lmcosiM(1, 3)) < 1e-7
            data.lmcosiM(1, 3) = 0;
        end

        try
            Linput = max(data.lmcosiM(:, 1));
            vlmLmcosi = ulmo.gia.giaz2plmt(model, Linput);
            vlmLmcosi(:, 3:4) = vlmLmcosi(:, 3:4) * 1e-3; % mm/yr -> m/yr
            rslLmcosi = data.lmcosiM;
            rslLmcosi(:, 3:4) = data.lmcosiM(:, 3:4) - vlmLmcosi(1:size(data.lmcosiM, 1), 3:4);
            oceanDomain = ulmo.GeoRegion('alloceans', "Buffer", 0.5);
            rslLmcosi = localise(rslLmcosi, oceanDomain, 60, "BeQuiet", true);
            data.lmcosiM(1, 3) = data.lmcosiM(1, 3) - rslLmcosi(1, 3) / oceanDomain.SphArea;
        catch ME

            switch model
                case 'Paulson07'
                    data.lmcosiM(1, 3) = -1.4e-4;
                    warning('ULMO:LoadData:FunctionExternalFailuse', ...
                        '%s failed to load GIAZ2PLMT for model %s, cannot convert POT to SSH, genetic value of %.5f is used\n(Error: %s)', ...
                        upper(mfilename), upper(model), data.lmcosiM(1, 3), ME.message);
                case 'A13'
                    data.lmcosiM(1, 3) = -1.3e-4;
                    warning('ULMO:LoadData:FunctionExternalFailuse', ...
                        '%s failed to load GIAZ2PLMT for model %s, cannot convert POT to SSH, genetic value of %.5f is used\n(Error: %s)', ...
                        upper(mfilename), upper(model), data.lmcosiM(1, 3), ME.message);
                otherwise
                    warning('ULMO:LoadData:FunctionExternalFailuse', ...
                        '%s failed to load GIAZ2PLMT for model %s, cannot convert POT to SSH\n(Error: %s)', ...
                        upper(mfilename), upper(model), ME.message);
            end

        end

    end

    % Save result to inputpath if previously not found
    if ~exist(inputPath, 'file')

        if ~exist(fileparts(inputPath), 'dir')
            mkdir(fileparts(inputPath));
        end

        save(inputPath, '-struct', 'data', 'lmcosiM');

        if hasBounds
            save(inputPath, '-struct', 'data', 'lmcosiU', 'lmcosiL', '-append');
        end

        if ~beQuiet
            fprintf('[Slepian>%s] Saved %s\n', ...
                ulmo.util.formatCallChain(callChain), ...
                ulmo.util.formatFileLink(inputPath, sprintf('%s GIA model', upper(model))));
        end

    end

    % Resize the model and any supplied bounds to the requested degree.
    if ~isempty(L)

        if ~beQuiet && size(data.lmcosiM, 1) < addmup(L)
            warning('ULMO:LoadData:InsufficientResolution', ...
                'Model %s resolution lower than the requested degree %d', model, L);
        end

        fields = "lmcosiM";

        if hasBounds
            fields = [fields, "lmcosiU", "lmcosiL"];
        end

        for field = fields
            source = data.(field);
            data.(field) = cast(ensureplmdegree(source, L, 'traditional'), 'like', source);
        end

    end

    % Time
    if isempty(time) || isscalar(time)
        % If time is scalar, interpret it as the day change
        if isempty(time)
            deltaYear = 1;
        else
            deltaYear = time / days(years(1));
        end

        GIAt = data.lmcosiM;
        GIAt(:, 3:4) = deltaYear * GIAt(:, 3:4);

        if hasBounds
            GIAtU = data.lmcosiU;
            GIAtU(:, 3:4) = deltaYear * GIAtU(:, 3:4);
            GIAtL = data.lmcosiL;
            GIAtL(:, 3:4) = deltaYear * GIAtL(:, 3:4);
        end

    else
        % Otherwise, interpret it as a vector of dates (in datenum format)
        % Reference the date string to the first date
        deltaYear = (time - time(1)) / days(years(1));

        GIAt = plm2plmt(data.lmcosiM, deltaYear);

        if hasBounds
            GIAtU = plm2plmt(data.lmcosiU, deltaYear);
            GIAtL = plm2plmt(data.lmcosiL, deltaYear);
        end

    end

    %% Collecting outputs
    switch outputFmt
        case 'timefirst'
            % Do nothing
        case 'traditional'
            GIAt = permute(GIAt, [2, 3, 1]);
    end

    if ~hasBounds
        GIAtU = [];
        GIAtL = [];

        if nargout > 1 && ~beQuiet
            warning('ULMO:gia2plmt:NoBoundsToReturn', ...
                'Upper and lower bounds are not available for model %s', upper(model));
        end

    else

        switch outputFmt
            case 'timefirst'
                % Do nothing
            case 'traditional'
                GIAtU = permute(GIAtU, [2, 3, 1]);
                GIAtL = permute(GIAtL, [2, 3, 1]);
        end

    end

    varargout = {GIAt, GIAtU, GIAtL};

    if nargout > 0
        return
    end

    %% Plotting
    plotgiamap(GIAt, time, deltaYear, model, unit)
end

%% Subfunctions
function varargout = parseinputs(varargin)
    dfOpts.model = 'Caron18';

    % Allow skipping the time argument
    if nargin > 0 && ...
            (ischar(varargin{1}) || isstring(varargin{1}) || iscell(varargin{1}))
        varargin(2:end + 1) = varargin;
        varargin{1} = [];
    end

    ip = inputParser;
    addOptional(ip, 'Time', [], ...
        @(x) isnumeric(x) || isdatetime(x) || isempty(x) || isduration(x));
    addOptional(ip, 'Model', dfOpts.model, ...
        @(x) ischar(x) || (iscell(x) && length(x) == 3) || isempty(x));
    addOptional(ip, 'L', [], ...
        @(x) (isnumeric(x) && isscalar(x) && x > 0) || isempty(x));
    addParameter(ip, 'BeQuiet', false, ...
        @(x) islogical(x) || isnumeric(x));
    addParameter(ip, 'Unit', 'SD', ...
        @(x) ischar(validatestring(x, {'massdensity', 'geoid', 'SD', 'POT', 'geo'})));
    addParameter(ip, 'OutputFormat', 'timefirst', ...
        @(x) ischar(validatestring(x, {'timefirst', 'traditional'})));
    addParameter(ip, 'CallChain', {}, ...
        @(x) iscell(x));

    parse(ip, varargin{:});
    time = ip.Results.Time;
    model = conddefval(ip.Results.Model, dfOpts.model);
    L = ip.Results.L;
    beQuiet = ip.Results.BeQuiet;
    unit = ip.Results.Unit;
    outputFmt = ip.Results.OutputFormat;
    callChain = [ip.Results.CallChain, {['ulmo.gia.', mfilename]}];

    if isdatetime(time)
        time = datenum(time); %#ok<DATNM>
    elseif isduration(time)
        time = days(time);
    end

    if iscell(model)

        if ~strcmpi(model{1}, 'Steffen')
            error('Unrecognised model name %s', upper(model{1}));
        elseif ~ismember(model{2}, {'anu-ice', 'ice6g', 'ice7g'})
            error('Unrecognised ice model %s', upper(model{2}));
        end

        model = sprintf('%s_%s_%s', model{1}, model{2}, model{3});

    end

    if ~isempty(regexp(lower(model), '^ice[-]?6g[_-]?d$', 'once'))
        model = 'ICE6GD';
    elseif ~isempty(regexp(lower(model), '^purcell[-_]?2016$', 'once'))
        model = 'Purcell2016';
    elseif startsWith(lower(model), {'paulson', 'caron'})
        model(1) = upper(model(1));
    end

    if L ~= round(L)
        warning('ULMO:gia2plmt:InvalidInput:NonIntegerDegree', ...
            'The degree L must be an integer. Rounding to %d', round(L));
        L = round(L);
    end

    switch lower(unit)
        case {'massdensity', 'sd'}
            unit = 'SD';
        case {'geoid', 'pot', 'geo'}
            unit = 'POT';
    end

    varargout = {time, model, L, unit, outputFmt, beQuiet, callChain};

end

function inputPath = finddatafile(model, unit)

    if isfile(model)
        inputPath = model;
        return
    end

    if ~isempty(getenv('GIA'))
        inputFolder = getenv('GIA');
    elseif ~isempty(getenv('IFILES'))
        inputFolder = fullfile(getenv('IFILES'), 'GIA');
    else
        error('GIA folder not found')
    end

    modelSource = "NaN";

    if strncmp(model, 'Morrow', 6)
        inputFolder = fullfile(inputFolder, model(1:6));
    elseif strncmpi(model, 'Steffen', 7)
        inputFolder = fullfile(inputFolder, 'Steffen21');
    elseif strncmpi(model, 'selen-', 6) || strncmpi(model, 'selen_', 6)
        modelSource = "selen";
        model = regexprep(model, 'selen[-_]', '', 'ignorecase');
        inputFolder = fullfile(inputFolder, 'Selen', sprintf("RUN_%s", model));
    elseif strcmp(model, 'LM17.3')
        inputFolder = fullfile(inputFolder, 'LM17.3');

        if exist(inputFolder, 'dir') ~= 7
            mkdir(inputFolder)
        end

    else
        inputFolder = fullfile(inputFolder, model);
    end

    % And the appropriate name
    inputPath = fullfile(inputFolder, sprintf('%s_%s.mat', model, unit));

    if ~exist(inputPath, 'file') && strcmpi(modelSource, "selen")
        convertSelenModel(inputFolder);
    end

end

function plmt = plm2plmt(plm, deltaYear)
    plmt = zeros([length(deltaYear), size(plm)]);

    plmt(:, :, 1:2) = repmat(reshape( ...
        plm(:, 1:2), [1, length(plm), 2]), [length(deltaYear), 1, 1]);
    plmt(:, :, 3:4) = ...
        deltaYear(:) .* reshape(plm(:, 3:4), [1, length(plm), 2]);
    plmt = squeeze(plmt);

end

function plotgiamap(GIAt, time, deltaYear, model, outputField)
    % Get the change rate
    if isempty(deltaYear)
        deltaYear = 1;
    else
        deltaYear = deltaYear(end);
    end

    if isempty(time) || isscalar(time)
        GIAchange = GIAt;
    else
        GIAchange = squeeze(GIAt(end, :, :) - GIAt(1, :, :));
        GIAchange(:, 1:2) = GIAt(1, :, 1:2);
    end

    [GIAmesh, lon, lat] = plm2xyz(GIAchange, "BeQuiet", true);

    % Get the coastlines
    coastLonlat = ulmo.region.gshhscoastline('c', 'LonOrigin', 180, "BeQuiet", true);

    [cLim, cStep] = optimalclim(GIAmesh, 'Percentile', 1);
    GIAmesh = max(min(GIAmesh, cLim(2)), cLim(1));

    figure(999)
    % Protect underscore in model name
    model = strrep(model, '_', '\_');
    set(gcf, "NumberTitle", "off", "Name", ...
        sprintf('GIA change in %.1f year(s) (%s)', deltaYear, upper(mfilename)))
    clf

    title(sprintf('Model: %s', model))

    switch outputField
        case {'massdensity', 'SD'}
            cLabel = 'Surface mass density [kg/m^2]';
        case {'geoid', 'POT'}
            cLabel = 'Geoid rate [m/s]';
    end

    [~, cLevels] = loadcbar(cLim, cStep, ...
        "Title", cLabel, ...
        "Colormap", 'temperature anomaly');

    hold on
    contourf(lon, lat, GIAmesh, cLevels, "LineStyle", 'none');
    ulmo.plot.plotqdm(coastLonlat, 'k');
    hold off
end

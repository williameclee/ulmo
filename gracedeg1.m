%% GRACEDEG1 - Reads and formats the degree-1 spherical harmonic correction from GRACE TN-13.
%
% Syntax
%   [deg1Plmt, deg1StdPlmt, dates] = GRACEDEG1()
%   [deg1Plmt, deg1StdPlmt, dates] = GRACEDEG1(Pcenter)
%   [deg1Plmt, deg1StdPlmt, dates] = GRACEDEG1(Pcenter, Rlevel)
%   [deg1Plmt, deg1StdPlmt, dates] = GRACEDEG1({Pcenter, Rlevel, ...})
%   [deg1Plmt, deg1StdPlmt, dates] = GRACEDEG1(__, Name=Value)
%
% Input arguments
%   Pcenter (optional) - GRACE data centre ('CSR', 'GFZ' or 'JPL').
%       Default centre: 'CSR'. A source cell supplies the centre and release
%       in its first two elements.
%   Rlevel (optional) - Release label ('RL04', 'RL05' or 'RL06') or a
%       numeric release from 4 up to but excluding 7. Numeric releases use
%       their integer part, e.g. 6.3 selects 'RL06'. Only RL06 is guaranteed.
%       Default release: 'RL06'.
%   TimeFormat (name-value) - Format of the epoch midpoints.
%       Supported formats: 'datetime' and 'datenum'.
%       Default time format: 'datetime'.
%   OutputFormat (name-value) - Axis order of the coefficient arrays.
%       Supported formats: 'timefirst' and 'traditional'.
%       Default output format: 'timefirst'.
%   ForceNew (name-value) - Refresh mode.
%       false reuses a complete cache, 0.5 checks file timestamps and true
%       refreshes the RL06 source and reprocesses it. Older releases use local files.
%       Default refresh mode: 0.5.
%   SaveData (name-value) - Whether to save the processed coefficients and dates.
%       Default setting: true.
%   BeQuiet (name-value) - Whether to suppress progress messages.
%       Default setting: false.
%   CallChain (name-value) - String vector of caller names in call order.
%       Default call chain: strings(1, 0).
%
% Output arguments
%   deg1Plmt - Degree-1 potential coefficients, indexed by epoch, order and field.
%       Orders: 0 and 1. Fields: degree, order, cosine coefficient and sine coefficient.
%       Size: (nEpochs, 2, 4) for 'timefirst' or (2, 4, nEpochs) for 'traditional'.
%   deg1StdPlmt - Same layout, with the coefficient standard deviations in fields 3 and 4.
%   dates - Column of epoch midpoints as datetime values or serial date numbers.
%       Size: (nEpochs, 1).
%
% Output file content
%   deg1Plmt - Degree-1 coefficients in (epoch, order, field) order.
%   deg1StdPlmt - Standard deviations in the same layout as deg1Plmt.
%   dates - Column of datetime epoch midpoints.
%
% See also
%   DOWNLOADGRACETN13, GRACE2PLMT_NEW, SOLVEDEG1
%
% Data sources
%   For CSR RL 6.3, the GRACE/GRACE-FO Technical Note 13 is available at
%       https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/TN-13_GEOC_CSR_RL0603.txt
%   For GFZ RL 6.3, the GRACE/GRACE-FO Technical Note 13 is available at
%       https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/TN-13_GEOC_GFZ_RL0603.txt
%   For JPL RL 6.1, the GRACE/GRACE-FO Technical Note 13 is available at
%       https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/TN-13_GEOC_JPL_RL0601.txt
%       More recent versions of the JPL may be available after the time of this documentation.
%
% Last modified
%   2026/12/04, En-Chi Lee (williameclee@gmail.com)
%   2021/11/18, Chris Harig (charig@arizona.edu)

function [deg1Plmt, deg1StdPlmt, dates] = gracedeg1(Pcenter, Rlevel, options)

    arguments (Input)
        Pcenter {mustBeA(Pcenter, {'char', 'string', 'cell'})} = 'CSR'
        Rlevel {mustBeA(Rlevel, {'char', 'string', 'numeric'})} = 'RL06'
        options.TimeFormat (1, 1) string = "datetime"
        options.OutputFormat (1, 1) string = "timefirst"
        options.ForceNew (1, 1) {mustBeNumericOrLogical, mustBeMember(options.ForceNew, [0, 0.5, 1])} = 0.5
        options.SaveData (1, 1) {mustBeNumericOrLogical} = true
        options.BeQuiet (1, 1) {mustBeNumericOrLogical} = false
        options.CallChain (1, :) string {mustBeNonmissing} = strings(1, 0)
    end

    arguments (Output)
        deg1Plmt (:, :, :) {mustBeA(deg1Plmt, 'double')}
        deg1StdPlmt (:, :, :) {mustBeA(deg1StdPlmt, 'double')}
        dates (:, 1) {mustBeA(dates, {'datetime', 'double'})}
    end

    if iscell(Pcenter)
        if nargin > 1 || numel(Pcenter) < 2
            error('ULMO:gracedeg1:InvalidSource', ...
                'Supply the centre and release together in the source cell or as separate arguments.');
        end
        Rlevel = Pcenter{2};
        Pcenter = Pcenter{1};
    end
    Pcenter = validatestring(Pcenter, {'CSR', 'GFZ', 'JPL'});
    Rlevel = normaliseGraceRelease(Rlevel);
    timeFormat = string(validatestring(options.TimeFormat, ["datetime", "datenum"]));
    outputFormat = string(validatestring(options.OutputFormat, ["timefirst", "traditional"]));
    forceNew = uint8(double(options.ForceNew) * 2);
    beQuiet = logical(options.BeQuiet);
    callChain = [options.CallChain, string(mfilename)];

    inputPath = getInputFile(Pcenter, Rlevel);
    outputPath = regexprep(inputPath, '\.txt$', '.mat');

    % Check if the output file already exists and is newer than the input
    vars = {'deg1Plmt', 'deg1StdPlmt', 'dates'};

    if exist(outputPath, 'file') && ...
            (forceNew == 0 || ...
            (forceNew == 1 && isolder(inputPath, outputPath, false))) && ...
            all(ismember(vars, who('-file', outputPath)))
        data = load(outputPath, vars{:});

        if ~beQuiet
            fprintf('[ULMO>%s] Loaded %s.\n', ...
                callchaintext(callChain), filehref(outputPath, 'degree-1 data'));
        end

        [deg1Plmt, deg1StdPlmt, dates] = ...
            formatoutput(data.deg1Plmt, data.deg1StdPlmt, data.dates, timeFormat, outputFormat);

        return
    end

    %% Reading the data
    if Rlevel == "RL06"
        if ~isfile(inputPath) || forceNew == 2
            try
                inputPath = downloadGraceTN13(Pcenter, BeQuiet=beQuiet, CallChain=callChain);
            catch exception
                % A failed refresh can still use the previous local file.
                if ~isfile(inputPath)
                    rethrow(exception)
                end
            end
            outputPath = regexprep(inputPath, '\.txt$', '.mat');
        end
    elseif ~isfile(inputPath)
        error('GRACEDEG1:RemoteDataNotAvailable', ...
            'Remote data for %s are unavailable. Expected local file %s.', Rlevel, inputPath);
    end

    data = fileread(inputPath);
    dataBarrier = 'end of header ===============================================================================';
    data = strsplit(data, dataBarrier);
    data = data{2};
    data = textscan(data, '%s%d%d%f%f%f%f%s%s%d');

    %% Recasting data
    % Load the date
    deg1data = [double(data{2}), double(data{3}), data{4}, data{5}, data{6}, data{7}];
    inputStartDates = datetime(data{8}, ...
        "InputFormat", 'yyyyMMdd.hhmm', "Format", 'yyyy/MM/dd hh:mm');
    inputEndDates = datetime(data{9}, ...
        "InputFormat", 'yyyyMMdd.hhmm', "Format", 'yyyy/MM/dd hh:mm');
    inputMeanDates = mean([inputStartDates, inputEndDates], 2);
    [dates, ~, inputDateId] = unique(inputMeanDates, 'sorted');

    % Recast the data to lmcosi format
    deg1Plmt = zeros([length(dates), 2, 4]);
    deg1StdPlmt = zeros([length(dates), 2, 4]);

    for iData = 1:size(deg1data, 1)
        deg1Plmt(inputDateId(iData), 1 + deg1data(iData, 2), :) = ...
            deg1data(iData, [1, 2, 3, 4]);
        deg1StdPlmt(inputDateId(iData), 1 + deg1data(iData, 2), :) = ...
            deg1data(iData, [1, 2, 5, 6]);
    end

    % Create a save file
    if options.SaveData
        save(outputPath, 'deg1Plmt', 'deg1StdPlmt', 'dates')

        if ~beQuiet
            fprintf('[ULMO>%s] Saved %s.\n', ...
                callchaintext(callChain), filehref(outputPath, 'degree-1 data'));
        end

    end

    % Collect output
    [deg1Plmt, deg1StdPlmt, dates] = ...
        formatoutput(deg1Plmt, deg1StdPlmt, dates, timeFormat, outputFormat);
end

%% Subfunctions
% Prefer an existing RL06 text file. A cache can also be used on its own.
function inputPath = getInputFile(Pcenter, Rlevel)

    arguments (Input)
        Pcenter (1, 1) string {mustBeMember(Pcenter, ["CSR", "GFZ", "JPL"])}
        Rlevel (1, 1) string {mustBeMember(Rlevel, ["RL04", "RL05", "RL06"])}
    end

    arguments (Output)
        inputPath (1, 1) string
    end

    folder = getGraceFolderPath('Degree1');
    if ~strcmp(Rlevel, 'RL06')
        inputPath = fullfile(folder, sprintf('deg1_%s_NH.txt', Rlevel));
        return
    end
    pattern = sprintf('TN-13_GEOC_%s_RL06*', Pcenter);
    files = dir(fullfile(folder, [pattern, '.txt']));
    if isempty(files)
        files = dir(fullfile(folder, [pattern, '.mat']));
    end
    if isempty(files)
        inputPath = "";
        return
    end
    % When several releases are present, use the highest published suffix.
    names = sort({files.name});
    [~, stem] = fileparts(names{end});
    inputPath = fullfile(folder, [stem, '.txt']);
end

% Format outputs
function [deg1Plmt, deg1StdPlmt, dates] = ...
        formatoutput(deg1Plmt, deg1StdPlmt, dates, timeFmt, outputFmt)

    if strcmp(timeFmt, 'datenum')
        dates = datenum(dates); %#ok<DATNM>
    end

    if strcmp(outputFmt, 'traditional')
        deg1Plmt = permute(deg1Plmt, [2, 3, 1]);
        deg1StdPlmt = permute(deg1StdPlmt, [2, 3, 1]);
    end

end

%% GRACEDEG2 - Reads and formats the C20 and C30 spherical harmonic corrections from GRACE TN-14.
%
% Syntax
%   [c2030data, c2030std, dates] = GRACEDEG2()
%   [c2030data, c2030std, dates] = GRACEDEG2(Rlevel)
%   [c2030data, c2030std, dates] = GRACEDEG2({Pcenter, Rlevel, ...})
%   [c2030data, c2030std, dates] = GRACEDEG2(__, Name=Value)
%
% Input arguments
%   Rlevel (optional) - Release label ('RL04', 'RL05' or 'RL06') or a
%       numeric release from 4 up to but excluding 7. Numeric releases use
%       their integer part, e.g. 6.3 selects 'RL06'. Only RL06 is guaranteed.
%       Default release: 'RL06'.
%       A source cell supplies the release in its second element.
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
%   c2030data - Dimensionless C20 and C30 coefficients, in that order.
%       Size: (nEpochs, 2) for 'timefirst' or (2, nEpochs) for 'traditional'.
%   c2030std - Coefficient standard deviations in the same units and layout.
%   dates - Column of epoch midpoints as datetime values or serial date numbers.
%       Size: (nEpochs, 1).
%
% Output file content
%   c2030data - C20 and C30 coefficients in (epoch, coefficient) order.
%   c2030std - Standard deviations in the same layout as c2030data.
%   dates - Column of datetime epoch midpoints.
%
% See also
%   DOWNLOADGRACETN14
%
% Data sources
%   For release level 6, the GRACE/GRACE-FO Technical Note 14 is available at
%       https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/TN-14_C30_C20_GSFC_SLR.txt
%
% Last modified
%   2026/12/04, En-Chi Lee (williameclee@gmail.com)
%   2021/11/11, Chris Harig (charig@arizona.edu)

function [c2030data, c2030std, dates] = gracedeg2(Rlevel, options)

    arguments (Input)
        Rlevel {mustBeA(Rlevel, {'char', 'string', 'numeric', 'cell'})} = 'RL06'
        options.TimeFormat (1, 1) string = "datetime"
        options.OutputFormat (1, 1) string = "timefirst"
        options.ForceNew (1, 1) {mustBeNumericOrLogical, mustBeMember(options.ForceNew, [0, 0.5, 1])} = 0.5
        options.SaveData (1, 1) {mustBeNumericOrLogical} = true
        options.BeQuiet (1, 1) {mustBeNumericOrLogical} = false
        options.CallChain (1, :) string {mustBeNonmissing} = strings(1, 0)
    end

    arguments (Output)
        c2030data (:, :) {mustBeA(c2030data, 'double')}
        c2030std (:, :) {mustBeA(c2030std, 'double')}
        dates (:, 1) {mustBeA(dates, {'datetime', 'double'})}
    end

    if iscell(Rlevel)
        if numel(Rlevel) < 2
            error('ULMO:gracedeg2:InvalidSource', 'The second source cell element must contain the release.');
        end
        Rlevel = Rlevel{2};
    end
    Rlevel = normaliseGraceRelease(Rlevel);
    timeFormat = string(validatestring(options.TimeFormat, ["datetime", "datenum"]));
    outputFormat = string(validatestring(options.OutputFormat, ["timefirst", "traditional"]));
    forceNew = uint8(double(options.ForceNew) * 2);
    beQuiet = logical(options.BeQuiet);
    callChain = [options.CallChain, string(mfilename)];

    [inputPath, outputPath] = getIOfiles(Rlevel);

    vars = {'c2030data', 'c2030std', 'dates'};

    if exist(outputPath, 'file') && ...
            (forceNew == 0 || ...
            forceNew == 1 && isolder(inputPath, outputPath, false)) && ...
            all(ismember(vars, who('-file', outputPath)))
        data = load(outputPath, 'c2030data', 'c2030std', 'dates');

        if ~beQuiet
            fprintf('[ULMO>%s] Loaded %s.\n', ...
                callchaintext(callChain), filehref(outputPath, 'C20/C30 data'));
        end

        [c2030data, c2030std, dates] = ...
            formatoutput(data.c2030data, data.c2030std, data.dates, timeFormat, outputFormat);
        return
    end

    %% Processing raw data
    if Rlevel == "RL06"
        if ~isfile(inputPath) || forceNew == 2
            try
                inputPath = downloadGraceTN14(BeQuiet=beQuiet, CallChain=callChain);
            catch exception
                % A failed refresh can still use the previous local file.
                if ~isfile(inputPath)
                    rethrow(exception)
                end
            end
            outputPath = regexprep(inputPath, '\.txt$', '.mat');
        end
    elseif ~isfile(inputPath)
        error('GRACEDEG2:RemoteDataNotAvailable', ...
            'Remote data for %s are unavailable. Expected local file %s.', Rlevel, inputPath);
    end

    data = fileread(inputPath);
    dataBarrier = 'Product:\n';
    data = strsplit(data, dataBarrier);
    data = data{2};
    data = textscan(data, repmat('%f', [1, 10]));

    startDates = datetime(data{1}, ...
        "ConvertFrom", 'modifiedjuliandate', "Format", 'yyyy/MM/dd hh:mm');
    endDates = datetime(data{9}, ...
        "ConvertFrom", 'modifiedjuliandate', "Format", 'yyyy/MM/dd hh:mm');
    dates = mean([startDates, endDates], 2);

    c2030data = [data{3}, data{6}];
    c2030std = [data{5}, data{8}] * 1e-10;

    % Create a save file
    if options.SaveData
        save(outputPath, vars{:}, '-v7.3')

        if ~beQuiet
            fprintf('[ULMO>%s] Saved %s.\n', ...
                callchaintext(callChain), filehref(outputPath, 'processed C20/C30 data'));
        end

    end

    % Collect output
    [c2030data, c2030std, dates] = ...
        formatoutput(c2030data, c2030std, dates, timeFormat, outputFormat);
end

%% Subfunctions
% Get the input and output file names
function [inputPath, outputPath] = getIOfiles(Rlevel)

    arguments (Input)
        Rlevel (1, 1) string {mustBeMember(Rlevel, ["RL04", "RL05", "RL06"])}
    end

    arguments (Output)
        inputPath (1, 1) string
        outputPath (1, 1) string
    end

    dataFolder = getGraceFolderPath('Degree2');

    % The name of the original data files
    switch Rlevel
        case 'RL06'
            inputPath = fullfile(dataFolder, ...
            'TN-14_C30_C20_GSFC_SLR.txt');
        case 'RL05'
            inputPath = fullfile(dataFolder, 'deg1_RL05_NH.txt');
        case 'RL04'
            inputPath = fullfile(dataFolder, 'deg1_RL04_NH.txt');
    end

    outputPath = regexprep(inputPath, '\.txt$', '.mat');

end

% Format outputs
function [c2030data, c2030sigma, dates] = ...
        formatoutput(c2030data, c2030sigma, dates, timeFmt, outputFmt)

    if strcmp(timeFmt, 'datenum')
        dates = datenum(dates); %#ok<DATNM>
    end

    if strcmp(outputFmt, 'traditional')
        c2030data = c2030data';
        c2030sigma = c2030sigma';
    end

end

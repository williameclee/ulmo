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
%   TimeFormat (name-value) - 'datetime' (default) or 'datenum'.
%   OutputFormat (name-value) - 'timefirst' (default) or 'traditional'.
%   ForceNew (name-value) - Refresh mode. Use false to reuse a complete
%       cache, 0.5 (default) to check file timestamps, or true to refresh
%       the source and reprocess it.
%   SaveData (name-value) - Whether to save processed data. Default: true.
%   BeQuiet (name-value) - Whether to suppress messages. Default: false.
%   CallChain (name-value) - Cell array of caller names. Default: {}.
%
% Outputs and saved variables
%   c2030data - C20 and C30 coefficients from SLR
%       Data type: DOUBLE
%       Dimension: [nmonths x 2] | [2 x nmonths]
%           (depending on the OutputFormat input)
%   c2030std - Standard deviation of the SLR coefficients
%       The data type and dimension are the same as for c2030data.
%   dates - Time stamps of the coefficients
%       The time stamps are the midpoints of the time intervals in the
%       technical note.
%       Datatype: DATETIME | DOUBLE
%           (depending on the TimeFormat input)
%       Dimension: [nmonths x 1]
%
% Data sources
%   For release level 6, the GRACE/GRACE-FO Technical Note 14 is available at
%       https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/TN-14_C30_C20_GSFC_SLR.txt
%
% Last modified by
%   2026/12/04, En-Chi Lee (williameclee@gmail.com)
%   2021/11/11, Chris Harig (charig@arizona.edu)

function [c2030data, c2030std, dates] = gracedeg2(Rlevel, options)

    arguments (Input)
        Rlevel {mustBeA(Rlevel, {'char', 'string', 'numeric', 'cell'})} = 'RL06'
        options.TimeFormat {validatestring(options.TimeFormat, {'datetime', 'datenum'})} = 'datetime'
        options.OutputFormat {validatestring(options.OutputFormat, {'timefirst', 'traditional'})} = 'timefirst'
        options.ForceNew (1, 1) {mustBeNumericOrLogical} = 0.5
        options.SaveData (1, 1) {mustBeNumericOrLogical} = true
        options.BeQuiet (1, 1) {mustBeNumericOrLogical} = false
        options.CallChain {mustBeA(options.CallChain, 'cell')} = {}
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
    forceNew = uint8(double(options.ForceNew) * 2);
    beQuiet = logical(options.BeQuiet);
    callChain = [options.CallChain, {mfilename}];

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
            formatoutput(data.c2030data, data.c2030std, data.dates, options.TimeFormat, options.OutputFormat);
        return
    end

    %% Processing raw data
    if ~exist(inputPath, 'file') || forceNew == 2
        downloadRemoteData(inputPath, beQuiet, callChain);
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
        formatoutput(c2030data, c2030std, dates, options.TimeFormat, options.OutputFormat);
end

%% Subfunctions
% Get the input and output file names
function [inputPath, outputPath] = getIOfiles(Rlevel)

    if ~isempty(getenv('GRACEDATA'))
        dataFolder = fullfile(getenv('GRACEDATA'), 'Degree2');
    else
        dataFolder = fullfile(getenv('IFILES'), 'GRACE', 'Degree2');
    end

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

    outputPath = replace(inputPath, '.txt', '.mat');

end

% Fetch remote data
function downloadRemoteData(inputPath, beQuiet, callChain)
    remoteInputPath = 'https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/TN-14_C30_C20_GSFC_SLR.txt';

    [~, inputFolder] = fileparts(inputPath);

    if ~exist(inputFolder, 'dir')
        mkdir(inputFolder)
    end

    try

        if ~beQuiet
            t = tic;
            templine = 'this may take a while...';
            fprintf('[ULMO>%s] Downloading TN-13, %s\n', ...
                callchaintext(callChain), templine);
        end

        websave(inputPath, remoteInputPath);

        if ~beQuiet
            fprintf(repmat('\b', 1, length(templine) + 1));
            fprintf('took %.1f seconds.\nMore recent releases may be available.\n', toc(t));
        end

    catch

        if ~exist(inputPath, 'file')
            error(sprintf('%s:InputDataNotFound', upper(mfilename)), ...
                'Input file not found at %s\nAttempted to download from %s but failed', ...
                inputPath, remoteInputPath)
        end

    end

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

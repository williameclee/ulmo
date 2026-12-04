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
%   TimeFormat (name-value) - 'datetime' (default) or 'datenum'.
%   OutputFormat (name-value) - 'timefirst' (default) or 'traditional'.
%   ForceNew (name-value) - Refresh mode. Use false to reuse a complete
%       cache, 0.5 (default) to check file timestamps, or true to refresh
%       the source and reprocess it.
%   SaveData (name-value) - Whether to save processed data. Default: true.
%   BeQuiet (name-value) - Whether to suppress messages. Default: false.
%   CallChain (name-value) - Cell array of caller names. Default: {}.
%
% Output arguments
%   deg1Plmt - Potential coefficients for just degree l = 1
%       Data type: DOUBLE
%       Dimension: [nmonths x 2 x 4] | [2 x 4 x nmonths]
%           (depending on the OutputFormat input)
%   deg1StdPlmt - Standard deviation of the potential coefficients
%       The data type and dimension are the same as for deg1Plmt.
%   dates - Time stamps of the coefficients
%       The time stamps are the midpoints of the time intervals in the
%       technical note.
%       Datatype: DATETIME | DOUBLE
%           (depending on the TimeFormat input)
%       Dimension: [nmonths x 1]
%
% See also
%   GRACE2PLMT (GRACE2PLMT_NEW), SOLVEDEG1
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
        options.TimeFormat {validatestring(options.TimeFormat, {'datetime', 'datenum'})} = 'datetime'
        options.OutputFormat {validatestring(options.OutputFormat, {'timefirst', 'traditional'})} = 'timefirst'
        options.ForceNew (1, 1) {mustBeNumericOrLogical} = 0.5
        options.SaveData (1, 1) {mustBeNumericOrLogical} = true
        options.BeQuiet (1, 1) {mustBeNumericOrLogical} = false
        options.CallChain {mustBeA(options.CallChain, 'cell')} = {}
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
    forceNew = uint8(double(options.ForceNew) * 2);
    beQuiet = logical(options.BeQuiet);
    callChain = [options.CallChain, {mfilename}];

    [inputPath, outputPath] = getIOfiles(Pcenter, Rlevel);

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
            formatoutput(data.deg1Plmt, data.deg1StdPlmt, data.dates, options.TimeFormat, options.OutputFormat);

        return
    end

    %% Reading the data
    if ~exist(inputPath, 'file') || forceNew == 2
        [inputPath, outputPath] = ...
            downloadRemoteData(inputPath, outputPath, Pcenter, Rlevel, beQuiet, callChain);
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
        formatoutput(deg1Plmt, deg1StdPlmt, dates, options.TimeFormat, options.OutputFormat);
end

%% Subfunctions
% Get the input and output file names
function [inputPath, outputPath] = getIOfiles(Pcenter, Rlevel)
    % Where the original data files are kept
    if exist(getenv('GRACEDATA'), 'dir')
        dataFolder = fullfile(getenv('GRACEDATA'), 'Degree1');
    else
        dataFolder = fullfile(getenv('IFILES'), 'GRACE', 'Degree1');
    end

    if ~exist(dataFolder, 'dir')
        error(sprintf('%s:DataFolderNotFound', upper(mfilename)), ...
            'Data folder %s does not exist', dataFolder)
    end

    % The name of the original data files
    switch Rlevel
        case 'RL06'
            inputPattern = fullfile(dataFolder, ...
                sprintf('TN-13_GEOC_%s_%s.txt', Pcenter, 'RL06*'));

            try
                inputPath = fullfile(dir(inputPattern).folder, dir(inputPattern).name);
            catch
                inputPath = fullfile(dataFolder, 'placeholder.txt');
            end

        otherwise
            inputPath = fullfile(dataFolder, ...
                sprintf('deg1_%s_NH.txt', Rlevel));
    end

    outputPath = replace(inputPath, '.txt', '.mat');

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

% Fetch remote data
function [inputPath, outputPath] = ...
        downloadRemoteData(inputPath, outputPath, Pcenter, Rlevel, beQuiet, callChain)

    if ~strcmp(Rlevel, 'RL06')

        if exist(inputPath, 'file')
            return
        end

        error(sprintf('%s:RemoteDataNotAvailable', upper(mfilename)), ...
            'Remote data for earlier releases (%s) not available', ...
            Rlevel)

    end

    switch Pcenter
        case 'CSR'
            remoteInputPath = 'https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/TN-13_GEOC_CSR_RL0603.txt';
        case 'GFZ'
            remoteInputPath = 'https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/TN-13_GEOC_GFZ_RL0603.txt';
        case 'JPL'
            remoteInputPath = 'https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/TN-13_GEOC_JPL_RL0601.txt';
    end

    inputFolder = fileparts(inputPath);

    if ~exist(inputFolder, 'dir')
        mkdir(inputFolder)
    end

    [~, inputFile, inputFileExt] = fileparts(remoteInputPath);
    inputFile = [inputFile, inputFileExt];
    inputPath = fullfile(inputFolder, inputFile);
    outputPath = replace(inputPath, '.txt', '.mat');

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

%% COMPUTESTERICCLIMATOLOGY - Computes climatology of temperature, salinity, and density
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

function computeStericClimatology(tlim, inputFolder, inputFiles, outputPath, options)

    arguments (Input)
        tlim (1, 2) datetime
        inputFolder (1, :) char
        inputFiles (1, :) cell
        outputPath (1, :) char
        options.ForceNew (1, 1) logical = false
        options.BeQuiet (1, 1) logical = false
        options.CallChain (1, :) cell = {}
    end

    callChain = [options.CallChain, {[mfilename('fullpath'), '.m']}];

    vars = {'consTempClim', 'salinityClim', 'densityClim'};

    try

        if ~options.ForceNew && exist(outputPath, 'file') && ...
                all(ismember(vars, who('-file', outputPath)))

            if ~options.BeQuiet
                cprintf('[ULMO>%s] Skipped computing %s, already exist.\n', ...
                    ulmo.util.formatCallChain(callChain), ulmo.util.formatFileLink(outputPath, 'climatology data'));
            end

            return
        end

    catch ME
        % For some reason the file exists but is not readable, so we will recompute it
        warning(['File %s exists but is not readable or produces error for some other reasons. ', ...
                 '\n%s\nRecomputing climatology.'], ...
            outputPath, ME.message);
    end

    numClimFiles = 0;

    if ~options.BeQuiet
        msg = 'this may take a while...';
        cprintf('[ULMO>%s] Computing %s from %d files, %s\n', ...
            ulmo.util.formatCallChain(callChain), ...
            ulmo.util.formatFileLink(outputPath, 'climatology data'), length(inputFiles), msg);
        tic;
    end

    cnt = 0;

    for iFile = 1:length(inputFiles)
        inputFile = inputFiles{iFile};
        inputPath = fullfile(inputFolder, inputFile);

        if ~exist(inputPath, 'file')
            error('Input file %s does not exist.', inputFile);
        end

        if any(~ismember({'salinity', 'consTemp', 'density', 'date'}, who('-file', inputPath)))
            error('Input file %s is missing some variables.', inputFile);
        end

        ddate = load(inputPath, 'date');

        if ddate.date < tlim(1) || ddate.date > tlim(2)

            if ~options.BeQuiet
                fprintf(repmat('\b', 1, cnt));
                cnt = cprintf('[ULMO>%s] Skipped %s %s for climatology, out of time range (%d/%d).\n', ...
                    ulmo.util.formatCallChain(callChain), datetime(ddate.date, "Format", 'yyyy/MM'), ...
                    ulmo.util.formatFileLink(inputPath, 'data'), iFile, length(inputFiles));
            end

            continue
        end

        load(inputPath, 'salinity', 'consTemp', 'density');

        if ~exist('salinityClim', 'var')
            salinityClim = zeros(size(salinity), 'double');
            salinityCnt = zeros(size(salinity), 'uint16');
        end

        if ~exist('consTempClim', 'var')
            consTempClim = zeros(size(consTemp), 'double');
            consTempCnt = zeros(size(consTemp), 'uint16');
        end

        if ~exist('densityClim', 'var')
            densityClim = zeros(size(density), 'double');
            densityCnt = zeros(size(density), 'uint16');
        end

        isValidSalinity = ~isnan(salinity);
        salinityClim(isValidSalinity) = ...
            salinityClim(isValidSalinity) + double(salinity(isValidSalinity));
        salinityCnt(isValidSalinity) = salinityCnt(isValidSalinity) + 1;

        isValidConsTemp = ~isnan(consTemp);
        consTempClim(isValidConsTemp) = ...
            consTempClim(isValidConsTemp) + double(consTemp(isValidConsTemp));
        consTempCnt(isValidConsTemp) = consTempCnt(isValidConsTemp) + 1;

        isValidDensity = ~isnan(density);
        densityClim(isValidDensity) = ...
            densityClim(isValidDensity) + double(density(isValidDensity));
        densityCnt(isValidDensity) = densityCnt(isValidDensity) + 1;

        numClimFiles = numClimFiles + 1;

        if ~options.BeQuiet
            fprintf(repmat('\b', 1, cnt));
            cnt = cprintf('[ULMO>%s] Processed %s %s for climatology (%d/%d).\n', ...
                ulmo.util.formatCallChain(callChain), datetime(ddate.date, "Format", 'yyyy/MM'), ...
                ulmo.util.formatFileLink(inputPath, 'data'), iFile, length(inputFiles));
        end

    end

    fprintf(repmat('\b', 1, cnt));

    assert(numClimFiles > 0, 'No files found for climatology in the specified time range.');

    salinityClim = salinityClim ./ double(salinityCnt);
    salinityClim(salinityCnt == 0) = nan; %#ok<NASGU>

    consTempClim = consTempClim ./ double(consTempCnt);
    consTempClim(consTempCnt == 0) = nan; %#ok<NASGU>

    densityClim = densityClim ./ double(densityCnt);
    densityClim(densityCnt == 0) = nan; %#ok<NASGU>

    if ~options.BeQuiet
        fprintf(repmat('\b', 1, length(msg) + 1));
        cprintf('took %.1f seconds.\n', toc);
    end

    save(outputPath, vars{:}, '-v7.3');

    if ~options.BeQuiet
        cprintf('[ULMO>%s] Saved %s.\n', ...
            ulmo.util.formatCallChain(callChain), ulmo.util.formatFileLink(outputPath, 'climatology data'));
    end

end

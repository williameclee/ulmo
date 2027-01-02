%% PROCESSSTERICDATACMEMS - Process steric sea level from CMEMS data
%
% Author
%	2026/02/15, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

function processStericDataCmems(inputFolder, outputFolder, aggregatePath, climatologyTimeRange, options)

    arguments (Input)
        inputFolder (1, :) char
        outputFolder (1, :) char
        aggregatePath (1, :) char = fullfile(outputFolder, 'CMEMS-StericSeaLevel.mat')
        climatologyTimeRange (1, 2) datetime = [datetime(1990, 1, 1), datetime(2010, 12, 31)]
        options.DeAggregate (1, 1) logical = true
        options.UseParallel (1, 1) logical = true
        options.ForceNew (1, 1) logical = false
        options.BeQuiet (1, 1) logical = false
        options.CallChain (1, :) cell = {}
    end

    tlim = climatologyTimeRange;

    forceNew = options.ForceNew;
    beQuiet = options.BeQuiet;
    callChain = [options.CallChain, {['ulmo.steric.', mfilename]}];

    commonArgs = {"ForceNew", forceNew, "BeQuiet", beQuiet, "CallChain", callChain};

    %% Main processing steps
    % Break aggregated input into individual files
    if options.DeAggregate
        outputFiles = breakAggregatedInput(inputFolder, outputFolder, ...
            commonArgs{:});
    else
        outputFiles = dir(fullfile(outputFolder, 'CMEMS-M*.mat'));
        outputFiles = {outputFiles.name};
    end

    % Convert temperature and salinity to conservative temperature and absolute salinity
    if options.UseParallel

        parfor iFile = 1:length(outputFiles)
            convertTSvars(fullfile(outputFolder, outputFiles{iFile}), ...
                commonArgs{:});
        end

    else

        for iFile = 1:length(outputFiles)
            convertTSvars(fullfile(outputFolder, outputFiles{iFile}), ...
                commonArgs{:});
        end

    end

    % Compute density for each file
    if options.UseParallel

        parfor iFile = 1:length(outputFiles)
            computeStericDensity(fullfile(outputFolder, outputFiles{iFile}), ...
                commonArgs{:});
        end

    else

        for iFile = 1:length(outputFiles)
            computeStericDensity(fullfile(outputFolder, outputFiles{iFile}), ...
                commonArgs{:});
        end

    end

    % Compute climatology
    climPath = fullfile(outputFolder, sprintf('CMEMS-C%s_%s.mat', datetime(tlim, "Format", 'yyyyMM')));

    computeStericClimatology(tlim, outputFolder, outputFiles, climPath, ...
        commonArgs{:});

    % Compute halosteric and thermosteric densities
    if options.UseParallel

        parfor iFile = 1:length(outputFiles)
            computeStericDensityVar(fullfile(outputFolder, outputFiles{iFile}), ...
                climPath, ...
                commonArgs{:});
        end

    else

        for iFile = 1:length(outputFiles)
            computeStericDensityVar(fullfile(outputFolder, outputFiles{iFile}), ...
                climPath, ...
                commonArgs{:});
        end

    end

    % Compute steric sea level anomalies
    if options.UseParallel

        parfor iFile = 1:length(outputFiles)
            computeStericSeaLevel(fullfile(outputFolder, outputFiles{iFile}), ...
                climPath, ...
                commonArgs{:});
        end

    else

        for iFile = 1:length(outputFiles)
            computeStericSeaLevel(fullfile(outputFolder, outputFiles{iFile}), ...
                climPath, ...
                commonArgs{:});
        end

    end

    % Aggregate steric data
    aggregateStericSeaLevel(outputFolder, outputFiles, aggregatePath, ...
        commonArgs{:});
end

%% Subfunctions
function outputFiles = breakAggregatedInput(inputFolder, outputFolder, options)

    arguments (Input)
        inputFolder {mustBeTextScalar, mustBeFolder}
        outputFolder {mustBeTextScalar}
        options.ForceNew (1, 1) logical = false
        options.BeQuiet (1, 1) logical = false
        options.CallChain (1, :) cell = {}
    end

    arguments (Output)
        outputFiles (1, :) cell
    end

    forceNew = options.ForceNew;
    callChain = [options.CallChain, {['ulmo.steric.', mfilename]}];

    % Define input file paths for CMEMS data
    salinityFilePattern = "cmems_mod_glo_phy_my_0.083deg_P1M-m_so*.nc";
    tempFilePattern = "cmems_mod_glo_phy_my_0.083deg_P1M-m_thetao*.nc";
    salinityFile = dir(fullfile(inputFolder, salinityFilePattern));
    tempFile = dir(fullfile(inputFolder, tempFilePattern));

    assert(~isempty(salinityFile), 'No salinity file found matching pattern: %s', salinityFilePattern);
    assert(~isempty(tempFile), 'No temperature file found matching pattern: %s', tempFilePattern);

    % Use the first matching file from each pattern
    salinityFile = salinityFile(1).name;
    tempFile = tempFile(1).name;
    salinityPath = fullfile(inputFolder, salinityFile);
    tempPath = fullfile(inputFolder, tempFile);

    if ~exist(outputFolder, 'dir')
        mkdir(outputFolder);
    end

    % Read time variable from both files and ensure they match
    timeSalinity = ncread(salinityPath, 'time');
    timeTemp = ncread(tempPath, 'time');

    if ~isequal(timeSalinity, timeTemp)
        error('Time steps in salinity and temperature files do not match.');
    end

    dates = datetime(1950, 1, 1) + hours(timeSalinity);

    lat = ncread(salinityPath, 'latitude');
    lon = ncread(salinityPath, 'longitude');
    depth = ncread(salinityPath, 'depth');

    outputFiles = cell(length(dates), 1);

    if ~options.BeQuiet
        cprintf('[ULMO>%s] Found %d time steps in CMEMS data.\n', ulmo.util.formatCallChain(callChain), length(dates));
    end

    % Process each time step and save to individual .mat files
    for iDate = 1:length(dates)
        date = dates(iDate);

        % Save the data to a .mat file
        outputFile = sprintf('CMEMS-M%s.mat', datetime(date, "Format", 'yyyyMM'));
        outputPath = fullfile(outputFolder, outputFile);

        outputFiles{iDate} = outputFile;

        if exist(outputPath, 'file') && ~forceNew && ...
                all(ismember({'salinityPsu', 'potTemp', 'lat', 'lon', 'depth', 'date'}, who('-file', outputPath)))

            if ~options.BeQuiet
                cprintf('[ULMO>%s] Skipped saving %s %s, already exists.\n', ...
                    ulmo.util.formatCallChain(callChain), datetime(date, "Format", 'yyyy/MM'), ...
                    ulmo.util.formatFileLink(outputPath, 'T-S data'));
            end

            continue;
        end

        % Read salinity and temperature for the current time step
        salinityPsu = single(ncread(salinityPath, 'so', [1, 1, 1, iDate], [Inf, Inf, Inf, 1]));
        potTemp = single(ncread(tempPath, 'thetao', [1, 1, 1, iDate], [Inf, Inf, Inf, 1]));

        salinityPsu = permute(salinityPsu, [2, 1, 3]); % (lat, lon, z)
        potTemp = permute(potTemp, [2, 1, 3]); % (lat, lon, z)

        save(outputPath, 'salinityPsu', 'potTemp', 'lat', 'lon', 'depth', 'date', '-v7.3');

        if ~options.BeQuiet
            cprintf('[ULMO>%s] Saved %s %s (%d/%d).\n', ...
                ulmo.util.formatCallChain(callChain), datetime(date, "Format", 'yyyyMM'), ...
                ulmo.util.formatFileLink(outputPath, 'T-S data'), ...
                iDate, length(dates));
        end

    end

end

function convertTSvars(dataPath, options)

    arguments (Input)
        dataPath (1, :) char {mustBeFile}
        options.ForceNew (1, 1) logical = false
        options.BeQuiet (1, 1) logical = false
        options.CallChain (1, :) cell = {}
    end

    callChain = [options.CallChain, {['ulmo.steric.', mfilename]}];

    % Load data from .mat file
    inputVars = {'salinityPsu', 'potTemp', 'lat', 'lon', 'depth', 'date'};
    outputVars = {'salinity', 'consTemp', 'pres'};
    ddata = load(dataPath, 'date');

    if any(~ismember(inputVars, who('-file', dataPath)))
        missingInputVars = setdiff(inputVars, who('-file', dataPath));
        error('Input file %s is missing required variables: %s', ...
            dataPath, strjoin(missingInputVars, ', '));
    elseif ~options.ForceNew && all(ismember(outputVars, who('-file', dataPath)))

        if ~options.BeQuiet
            cprintf('[ULMO>%s] Skipped converting %s %s, already exists.\n', ...
                ulmo.util.formatCallChain(callChain), datetime(ddata.date, "Format", 'yyyy/MM'), ...
                ulmo.util.formatFileLink(dataPath, 'variables'));
        end

        return
    end

    data = load(dataPath, inputVars{:});

    % Convert salinity and temperature to absolute salinity and conservative temperature
    pres = gsw_p_from_z(repmat(-data.depth(:)', [length(data.lat), 1]), data.lat);
    salinity = nan(size(data.salinityPsu), 'single');

    for iDepth = 1:length(data.depth)
        layerSalinityPsu = data.salinityPsu(:, :, iDepth);
        salinity(:, :, iDepth) = gsw_SA_from_SP(layerSalinityPsu, pres(:, iDepth), mod(data.lon(:)', 360), data.lat(:));
    end

    consTemp = gsw_CT_from_pt(salinity, data.potTemp); %#ok<NASGU> - Saved through outputVars

    % Save absolute T/S data back to the same .mat file
    save(dataPath, outputVars{:}, '-append');

    if ~options.BeQuiet
        cprintf('[ULMO>%s] Converted %s %s.\n', ulmo.util.formatCallChain(callChain), ...
            datetime(data.date, "Format", 'yyyy/MM'), ulmo.util.formatFileLink(dataPath, 'variables'));
    end

end

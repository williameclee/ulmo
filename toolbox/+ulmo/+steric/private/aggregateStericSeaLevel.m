%% AGGREGATESTERICSEALEVEL - Aggregates steric sea level data from multiple files.
%
% Output file content (netCDF)
%   lat, lon - Single-precision coordinates in degrees north and degrees east.
%   time - Single-precision days since 1800-01-01.
%   steric, thermosteric, halosteric - Sea level anomalies in metres.
%       The _shallow and _deep fields give the upper-ocean and deep-ocean
%       contributions. Each grid uses MATLAB dimension order (lat, lon, time).
%   date_created - Global attribute with the cache creation time in ISO 8601 UTC text.
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

function aggregateStericSeaLevel(inputFolder, inputFiles, outputPath, options)

    arguments (Input)
        inputFolder {mustBeTextScalar, mustBeFolder}
        inputFiles (1, :) cell
        outputPath {mustBeTextScalar}
        options.ForceNew (1, 1) logical = false
        options.BeQuiet (1, 1) logical = false
        options.CallChain (1, :) cell = {}
    end

    callChain = [options.CallChain, {[mfilename('fullpath'), '.m']}];

    [~, ~, outputExt] = fileparts(outputPath);

    matStericVars = ...
        {'stericSl', 'shallowStericSl', 'deepStericSl', ...
         'thermostericSl', 'shallowThermostericSl', 'deepThermostericSl', ...
         'halostericSl', 'shallowHalostericSl', 'deepHalostericSl'};

    switch outputExt
        case '.mat'
            vars = ...
                [{'dates', 'lat', 'lon'}, matStericVars];

            if ~options.ForceNew && exist(outputPath, 'file') && ...
                    all(ismember(vars, who('-file', outputPath)))

                if ~options.BeQuiet
                    cprintf('[ULMO>%s] Skipped computing %s, already exist.\n', ...
                        ulmo.util.formatCallChain(callChain), ...
                        ulmo.util.formatFileLink(outputPath, 'steric sea level data'));
                end

                return
            end

        case '.nc'

            if ~options.ForceNew
                required = ["time", "lat", "lon", "steric", "steric_shallow", "steric_deep", ...
                    "thermosteric", "thermosteric_shallow", "thermosteric_deep", ...
                    "halosteric", "halosteric_shallow", "halosteric_deep"];
                try
                    if ulmo.nc.hasVariables(outputPath, required)
                        if ~options.BeQuiet
                            cprintf('[ULMO>%s] Skipped computing %s, already exist.\n', ...
                                ulmo.util.formatCallChain(callChain), ...
                                ulmo.util.formatFileLink(outputPath, 'steric sea level data'));
                        end

                        return
                    end

                catch ME
                    warning('Error checking existing NetCDF file: %s\nProceeding to create new file. Error details:\n%s', ...
                        outputPath, getReport(ME));
                end

            end

        otherwise
            error('Unsupported output file extension: %s', outputExt);
    end

    for iFile = 1:length(inputFiles)
        inputFile = inputFiles{iFile};
        inputPath = fullfile(inputFolder, inputFile);

        if ~exist(inputPath, 'file')
            error('Input file %s does not exist.', inputFile);
        end

        if any(~ismember([{'date', 'lat', 'lon'}, matStericVars], who('-file', inputPath)))
            missingVars = setdiff([{'date', 'lat', 'lon'}, matStericVars], who('-file', inputPath));
            error('Input file %s is missing variables: %s\n', inputFile, strjoin(missingVars, ', '));
        end

        load(inputPath, 'date', matStericVars{:});

        if ~exist('lat', 'var') || ~exist('lon', 'var')
            load(inputPath, 'lat', 'lon');
        end

        if ~exist('stericSls', 'var')
            stericSls = nan([size(stericSl), length(inputFiles)], 'single'); %#ok<NODEF>
            shallowStericSls = nan([size(shallowStericSl), length(inputFiles)], 'single'); %#ok<NODEF>
            deepStericSls = nan([size(deepStericSl), length(inputFiles)], 'single'); %#ok<NODEF>
            thermostericSls = nan([size(thermostericSl), length(inputFiles)], 'single'); %#ok<NODEF>
            shallowThermostericSls = nan([size(shallowThermostericSl), length(inputFiles)], 'single'); %#ok<NODEF>
            deepThermostericSls = nan([size(deepThermostericSl), length(inputFiles)], 'single'); %#ok<NODEF>
            halostericSls = nan([size(halostericSl), length(inputFiles)], 'single'); %#ok<NODEF>
            shallowHalostericSls = nan([size(shallowHalostericSl), length(inputFiles)], 'single'); %#ok<NODEF>
            deepHalostericSls = nan([size(deepHalostericSl), length(inputFiles)], 'single'); %#ok<NODEF>
            dates = NaT([1, length(inputFiles)]);
        end

        stericSls(:, :, iFile) = stericSl;
        shallowStericSls(:, :, iFile) = shallowStericSl;
        deepStericSls(:, :, iFile) = deepStericSl;
        thermostericSls(:, :, iFile) = thermostericSl;
        shallowThermostericSls(:, :, iFile) = shallowThermostericSl;
        deepThermostericSls(:, :, iFile) = deepThermostericSl;
        halostericSls(:, :, iFile) = halostericSl;
        shallowHalostericSls(:, :, iFile) = shallowHalostericSl;
        deepHalostericSls(:, :, iFile) = deepHalostericSl;
        dates(iFile) = date;
    end

    stericSl = stericSls;
    shallowStericSl = shallowStericSls;
    deepStericSl = deepStericSls;
    thermostericSl = thermostericSls;
    shallowThermostericSl = shallowThermostericSls;
    deepThermostericSl = deepThermostericSls;
    halostericSl = halostericSls;
    shallowHalostericSl = shallowHalostericSls;
    deepHalostericSl = deepHalostericSls;

    switch outputExt
        case '.mat'
            save(outputPath, vars{:}, '-v7.3');
        case '.nc'

            if exist(outputPath, 'file')
                delete(outputPath);
            end

            % Coordinates
            ulmo.nc.writeVariable(outputPath, 'lat', single(lat), ...
                Dimensions = {'lat'}, Attributes = {'long_name', 'latitude', ...
                'standard_name', 'latitude', 'units', 'degrees_north'});
            ulmo.nc.writeVariable(outputPath, 'lon', single(lon), ...
                Dimensions = {'lon'}, Attributes = {'long_name', 'longitude', ...
                'standard_name', 'longitude', 'units', 'degrees_east'});
            timeDays = single(days(dates - datetime(1800, 1, 1)));
            ulmo.nc.writeVariable(outputPath, 'time', timeDays, ...
                Dimensions = {'time'}, Attributes = {'long_name', 'time', 'standard_name', 'time', ...
                'units', 'days since 1800-01-01', 'calendar', 'proleptic_gregorian'});

            % Variables
            ulmo.nc.writeVariable(outputPath, 'steric', single(stericSl), ...
                Dimensions = {'lat', 'lon', 'time'}, ...
                Attributes = {'units', 'm', 'long_name', 'total steric sea level anomaly'});
            ulmo.nc.writeVariable(outputPath, 'steric_shallow', single(shallowStericSl), ...
                Dimensions = {'lat', 'lon', 'time'}, ...
                Attributes = {'units', 'm', 'long_name', 'upper-ocean contribution to total steric sea level anomaly'});
            ulmo.nc.writeVariable(outputPath, 'steric_deep', single(deepStericSl), ...
                Dimensions = {'lat', 'lon', 'time'}, ...
                Attributes = {'units', 'm', 'long_name', 'deep-ocean contribution to total steric sea level anomaly'});
            ulmo.nc.writeVariable(outputPath, 'thermosteric', single(thermostericSl), ...
                Dimensions = {'lat', 'lon', 'time'}, ...
                Attributes = {'units', 'm', 'long_name', 'thermosteric sea level anomaly'});
            ulmo.nc.writeVariable(outputPath, 'thermosteric_shallow', single(shallowThermostericSl), ...
                Dimensions = {'lat', 'lon', 'time'}, ...
                Attributes = {'units', 'm', 'long_name', 'upper-ocean contribution to thermosteric sea level anomaly'});
            ulmo.nc.writeVariable(outputPath, 'thermosteric_deep', single(deepThermostericSl), ...
                Dimensions = {'lat', 'lon', 'time'}, ...
                Attributes = {'units', 'm', 'long_name', 'deep-ocean contribution to thermosteric sea level anomaly'});
            ulmo.nc.writeVariable(outputPath, 'halosteric', single(halostericSl), ...
                Dimensions = {'lat', 'lon', 'time'}, ...
                Attributes = {'units', 'm', 'long_name', 'halosteric sea level anomaly'});
            ulmo.nc.writeVariable(outputPath, 'halosteric_shallow', single(shallowHalostericSl), ...
                Dimensions = {'lat', 'lon', 'time'}, ...
                Attributes = {'units', 'm', 'long_name', 'upper-ocean contribution to halosteric sea level anomaly'});
            ulmo.nc.writeVariable(outputPath, 'halosteric_deep', single(deepHalostericSl), ...
                Dimensions = {'lat', 'lon', 'time'}, ...
                Attributes = {'units', 'm', 'long_name', 'deep-ocean contribution to halosteric sea level anomaly'});
            ulmo.nc.writeCreationTime(outputPath);

            try
                ncinfo(outputPath);
            catch ME
                error('Error creating NetCDF file: %s\nDetails:\n%s', outputPath, getReport(ME));
            end

        otherwise
            error('Unsupported output file extension: %s', outputExt);
    end

    if ~options.BeQuiet
        cprintf('[ULMO>%s] Aggregated %s.\n', ...
            ulmo.util.formatCallChain(callChain), ulmo.util.formatFileLink(outputPath, 'steric sea level data'));
    end

end

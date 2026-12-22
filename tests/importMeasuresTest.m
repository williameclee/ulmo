%% IMPORTMEASURESTEST - Checks the MEaSUREs v2205 importer with synthetic maps.

classdef importMeasuresTest < matlab.unittest.TestCase
    methods (TestMethodSetup)
        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'aux')));
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', pwd));
            mkdir('input');
        end
    end

    methods (Test)
        function preservesFieldsAndMetadata(testCase)
            % Distinct fill locations detect accidental sharing of masks.
            time = datetime(2000, 1, 2, 12, 0, 0);
            writeMap(time, [11 -9999; Inf -12; 0.1 -Inf], [0.1 0.2; -9999 0; Inf 0.6]);
            path = ulmo.ssh.importMeasures('input');
            testCase.verifyEqual(path, fullfile(pwd, "SSH", "MEaSUREs.nc"));
            testCase.verifyEqual(ncread(path, 'lon'), single([0.25; 0.75; 1.25]));
            testCase.verifyEqual(ncread(path, 'lat'), single([-0.25; 0.25]));
            % ncread promotes single values to double when _FillValue is present.
            testCase.verifyEqual(ncread(path, 'ssh'), double(single([11 NaN 0.1; NaN -12 NaN])));
            testCase.verifyEqual(ncread(path, 'ssh_std'), double(single([0.1 NaN NaN; 0.2 0 0.6])));
            for name = ["ssh", "ssh_std"]
                info = ncinfo(path, name);
                testCase.verifyEqual({info.Dimensions.Name}, {'lat', 'lon', 'time'});
                testCase.verifyEqual(info.Size, [2 3 1]);
                testCase.verifyEqual(info.Datatype, 'single');
                testCase.verifyEqual(info.ChunkSize, [2 3 1]);
                testCase.verifyGreaterThan(info.DeflateLevel, 0);
                testCase.verifyEqual(ncreadatt(path, name, 'units'), 'm');
                testCase.verifyFalse(ismember('cell_methods', {info.Attributes.Name}));
            end
            testCase.verifyEqual(ncreadatt(path, 'ssh', 'ancillary_variables'), 'ssh_std');
            testCase.verifyEqual(ncreadatt(path, 'ssh_std', 'long_name'), ...
                'kriging standard error of sea level anomaly');
            testCase.verifyEqual(ncreadatt(path, '/', 'product_short_name'), ...
                'SEA_SURFACE_HEIGHT_ALT_GRIDS_L4_2SATS_5DAY_6THDEG_V_JPL2205');
            testCase.verifyEqual(ncreadatt(path, '/', 'doi'), '10.5067/SLREF-CDRV3');
            testCase.verifyEqual(ncreadatt(path, '/', 'gridding_method'), 'kriging');
            testCase.verifyNotEmpty(ncreadatt(path, '/', 'date_created'));
        end

        function keepsSourceBoundsMissingMapsAndGaps(testCase)
            % Nonuniform bounds distinguish source values from inferred windows.
            time = datetime(2000, 1, 2, 12, 0, 0) + days([0; 5; 15]);
            writeMap(time(3), 3 * ones(3, 2), 6 * ones(3, 2));
            missing = -9999 * ones(3, 2);
            writeMap(time(2), missing, missing);
            first = writeMap(time(1), ones(3, 2), 2 * ones(3, 2));
            ncwrite(first, 'Time_bounds', ncread(first, 'Time') + [-29; 28]);
            [messages, path] = evalc('ulmo.ssh.importMeasures("input", BeQuiet=true)');
            testCase.verifyEmpty(messages);
            testCase.verifyEqual(ncreadatt(path, 'time', 'bounds'), 'time_bounds');
            testCase.verifyEqual({ncinfo(path, 'time_bounds').Dimensions.Name}, {'bnds', 'time'});
            [actual, bounds] = ulmo.nc.readTimeCoordinate(path);
            testCase.verifyEqual(actual, time);
            testCase.verifyEqual(bounds, [time - days([29; 30; 30]), time + days([28; 30; 30])]);
            expected = cat(3, ones(2, 3), nan(2, 3), 3 * ones(2, 3));
            testCase.verifyEqual(ncread(path, 'ssh'), expected);
            testCase.verifyEqual(ncread(path, 'ssh_std'), 2 * expected);
        end

        function replacesOnlyAfterSuccess(testCase)
            % An invalid later map must leave both fields and no temporary file.
            time = datetime(2000, 1, 2, 12, 0, 0);
            first = writeMap(time, ones(3, 2), zeros(3, 2));
            path = ulmo.ssh.importMeasures('input');
            ncwrite(first, 'SLA', zeros(3, 2));
            second = writeMap(time + days(5), ones(3, 2), ones(3, 2));
            bounds = ncread(second, 'Time_bounds');
            ncwrite(second, 'Time_bounds', [bounds(1); ncread(second, 'Time')]);
            testCase.verifyError(@() ulmo.ssh.importMeasures('input'), 'ULMO:importMeasures:InvalidTime');
            testCase.verifyEqual(ncread(path, 'ssh'), ones(2, 3));
            testCase.verifyEqual(ncread(path, 'ssh_std'), zeros(2, 3));
            testCase.verifyEqual({dir(fullfile('SSH', '*.nc')).name}, {'MEaSUREs.nc'});

            ncwrite(second, 'Time_bounds', bounds);
            testCase.verifyEqual(ulmo.ssh.importMeasures('input'), path);
            expected = cat(3, zeros(2, 3), ones(2, 3));
            testCase.verifyEqual(ncread(path, 'ssh'), expected);
            testCase.verifyEqual(ncread(path, 'ssh_std'), expected);
        end

        function validatesProductUnitsAndGrid(testCase)
            % A later map must describe the same product, units and grid.
            time = datetime(2000, 1, 2, 12, 0, 0);
            writeMap(time, ones(3, 2), ones(3, 2));
            path = writeMap(time + days(5), ones(3, 2), ones(3, 2));
            runImport = @() ulmo.ssh.importMeasures('input');
            doi = ncreadatt(path, '/', 'DOI');
            ncwriteatt(path, '/', 'DOI', 'other');
            testCase.verifyError(runImport, 'ULMO:importMeasures:InvalidProduct');
            ncwriteatt(path, '/', 'DOI', doi);
            ncwriteatt(path, 'SLA_ERR', 'units', 'cm');
            testCase.verifyError(runImport, 'ULMO:importMeasures:InvalidUnits');
            ncwriteatt(path, 'SLA_ERR', 'units', 'm');
            ncwrite(path, 'Latitude', single([-0.5; 0.5]));
            testCase.verifyError(runImport, 'ULMO:importMeasures:InvalidGrid');
            testCase.verifyEmpty(dir(fullfile('SSH', '*.nc')));
        end

        function rejectsInvalidTimes(testCase)
            % Reject midnight and noon on a different date within the bounds.
            path = writeMap(datetime(2000, 1, 2, 12, 0, 0), ones(3, 2), ones(3, 2));
            time = ncread(path, 'Time');
            for offset = [-0.5, 1]
                ncwrite(path, 'Time', time + offset);
                testCase.verifyError(@() ulmo.ssh.importMeasures('input'), ...
                    'ULMO:importMeasures:InvalidTime');
            end
        end

        function requiresDataRoot(testCase)
            % An unset IFILES must not redirect output to the working folder.
            writeMap(datetime(2000, 1, 2, 12, 0, 0), ones(3, 2), ones(3, 2));
            setenv('IFILES', '');
            testCase.verifyError(@() ulmo.ssh.importMeasures('input'), ...
                'ULMO:importMeasures:MissingDataRoot');
            testCase.verifyFalse(isfolder('SSH'));
        end

        function rejectsMissingInputsAndDirectoryTarget(testCase)
            % Reject an empty source folder and a folder at the output path.
            runImport = @() ulmo.ssh.importMeasures('input');
            testCase.verifyError(runImport, 'ULMO:importMeasures:MissingData');
            writeMap(datetime(2000, 1, 2, 12, 0, 0), ones(3, 2), ones(3, 2));
            mkdir(fullfile('SSH', 'MEaSUREs.nc'));
            testCase.verifyError(runImport, 'ULMO:importMeasures:OutputExists');
        end
    end
end

function path = writeMap(time, ssh, sshStd)
% Reproduce the source axis order, numeric bounds and single-precision fields.
path = fullfile("input", "ssh_grids_v2205_" + string(time, 'yyyyMMddHH') + ".nc");
nccreate(path, 'Longitude', Dimensions = {'Longitude', 3}, Datatype = 'single');
ncwrite(path, 'Longitude', single([0.25; 0.75; 1.25]));
ncwriteatt(path, 'Longitude', 'units', 'degrees_east');
nccreate(path, 'Latitude', Dimensions = {'Latitude', 2}, Datatype = 'single');
ncwrite(path, 'Latitude', single([-0.25; 0.25]));
ncwriteatt(path, 'Latitude', 'units', 'degrees_north');
offset = days(time - datetime(1985, 1, 1));
nccreate(path, 'Time', Dimensions = {'Time', 1}, Datatype = 'single');
ncwrite(path, 'Time', offset);
ncwriteatt(path, 'Time', 'units', 'Days since 1985-01-01 00:00:00');
nccreate(path, 'Time_bounds', Dimensions = {'nv', 2, 'Time', 1}, Datatype = 'single');
ncwrite(path, 'Time_bounds', offset + [-30; 30]);
ncwriteatt(path, 'Time_bounds', 'units', 'Days since 1985-01-01 00:00:00');
for name = ["SLA", "SLA_ERR"]
    nccreate(path, name, Dimensions = {'Longitude', 3, 'Latitude', 2, 'Time', 1}, ...
        Datatype = 'single', FillValue = single(-9999));
    ncwriteatt(path, name, 'units', 'm');
    ncwriteatt(path, name, 'scale_factor', single(1));
    ncwriteatt(path, name, 'add_offset', single(0));
end
ncwrite(path, 'SLA', single(ssh));
ncwrite(path, 'SLA_ERR', single(sshStd));
ncwriteatt(path, '/', 'short_name', 'SEA_SURFACE_HEIGHT_ALT_GRIDS_L4_2SATS_5DAY_6THDEG_V_JPL2205');
ncwriteatt(path, '/', 'DOI', '10.5067/SLREF-CDRV3');
end

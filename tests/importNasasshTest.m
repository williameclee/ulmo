%% IMPORTNASASSHTEST - Checks the weekly NASA-SSH netCDF importer with synthetic source files.

classdef importNasasshTest < matlab.unittest.TestCase

    methods (TestMethodSetup)
        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', pwd));
            mkdir('input');
        end
    end

    methods (Test)
        function preservesSingleMapAndMetadata(testCase)
            % A nonsquare grid detects axis swaps. The first value needs double precision.
            time = datetime(1999, 12, 27);
            values = [1 + 2^-40, -9999; -10, 10; 11, -11];
            writeMap(time, values);
            path = ulmo.ssh.importNasassh('input');
            testCase.verifyEqual(path, fullfile(pwd, "SSH", "NASASSH.nc"));
            testCase.verifyEqual(ncread(path, 'lon'), single([0.25; 0.75; 1.25]));
            testCase.verifyEqual(ncread(path, 'lat'), single([-0.25; 0.25]));
            testCase.verifyEqual(ncread(path, 'ssh'), [1 + 2^-40, -10, NaN; NaN, 10, NaN]);
            info = ncinfo(path, 'ssh');
            testCase.verifyEqual({info.Dimensions.Name}, {'lat', 'lon', 'time'});
            testCase.verifyEqual(info.Size, [2 3 1]);
            testCase.verifyEqual(info.Datatype, 'double');
            testCase.verifyGreaterThan(info.DeflateLevel, 0);
            testCase.verifyEqual(ncreadatt(path, 'ssh', 'units'), 'm');
            testCase.verifyEqual(ncreadatt(path, 'time', 'bounds'), 'time_bounds');
            testCase.verifyEqual({ncinfo(path, 'time_bounds').Dimensions.Name}, {'bnds', 'time'});
            [actual, bounds] = ulmo.nc.readTimeCoordinate(path);
            testCase.verifyEqual(actual, time);
            testCase.verifyEqual(bounds, time + days([-5 5]));
            testCase.verifyEqual(ncreadatt(path, '/', 'product_short_name'), 'NASA_SSH_REF_SIMPLE_GRID_V1');
            testCase.verifyEqual(ncreadatt(path, '/', 'doi'), '10.5067/NSREF-SG0V1');
            testCase.verifyEqual(ncreadatt(path, '/', 'mean_sea_surface'), 'DTU21');
            testCase.verifyEqual(ncreadatt(path, '/', 'gridding_method'), 'test method');
            % Keep local source paths and file inventories out of the aggregate.
            testCase.verifyEqual(sort(string({ncinfo(path).Attributes.Name})), ...
                ["doi", "gridding_method", "mean_sea_surface", "product_short_name"]);
            testCase.verifyEmpty(ncinfo(path, 'creation_time').Dimensions);
            testCase.verifyGreaterThan(ncread(path, 'creation_time'), 0);
        end

        function keepsMissingMapsAndSourceGaps(testCase)
            % Preserve overlapping windows and the gap after the all-missing map.
            time = datetime(2000, 1, 3) + days([0; 7; 21]);
            writeMap(time(3), [1, Inf; 2, -Inf; 3, NaN]);
            writeMap(time(2), -9999 * ones(3, 2));
            writeMap(time(1), [1 2; 3 4; 5 6]);
            [messages, path] = evalc('ulmo.ssh.importNasassh("input", BeQuiet=true)');
            testCase.verifyEmpty(messages);
            [actual, bounds] = ulmo.nc.readTimeCoordinate(path);
            testCase.verifyEqual(actual, time);
            testCase.verifyEqual(bounds, [time - days(5), time + days(5)]);
            testCase.verifyEqual(ncread(path, 'ssh'), ...
                cat(3, [1 3 5; 2 4 6], nan(2, 3), [1 2 3; NaN NaN NaN]));
        end

        function readsImportedLeapFebruary(testCase)
            % Four weekly maps produce one monthly grid. The small residual needs double precision.
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'aux'), ...
                IncludingSubfolders = true));
            dates = datetime(2000, 2, [7; 14; 21; 28]);
            values = repmat([0, 2; 1, -9999; 3, 4], 1, 1, 4);
            values(1, 1, :) = [8, 2^-35, -8, 0];
            values(2, 1, 4) = -9999;
            for i = 1:numel(dates)
                writeMap(dates(i), values(:, :, i));
            end
            ulmo.ssh.importNasassh("input", BeQuiet = true);

            args = {'OutputFormat', 'ndgrid', 'SaveData', false, 'BeQuiet', true};
            [weekly, sigma, time] = ssh2lonlatt("NASASSH", args{:}, Unit = "mm");
            values(values == -9999) = NaN;
            testCase.verifyEqual(weekly, 1000 * values);
            testCase.verifyEmpty(sigma);
            testCase.verifyEqual(time, dates);

            [monthly, sigma, time] = ssh2lonlatt("NASASSH", args{:}, TimeStep = "midmonth");
            testCase.verifyEqual(monthly, [2^-37, 2; 1, NaN; 3, 4]);
            testCase.verifyEmpty(sigma);
            testCase.verifyEqual(time, datetime(2000, 2, 15, 12, 0, 0));
            testCase.verifyEqual({dir(fullfile('SSH', '*.nc')).name}, {'NASASSH.nc'});
        end

        function protectsExistingFileAndCleansUp(testCase)
            % A failure on the second map must leave the existing aggregate intact.
            first = writeMap(datetime(2000, 1, 3), ones(3, 2));
            path = ulmo.ssh.importNasassh('input');
            ncwrite(first, 'ssha', zeros(3, 2));
            testCase.verifyError(@() ulmo.ssh.importNasassh('input'), 'ULMO:importNasassh:OutputExists');
            second = writeMap(datetime(2000, 1, 10), ones(3, 2));
            ncwriteatt(second, 'ssha', 'units', 'km');
            testCase.verifyError(@() ulmo.ssh.importNasassh('input', ForceNew=true), ...
                'ULMO:importNasassh:InvalidUnits');
            testCase.verifyEqual(ncread(path, 'ssh'), ones(2, 3));
            testCase.verifyEqual({dir(fullfile('SSH', '*.nc')).name}, {'NASASSH.nc'});

            ncwriteatt(second, 'ssha', 'units', 'm');
            testCase.verifyEqual(ulmo.ssh.importNasassh('input', ForceNew=true), path);
            testCase.verifyEqual(ncread(path, 'ssh'), cat(3, zeros(2, 3), ones(2, 3)));
        end

        function preservesConcurrentOutput(testCase)
            % Simulate another writer publishing just before the aggregate is linked.
            writeMap(datetime(2000, 1, 3), ones(3, 2));
            folder = fullfile('otherWriter', '+ulmo', '+nc');
            mkdir(folder);
            writelines(["function writeCreationTime(path)"
                        "writelines('first', fullfile(fileparts(path), 'NASASSH.nc'));"
                        "end"], fullfile(folder, 'writeCreationTime.m'));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(pwd, 'otherWriter')));
            try
                ulmo.ssh.importNasassh('input');
                testCase.verifyFail('The importer replaced a concurrent output.');
            catch exception
                testCase.assertClass(exception, 'matlab.exception.JavaException');
                testCase.verifyClass(exception.ExceptionObject, 'java.nio.file.FileAlreadyExistsException');
            end
            testCase.verifyEqual(readlines(fullfile('SSH', 'NASASSH.nc'), EmptyLineRule = 'skip'), "first");
            testCase.verifyEqual({dir(fullfile('SSH', '*.nc')).name}, {'NASASSH.nc'});
        end

        function rejectsInconsistentSource(testCase)
            % Check the metadata and grid of every map, including later inputs.
            writeMap(datetime(2000, 1, 3), ones(3, 2));
            path = writeMap(datetime(2000, 1, 10), ones(3, 2));
            runImport = @() ulmo.ssh.importNasassh('input');
            ncwriteatt(path, '/', 'mean_sea_surface', 'other');
            testCase.verifyError(runImport, 'ULMO:importNasassh:InvalidProduct');
            ncwriteatt(path, '/', 'mean_sea_surface', 'DTU21');
            ncwrite(path, 'latitude', single([-0.25; 0.75]));
            testCase.verifyError(runImport, 'ULMO:importNasassh:InvalidGrid');
            ncwrite(path, 'latitude', single([-0.25; 0.25]));
            ncwrite(path, 'time', ncread(path, 'time') + 1);
            testCase.verifyError(runImport, 'ULMO:importNasassh:InvalidTime');
            ncwrite(path, 'time', ncread(path, 'time') - 1);
            ncwriteatt(path, '/', 'time_coverage_end', '2000-01-09T00:00:00');
            testCase.verifyError(runImport, 'ULMO:importNasassh:InvalidTime');
            testCase.verifyEmpty(dir(fullfile('SSH', '*.nc')));
            ncwriteatt(path, '/', 'time_coverage_end', '2000-01-15T00:00:00');
            testCase.verifyEqual(ncread(runImport(), 'ssh'), ones(2, 3, 2));
            testCase.verifyEqual({dir(fullfile('SSH', '*.nc')).name}, {'NASASSH.nc'});
        end

        function rejectsMissingInputsAndDirectoryTarget(testCase)
            % ForceNew permits replacing a file only.
            testCase.verifyError(@() ulmo.ssh.importNasassh('input'), 'ULMO:importNasassh:MissingData');
            writeMap(datetime(2000, 1, 3), ones(3, 2));
            mkdir(fullfile('SSH', 'NASASSH.nc'));
            testCase.verifyError(@() ulmo.ssh.importNasassh('input', ForceNew=true), ...
                'ULMO:importNasassh:OutputExists');
        end
    end
end

function path = writeMap(time, values)
% Reproduce the raw product's precision, axis order and time encoding.
path = fullfile("input", "NASA-SSH_alt_ref_simple_grid_v1_" + string(time, 'yyyyMMdd') + ".nc");
nccreate(path, 'longitude', Dimensions = {'longitude', 3}, Datatype = 'single');
ncwrite(path, 'longitude', single([0.25; 0.75; 1.25]));
ncwriteatt(path, 'longitude', 'units', 'degrees_east');
nccreate(path, 'latitude', Dimensions = {'latitude', 2}, Datatype = 'single');
ncwrite(path, 'latitude', single([-0.25; 0.25]));
ncwriteatt(path, 'latitude', 'units', 'degrees_north');
nccreate(path, 'time');
ncwrite(path, 'time', seconds(time - datetime(1990, 1, 1)));
ncwriteatt(path, 'time', 'units', 'seconds since 1990-01-01');
nccreate(path, 'ssha', Dimensions = {'longitude', 3, 'latitude', 2}, FillValue = -9999);
ncwrite(path, 'ssha', values);
ncwriteatt(path, 'ssha', 'units', 'm');
ncwriteatt(path, 'ssha', 'valid_min', -10);
ncwriteatt(path, 'ssha', 'valid_max', 10);
ncwriteatt(path, '/', 'product_short_name', 'NASA_SSH_REF_SIMPLE_GRID_V1');
ncwriteatt(path, '/', 'mean_sea_surface', 'DTU21');
ncwriteatt(path, '/', 'gridding_method', 'test method');
ncwriteatt(path, '/', 'time_coverage_start', char(time - days(5), "yyyy-MM-dd'T'HH:mm:ss"));
ncwriteatt(path, '/', 'time_coverage_end', char(time + days(5), "yyyy-MM-dd'T'HH:mm:ss"));
end

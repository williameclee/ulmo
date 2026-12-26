%% GRIDREADERSPATIALOPTIONSTEST - Checks SSH and steric grid options and cache filenames.
%
% Created by
%   2026/12/18, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/26, En-Chi Lee (williameclee@gmail.com)

classdef gridReaderSpatialOptionsTest < matlab.unittest.TestCase

    properties (TestParameter)
        Reader = struct('SSH', @ulmo.ssh.ssh2lonlatt, 'Steric', @ulmo.steric.steric2lonlatt)
        SSHTimeStep = struct('native', [], 'monthly', "midmonth")
    end

    methods (TestMethodSetup)
        function createNativeGrids(testCase)
            fixtures = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fixtures));
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', folder.Folder));
            mkdir(fullfile(folder.Folder, 'SSH'));
            mkdir(fullfile(folder.Folder, 'STERIC', 'EN4c14'));

            dates = datetime(2020, 1, 15);
            lon = (0:90:270).';
            lat = [-90; 0; 90];
            sshs = cosd(lon) + sind(lat.');
            writeSSHGridFixture(fullfile(folder.Folder, 'SSH', 'NASASSH.nc'), dates, lon, lat, sshs);
            stericSl = sshs.';
            save(ulmo.steric.buildFilePath('EN4c14'), 'stericSl', 'dates', 'lon', 'lat');
        end
    end

    methods (Test)
        function usesReaderSpacingWithCentreOnly(testCase, Reader)
            [prefix, spacing, ext] = gridInfo(Reader);
            [grid, ~, ~, lon, lat] = Reader(LonOrigin = 0, BeQuiet = true);
            testCase.verifyEqual(lon, -180:spacing:180);
            testCase.verifyEqual(lat, (-90:spacing:90).');
            if isequal(Reader, @ulmo.ssh.ssh2lonlatt)
                suffix = ['-H', num2filename(spacing), 'O0_linear'];
            else
                suffix = '-O0-linear';
            end
            testCase.assertTrue(isfile([prefix, suffix, ext]));

            % An explicitly empty spacing reuses the centre-only cache.
            movefile([prefix, ext], [prefix, '.offline']);
            cached = Reader(MeshSize = [], LonOrigin = 0, BeQuiet = true);
            testCase.verifyEqual(cached, grid);
        end

        function resamplesSSHAndUncertaintyOnTheSameGrid(testCase)
            path = fullfile(getenv('IFILES'), 'SSH', 'MEaSUREs.nc');
            lon = (0:90:270).';
            lat = [-90; 0; 90];
            ssh = cosd(lon) + sind(lat.');
            writeSSHGridFixture(path, datetime(2020, 1, 15), lon, lat, ssh, 10 + 2 * ssh);
            [ssh, sigma, ~, lon, lat] = ulmo.ssh.ssh2lonlatt('MEaSUREs', MeshSize = 45, BeQuiet = true);
            % Linear interpolation halfway between adjacent native samples.
            expected = [1, 0.5, 0, -0.5, -1, -0.5, 0, 0.5, 1] + (-1:0.5:1).';
            testCase.verifyEqual(ssh, expected);
            testCase.verifyEqual(sigma, 10 + 2 * expected);

            cached = fullfile(getenv('IFILES'), 'SSH', 'MEaSUREs-H45O180_linear.nc');
            testCase.verifyEqual(ncread(cached, 'lon'), lon.');
            testCase.verifyEqual(ncread(cached, 'lat'), lat);
            testCase.verifyEqual(ncread(cached, 'ssh'), ssh);
            testCase.verifyEqual(ncread(cached, 'ssh_std'), sigma);

            % The cached spatial grid has no timestamps in the requested range.
            limits = datetime(2021, 1, [1 2]);
            testCase.verifyError(@() ulmo.ssh.ssh2lonlatt('MEaSUREs', limits, MeshSize = 45, ...
                OutputFormat = "ndgrid", BeQuiet = true), 'ULMO:selectTimeRange:EmptyTimeSelection');
        end

        function readsOnlyRequestedSlicesOfBothFields(testCase, SSHTimeStep)
            % Use fields without fill values so the fixture can record the ncread calls.
            folder = fullfile(getenv('IFILES'), 'SSH');
            if isempty(SSHTimeStep)
                path = fullfile(folder, 'MEaSUREs.nc');
                dates = datetime(2020, 1, (1:4).');
            else
                path = fullfile(folder, 'MEaSUREs-Tmidmonth.nc');
                starts = datetime(2020, (1:4).', 1);
                dates = mean([starts, starts + calmonths(1)], 2);
            end
            values = reshape(single(1:48), 4, 3, 4);
            writeSSHGridFixture(path, dates, (0:90:270).', [-90; 0; 90], values, 2 * values);
            reads = recordNcReads(testCase);
            [ssh, sigma, time] = ulmo.ssh.ssh2lonlatt("MEaSUREs", dates([2 3]), TimeStep = SSHTimeStep, BeQuiet = true);
            testCase.verifyEqual(time, dates(2:3).');
            testCase.verifyEqual(ssh, permute(values(:, :, 2:3), [2 1 3]));
            testCase.verifyEqual(sigma, 2 * ssh);
            reads.verifySlab('ssh', [1 1 2], [3 4 2]);
            reads.verifySlab('ssh_std', [1 1 2], [3 4 2]);
            testCase.verifyFalse(any(reads.names() == "time_bounds"));

            % Requesting bounds should read only the same pair of epochs.
            [~, ~, ~, ~, ~, timeInfo] = ulmo.ssh.ssh2lonlatt( ...
                "MEaSUREs", dates([2 3]), TimeStep = SSHTimeStep, BeQuiet = true);
            reads.verifySlab('time_bounds', [1 2], [2 2]);
            testCase.verifyEqual(timeInfo.timeBound, [time - days(5); time + days(5)]);
            testCase.verifyEqual(timeInfo.isTimeMean, ~isempty(SSHTimeStep));
        end

        function resamplesSquareSSHGridInBothFormats(testCase)
            % Equal coordinate lengths make the native latitude-first order ambiguous.
            path = fullfile(getenv('IFILES'), 'SSH', 'MEaSUREs.nc');
            lon = (0:90:270).';
            lat = (-90:60:90).';
            values = (1:4).' + [0, 1, 3, 8];
            writeSSHGridFixture(path, datetime(2020, 1, 15), lon, lat, values, 2 * values);

            % The equator lies midway between the two central latitudes.
            expected = [1, 2, 3, 4, 1] + [0; 2; 8];
            [ssh, sigma, ~, x, y] = ulmo.ssh.ssh2lonlatt('MEaSUREs', MeshSize = 90, SaveData = false, BeQuiet = true);
            testCase.verifyEqual(ssh, expected);
            testCase.verifyEqual(sigma, 2 * expected);
            testCase.verifyEqual(x, 0:90:360);
            testCase.verifyEqual(y, (-90:90:90).');

            [ssh, sigma, ~, x, y] = ulmo.ssh.ssh2lonlatt('MEaSUREs', MeshSize = 90, OutputFormat = "ndgrid", ...
                SaveData = false, BeQuiet = true);
            testCase.verifyEqual(ssh, expected.');
            testCase.verifyEqual(sigma, 2 * expected.');
            testCase.verifyEqual(x, (0:90:360).');
            testCase.verifyEqual(y, -90:90:90);
        end

        function keepsCubicInterpolationOnMeasuresGrid(testCase)
            % Use the single-precision 1/6-degree cell centres of a MEaSUREs latitude band.
            path = fullfile(getenv('IFILES'), 'SSH', 'MEaSUREs.nc');
            lon = single((0.5:2159.5).' / 6);
            lat = single((-29.5:29.5) / 6);
            values = zeros(numel(lon), numel(lat), 'single');
            values(:, abs(lat) < 1/6) = 1;
            writeSSHGridFixture(path, datetime(2020, 1, 15), lon, lat, values, 2 * values);

            [ssh, sigma, ~, x, y] = ulmo.ssh.ssh2lonlatt('MEaSUREs', MeshSize = 1, ...
                Interpolation = "cubic", SaveData = false, BeQuiet = true);
            % At the equator the two central rows each have cubic weight 9/16.
            testCase.verifyEqual(ssh(y == 0, x == 180), single(9/8), AbsTol = single(1e-6));
            testCase.verifyEqual(sigma(y == 0, x == 180), single(9/4), AbsTol = single(1e-6));
            testCase.verifyTrue(all(isnan(ssh(abs(y) > max(lat), :)), 'all'));
            testCase.verifyTrue(all(isnan(sigma(abs(y) > max(lat), :)), 'all'));
        end

        function keepsDoublePrecisionOnCubicNasasshGrid(testCase)
            % NASA-SSH half-degree centres are exact in both precisions.
            path = fullfile(getenv('IFILES'), 'SSH', 'NASASSH.nc');
            lon = single((0.25:0.5:359.75).');
            lat = single(-1.75:0.5:1.75);
            values = repmat(1 + 2^-35, numel(lon), numel(lat));
            writeSSHGridFixture(path, datetime(2020, 1, 6), lon, lat, values);
            [ssh, ~, ~, x, y] = ulmo.ssh.ssh2lonlatt('NASASSH', MeshSize = 1, ...
                Interpolation = "cubic", SaveData = false, BeQuiet = true);
            testCase.verifyEqual(ssh(y == 0, x == 180), 1 + 2^-35);
        end

        function storesOneMapPerChunkForBothSSHVariables(testCase)
            % Verify the storage settings on a cache with multiple timestamps.
            folder = fullfile(getenv('IFILES'), 'SSH');
            lon = (0:90:270).';
            lat = [-90; 0; 90];
            values = reshape(1:24, 4, 3, 2);
            time = datetime(2020, 1, [1; 2]);
            writeSSHGridFixture(fullfile(folder, 'MEaSUREs.nc'), time, lon, lat, values, values + 10);
            [ssh, sigma] = ulmo.ssh.ssh2lonlatt('MEaSUREs', MeshSize = 45, BeQuiet = true);
            files = dir(fullfile(folder, 'MEaSUREs-*.nc'));
            testCase.assertNumElements(files, 1);
            cached = fullfile(folder, files.name);
            % Native coverage windows do not turn spatial interpolation into an average.
            [~, timeBound] = ulmo.nc.readTimeCoordinate(cached);
            testCase.verifyEqual(timeBound, [time - days(5), time + days(5)]);
            testCase.verifyFalse(ismember('cell_methods', {ncinfo(cached, 'ssh').Attributes.Name}));
            for name = ["ssh", "ssh_std"]
                info = ncinfo(cached, name);
                testCase.verifyEqual(info.ChunkSize, [5, 9, 1]);
                testCase.verifyEqual(info.DeflateLevel, 4);
                testCase.verifyTrue(info.Shuffle);
                testCase.verifyTrue(isnan(info.FillValue));
                testCase.verifyEqual(ncreadatt(cached, name, 'units'), 'm');
            end
            testCase.verifyEqual(ncread(cached, 'ssh'), ssh);
            testCase.verifyEqual(ncread(cached, 'ssh_std'), sigma);
        end

        function preservesDeclaredTimeMeanOnSpatialGrid(testCase)
            % Spatial resampling retains an explicit time mean and its original bounds.
            folder = fullfile(getenv('IFILES'), 'SSH');
            source = fullfile(folder, 'NASASSH.nc');
            ncwriteatt(source, 'ssh', 'cell_methods', 'time: mean');
            [~, expected] = ulmo.nc.readTimeCoordinate(source);
            [~, ~, ~, ~, ~, native] = ulmo.ssh.ssh2lonlatt("NASASSH", BeQuiet = true);
            testCase.verifyEqual(native, struct('timeBound', expected.', 'isTimeMean', true));
            [~, ~, ~, ~, ~, unsaved] = ulmo.ssh.ssh2lonlatt("NASASSH", MeshSize = 45, ...
                SaveData = false, BeQuiet = true);
            testCase.verifyEqual(unsaved, native);
            [~, ~, ~, ~, ~, timeInfo] = ulmo.ssh.ssh2lonlatt("NASASSH", MeshSize = 45, BeQuiet = true);
            testCase.verifyEqual(timeInfo, native);
            cached = fullfile(folder, 'NASASSH-H45O180_linear.nc');
            testCase.verifyEqual(ncreadatt(cached, 'ssh', 'cell_methods'), 'time: mean');
            delete(source);
            [~, ~, ~, ~, ~, timeInfo] = ulmo.ssh.ssh2lonlatt("NASASSH", MeshSize = 45, BeQuiet = true);
            testCase.verifyEqual(timeInfo, native);
        end

        function rebuildsMissingBoundsOnlyWhenRequested(testCase, SSHTimeStep)
            % A spatial or monthly cache can supply the field before its bounds are needed.
            folder = fullfile(getenv('IFILES'), 'SSH');
            time = datetime(2020, 1, [1; 31]);
            writeSSHGridFixture(fullfile(folder, 'MEaSUREs.nc'), time, (0:90:270).', ...
                [-90; 0; 90], ones(4, 3, 2));
            args = {'MEaSUREs', 'MeshSize', 45, 'TimeStep', SSHTimeStep, 'BeQuiet', true};
            [grid, ~, ~, ~, ~, expected] = ulmo.ssh.ssh2lonlatt(args{:});
            file = dir(fullfile(folder, 'MEaSUREs-*.nc'));
            cached = fullfile(folder, file.name);
            ncid = netcdf.open(cached, 'WRITE');
            closeFile = onCleanup(@() netcdf.close(ncid));
            netcdf.renameVar(ncid, netcdf.inqVarID(ncid, 'time_bounds'), 'hidden');
            clear closeFile

            testCase.verifyEqual(ulmo.ssh.ssh2lonlatt(args{:}), grid);
            testCase.verifyFalse(ulmo.nc.hasVariables(cached, "time_bounds"));
            [~, ~, ~, ~, ~, timeInfo] = ulmo.ssh.ssh2lonlatt(args{:}, SaveData = false);
            testCase.verifyEqual(timeInfo, expected);
            testCase.verifyFalse(ulmo.nc.hasVariables(cached, "time_bounds"));
            [~, ~, ~, ~, ~, timeInfo] = ulmo.ssh.ssh2lonlatt(args{:});
            testCase.verifyEqual(timeInfo, expected);
            [~, saved] = ulmo.nc.readTimeCoordinate(cached);
            testCase.verifyEqual(saved, expected.timeBound.');
        end

        function keepsPrecisionWhenSSHCoordinatesMatch(testCase)
            path = fullfile(getenv('IFILES'), 'SSH', 'MEaSUREs.nc');
            lon = (0:90:360).';
            lat = [-90; 0; 90];
            expected = lon + lat.' + 1e-9;
            writeSSHGridFixture(path, datetime(2020, 1, 15), lon, lat, expected, expected + 100);
            [ssh, sigma] = ulmo.ssh.ssh2lonlatt('MEaSUREs', MeshSize = 90, OutputFormat = "ndgrid", ...
                SaveData = false, BeQuiet = true);
            testCase.verifyEqual(ssh, expected);
            testCase.verifyEqual(sigma, expected + 100);
        end

        function usesLinearSpatialInterpolationForSSHMeans(testCase)
            path = fullfile(getenv('IFILES'), 'SSH', 'NASASSH.nc');
            lon = (0:90:270).';
            lat = [-90; 0; 90];
            values = cosd(lon) + sind(lat.');
            writeSSHGridFixture(path, datetime(2020, 1, [1; 2]), lon, lat, cat(3, values, values + 2));
            [ssh, sigma] = ulmo.ssh.ssh2lonlatt(TimeStep = 2, Interpolation = "mean", ...
                MeshSize = 45, SaveData = false, BeQuiet = true);
            testCase.verifyEqual(ssh(3, 2), 1.5);
            testCase.verifyEmpty(sigma);
        end

        function interpolatesInTimeBeforeSpace(testCase)
            % Nonlinear interpolation in time and longitude depends on the order.
            path = fullfile(getenv('IFILES'), 'SSH', 'MEaSUREs.nc');
            lon = (0:90:270).';
            lat = -90:45:90;
            dates = datetime(2020, 1, (1:2:9).');
            samples = [1 4 2 3 1; 2 1 6 4 2; 5 3 1 3 4; 3 2 2 4 6];
            values = repmat(reshape(samples, 4, 1, []), 1, numel(lat), 1);
            writeSSHGridFixture(path, dates, lon, lat, values, values.^2);

            % Interpolate 4 January at each longitude, then evaluate at 135 degrees.
            % All latitudes have identical values. Extend longitude periodically.
            target = datetime(2020, 1, 4);
            args = {'TimeStep', days(3), 'Interpolation', 'makima', 'MeshSize', 45, 'BeQuiet', true};
            [unsaved, unsavedStd] = ulmo.ssh.ssh2lonlatt("MEaSUREs", [target target], args{:}, SaveData = false);
            folder = fileparts(path);
            testCase.verifyEmpty(dir(fullfile(folder, 'MEaSUREs-*.nc')));
            [ssh, sigma, time, x, y] = ulmo.ssh.ssh2lonlatt("MEaSUREs", [target target], args{:});
            testCase.verifyEqual(ssh, unsaved);
            testCase.verifyEqual(sigma, unsavedStd);
            testCase.verifyEqual(time, target);
            native = interp1(dates, samples.', target, 'makima');
            nativeStd = interp1(dates, samples.'.^2, target, 'makima');
            periodic = [4 1:4 1];
            testCase.verifyEqual(ssh(y == 0, x == 135), ...
                interp1(-90:90:360, native(periodic), 135, 'makima'), 'AbsTol', 1e-12);
            testCase.verifyEqual(sigma(y == 0, x == 135), ...
                interp1(-90:90:360, nativeStd(periodic), 135, 'makima'), 'AbsTol', 1e-12);

            % A limited request saves all fixed-step timestamps and both fields.
            files = dir(fullfile(folder, 'MEaSUREs-*.nc'));
            testCase.assertNumElements(files, 1);
            cache = fullfile(folder, files.name);
            testCase.verifyFalse(ulmo.nc.hasVariables(cache, "time_bounds"));
            testCase.verifyFalse(ismember('cell_methods', {ncinfo(cache, 'ssh').Attributes.Name}));
            delete(path);
            [cached, cachedStd, time] = ulmo.ssh.ssh2lonlatt("MEaSUREs", args{:});
            testCase.verifyEqual(time, datetime(2020, 1, [1, 4, 7]));
            testCase.verifyEqual(cached(:, :, 2), ssh);
            testCase.verifyEqual(cachedStd(:, :, 2), sigma);
        end

        function interpolatesNativeMeansAndRmsIndependently(testCase)
            % No single timestamp supplies all four corners of either field.
            path = fullfile(getenv('IFILES'), 'SSH', 'MEaSUREs.nc');
            lon = (0:90:270).';
            lat = [-90; 0; 90];
            values = cat(3, 2 * ones(4, 3), 10 * ones(4, 3));
            values(1, 1, 1) = NaN;
            values(2, 1, 2) = NaN;
            errors = cat(3, ones(4, 3), 7 * ones(4, 3));
            errors(1, 2, 2) = NaN;
            errors(2, 2, 1) = NaN;
            writeSSHGridFixture(path, datetime(2020, 1, [1; 2]), lon, lat, values, errors);

            [ssh, sigma, ~, x, y] = ulmo.ssh.ssh2lonlatt("MEaSUREs", TimeStep = days(2), ...
                Interpolation = "mean", MeshSize = 45, SaveData = false, BeQuiet = true);
            % At (45, -45), bilinear interpolation gives equal weight to each corner.
            testCase.verifyEqual(ssh(y == -45, x == 45), mean([10 2 6 6]));
            testCase.verifyEqual(sigma(y == -45, x == 45), mean([5 5 1 7]));
        end

        function preservesDecodedPrecisionInEpochFiles(testCase)
            % Packed SSH decodes to single. The uncertainty requires double.
            folder = fullfile(getenv('IFILES'), 'SSH');
            path = fullfile(folder, 'MEaSUREs.nc');
            lon = single((0:90:270).');
            lat = single([-90; 0; 90]);
            dates = datetime(2020, 1, [1; 31]);
            stored = reshape(int32(1:24), 4, 3, 2);
            errors = double(stored) + 2^-32;
            writeSSHGridFixture(path, dates, lon, lat, stored, errors);
            ncwriteatt(path, 'ssh', 'scale_factor', 1e-4);
            ncwriteatt(path, 'ssh', 'data_type', 'single');

            bounds = [datetime(2020, 1, 1), datetime(2020, 2, 1)];
            for spacing = {[], 45}
                args = {'TimeStep', 'midmonth', 'MeshSize', spacing{1}, 'BeQuiet', true};
                [ssh, sigma, time, x, y] = ulmo.ssh.ssh2lonlatt("MEaSUREs", args{:});
                if isempty(spacing{1})
                    cache = fullfile(folder, 'MEaSUREs-Tmidmonth.nc');
                    testCase.verifyEqual(ssh, mean(single(double(stored) * 1e-4), 3).');
                    testCase.verifyEqual(sigma, sqrt(mean(errors.^2, 3)).');
                    testCase.verifyEqual(x, lon.');
                    testCase.verifyEqual(y, lat);
                else
                    cache = fullfile(folder, 'MEaSUREs-Tmidmonth-H45O180_linear.nc');
                end

                [savedTime, savedBounds] = ulmo.nc.readTimeCoordinate(cache);
                testCase.verifyEqual(savedTime, mean(bounds, 2));
                testCase.verifyEqual(savedBounds, bounds);
                testCase.verifyEqual(ncread(cache, 'lon'), x.');
                testCase.verifyEqual(ncread(cache, 'lat'), y);
                testCase.verifyEqual(ncreadatt(cache, 'ssh', 'cell_methods'), 'time: mean');
                testCase.verifyEqual(ncreadatt(cache, 'ssh', 'standard_name'), ...
                    'sea_surface_height_above_mean_sea_level');
                testCase.verifyNotEmpty(ulmo.nc.readCreationTime(cache));
                testCase.verifyClass(ssh, 'single');
                testCase.verifyClass(sigma, 'double');
                for name = ["ssh", "ssh_std"]
                    info = ncinfo(cache, name);
                    testCase.verifyEqual({info.Dimensions.Name}, {'lat', 'lon', 'time'});
                    testCase.verifyEqual(info.Size, [numel(y), numel(x), 1]);
                    testCase.verifyEqual(info.ChunkSize, [numel(y), numel(x), 1]);
                    testCase.verifyEqual(info.DeflateLevel, 4);
                    testCase.verifyTrue(info.Shuffle);
                    testCase.verifyTrue(isnan(info.FillValue));
                    testCase.verifyEqual(ncreadatt(cache, name, 'units'), 'm');
                end
                testCase.verifyEqual(ncinfo(cache, 'ssh').Datatype, 'single');
                testCase.verifyEqual(ncinfo(cache, 'ssh_std').Datatype, 'double');
                [cached, cachedStd, cachedTime] = ulmo.ssh.ssh2lonlatt("MEaSUREs", args{:});
                testCase.verifyEqual(cached, ssh);
                testCase.verifyEqual(cachedStd, sigma);
                testCase.verifyEqual(cachedTime, time);
            end
        end

        function startsFromNativeFileOnSpatialCacheMiss(testCase)
            folder = fullfile(getenv('IFILES'), 'SSH');
            path = fullfile(folder, 'MEaSUREs.nc');
            dates = datetime(2020, 1, [1; 31]);
            lon = (0:90:270).';
            lat = [-90; 0; 90];
            values = ones(4, 3, 2);
            args = {'MEaSUREs', 'TimeStep', 'midmonth', 'BeQuiet', true};
            writeSSHGridFixture(path, dates, lon, lat, values, 10 * values);
            original = ulmo.ssh.ssh2lonlatt(args{:});

            % The monthly cache belongs to a different request, even with the same epochs.
            writeSSHGridFixture(path, dates, lon, lat, 2 * values, 20 * values);
            [ssh, sigma] = ulmo.ssh.ssh2lonlatt(args{:}, MeshSize = 45);
            testCase.verifyEqual(ssh, 2 * ones(5, 9));
            testCase.verifyEqual(sigma, 20 * ones(5, 9));
            delete(path);
            testCase.verifyEqual(ulmo.ssh.ssh2lonlatt(args{:}), original);
            testCase.verifyEqual(ulmo.ssh.ssh2lonlatt(args{:}, MeshSize = 45), ssh);
            testCase.verifyError(@() ulmo.ssh.ssh2lonlatt(args{:}, MeshSize = 90), 'ULMO:InputDataNotFound');
        end

        function rejectsEmptyMonthlySchedule(testCase)
            % A single 15 January sample does not span the January midpoint.
            path = fullfile(getenv('IFILES'), 'SSH', 'MEaSUREs.nc');
            writeSSHGridFixture(path, datetime(2020, 1, 15), (0:90:270).', [-90; 0; 90], ...
                ones(4, 3), ones(4, 3));
            testCase.verifyError(@() ulmo.ssh.ssh2lonlatt("MEaSUREs", TimeStep = "midmonth", ...
                MeshSize = 45, BeQuiet = true), 'ULMO:ssh2lonlatt:EmptyTimeSelection');
            testCase.verifyEmpty(dir(fullfile(getenv('IFILES'), 'SSH', 'MEaSUREs-*.nc')));
        end

        function keepsSpacingAndCentreSuffixesDistinct(testCase, Reader)
            [prefix, ~, ext] = gridInfo(Reader);
            [grid, ~, ~, lon] = Reader(MeshSize = 90, BeQuiet = true);
            testCase.verifyEqual(lon, 0:90:360);
            if isequal(Reader, @ulmo.ssh.ssh2lonlatt)
                testCase.assertTrue(isfile([prefix, '-H90O180_linear.nc']));
            else
                testCase.assertTrue(isfile([prefix, '-H90-linear.mat']));
            end

            [shifted, ~, ~, lon] = Reader(MeshSize = [90, -90], BeQuiet = true);
            testCase.verifyEqual(lon, -270:90:90);
            if isequal(Reader, @ulmo.ssh.ssh2lonlatt)
                testCase.assertTrue(isfile([prefix, '-H90On90_linear.nc']));
            else
                testCase.assertTrue(isfile([prefix, '-H90O-90-linear.mat']));
            end

            movefile([prefix, ext], [prefix, '.offline']);
            testCase.verifyEqual(Reader(MeshSize = 90, BeQuiet = true), grid);
            testCase.verifyEqual(Reader(MeshSize = 90, LonOrigin = -90, BeQuiet = true), shifted);
        end

        function keepsNativeGridWithEmptySpacing(testCase, Reader)
            % Without a longitude centre, empty spacing preserves the native grid.
            grid = Reader(MeshSize = [], SaveData = false, BeQuiet = true);
            testCase.verifyEqual(grid, cosd(0:90:270) + sind((-90:90:90).'));
        end

        function rejectsNaNSpacing(testCase, Reader)
            % Both readers reject NaN even when the longitude centre is valid.
            testCase.verifyError(@() Reader(MeshSize = NaN), 'MATLAB:validators:mustBeFinite');
            testCase.verifyError(@() Reader(MeshSize = [NaN, 0]), 'MATLAB:validators:mustBeFinite');
        end

        function rejectsDuplicateCentre(testCase, Reader)
            testCase.verifyError(@() Reader(MeshSize = [90, 0], LonOrigin = 180), ...
                'ULMO:resolveGridSpecs:InvalidGridSize');
        end
    end
end

function [prefix, spacing, ext] = gridInfo(reader)
if isequal(reader, @ulmo.ssh.ssh2lonlatt)
    ext = '.nc';
    prefix = fullfile(getenv('IFILES'), 'SSH', 'NASASSH');
    spacing = 1/6;
else
    ext = '.mat';
    prefix = fullfile(getenv('IFILES'), 'STERIC', 'EN4c14', 'EN4c14-StericSeaLevel');
    spacing = 0.5;
end
end

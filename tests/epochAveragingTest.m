%% EPOCHAVERAGINGTEST - Unit tests for epoch averaging, temporal interpolation, and GRACE epoch utilities.
%
% Last modified
%   2026/12/24, En-Chi Lee (williameclee@gmail.com)

classdef epochAveragingTest < matlab.unittest.TestCase

    methods (Test)

        function testAverageTemporalDatetime(testCase)
            % Synthetic data checks independent of external product files using datetime.
            dates = datetime(2020, 1, 1) + days(0:59)';
            mesh = reshape(1:60, 1, 1, []);
            epochs = [datetime(2020, 1, 1), datetime(2020, 2, 1); ...
                datetime(2020, 2, 1), datetime(2020, 3, 1); ...
                datetime(2020, 4, 1), datetime(2020, 5, 1)];
            [vals, labels] = ulmo.time.averageTemporal(dates, mesh, epochs);

            testCase.verifyEqual(squeeze(vals(1, 1, 1:2)), [16; 46]);
            testCase.verifyTrue(isnan(vals(1, 1, 3)));
            testCase.verifyEqual(labels, mean(epochs, 2));
        end

        function testAverageTemporalDatenum(testCase)
            % Synthetic data checks using numeric datenum and handling NaNs.
            dates = datetime(2020, 1, 1) + days(0:59)';
            mesh = reshape(1:60, 1, 1, []);
            epochs = [datetime(2020, 1, 1), datetime(2020, 2, 1); ...
                datetime(2020, 2, 1), datetime(2020, 3, 1); ...
                datetime(2020, 4, 1), datetime(2020, 5, 1)];
            mesh(1, 1, 1) = NaN;
            vals = ulmo.time.averageTemporal(datenum(dates), mesh, datenum(epochs)); %#ok<DATNM>

            testCase.verifyEqual(vals(1, 1, 1), 16.5);
        end

        function testAverageTemporalNumericTypes(testCase)
            % Integer inputs need fractional means and NaNs. Single inputs retain their precision.
            dates = datetime(2020, 1, [1, 2]);
            epochs = [dates(1), dates(2) + days(1); dates(2) + days(1), dates(2) + days(2)];
            data = reshape(int16([-2, 1]), 1, 1, []);
            averages = ulmo.time.averageTemporal(dates, data, epochs);
            testCase.verifyClass(averages, 'double');
            testCase.verifyEqual(averages(:), [-0.5; NaN]);

            averages = ulmo.time.averageTemporal(dates, single(data), epochs);
            testCase.verifyClass(averages, 'single');
            testCase.verifyEqual(averages(:), single([-0.5; NaN]));
        end

        function testAverageTemporalOverlap(testCase)
            % Overlapping epochs share the second sample and exclude their end times.
            dates = datetime(2020, 1, 1:4);
            epochs = [dates(1), dates(3); dates(2), dates(4)];
            data = reshape([2, 4, 8, 16; NaN, NaN, 5, 9], 2, 1, []);
            [values, labels] = ulmo.time.averageTemporal(dates, data, epochs);
            testCase.verifyEqual(values, reshape([3, 6; NaN, 5], 2, 1, []));
            testCase.verifyEqual(labels, dates(2:3).');
        end

        function testMonthlyMeanWindows(testCase)
            % Selecting a midpoint keeps the entire leap-year February window.
            dates = datetime(2020, 1, 1) + days(0:90);
            limits = datetime(2020, 2, [14, 16]);
            epochs = ulmo.time.buildEpochBounds(dates, 'midmonth', limits);
            testCase.verifyEqual(epochs, [datetime(2020, 2, 1), datetime(2020, 3, 1)]);
            testCase.verifySize(ulmo.time.buildEpochBounds(dates, 'midmonth', dates(1:2)), [0 2]);
        end

        function testFixedStepMeanWindows(testCase)
            % Boundary samples belong to the window on their right.
            dates = datetime(2020, 1, 1) + days(0:8);
            epochs = ulmo.time.buildEpochBounds(dates, days(4), []);
            testCase.verifyEqual(epochs, dates(1) + days([0 4; 4 8; 8 12]));
            [values, labels] = ulmo.time.averageTemporal(dates, reshape(0:8, 1, 1, []), epochs);
            testCase.verifyEqual(labels, dates(1) + days([2; 6; 10]));
            testCase.verifyEqual(values(:), [1.5; 5.5; 8]);
        end

        function testFixedStepStartsAtLowerLimit(testCase)
            % The last epoch starts at the upper limit and keeps its full duration.
            dates = datetime(2020, 1, 1:9);
            limits = dates([2 6]);
            expected = datetime(2020, 1, [2 6; 6 10]);
            testCase.verifyEqual(ulmo.time.buildEpochBounds(dates, days(4), limits), expected);
            serialLimits = datenum(limits); %#ok<DATNM>
            testCase.verifyEqual(ulmo.time.buildEpochBounds(dates, 4, serialLimits), expected);
            testCase.verifyError(@() ulmo.time.buildEpochBounds(dates, 4, flip(limits)), ...
                'ULMO:notValidTimeRange');
        end

        function testReadersRejectPositionalSampling(testCase)
            % The second positional input must be a range. Sampling is named.
            readers = {@ulmo.ssh.ssh2lonlatt, @ulmo.steric.steric2lonlatt};
            products = {'MEaSUREs', 'EN4c14'};

            for iReader = 1:numel(readers)
                reader = readers{iReader};
                product = products{iReader};
                for step = {7, days(7), 'midmonth'}
                    testCase.verifyError(@() reader(product, step{1}), 'ULMO:notValidTimeRange');
                end
                testCase.verifyError(@() reader(product, [], [], datetime(2020, 1, [1 31])), ...
                    'MATLAB:TooManyInputs');
            end
        end

        function testSSHGraceCache(testCase)
            % A subset request caches the full spatial grid and all epoch means.
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', folder.Folder));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('ORIGINALGRACEDATA', folder.Folder));
            fixtures = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fixtures));
            sshFolder = fullfile(folder.Folder, 'SSH');
            refFolder = fullfile(folder.Folder, 'RL06', 'CSR');
            mkdir(sshFolder);
            mkdir(refFolder);
            refFile = fullfile(refFolder, 'GSM-2_test_BA01_0600');
            writelines(["# End of YAML header"; ...
                "GRCOF2 0 0 1 0 0 0 20200101.0000 20200201.0000 0"], refFile);

            dates = (datetime(2020, 1, 1):datetime(2020, 2, 29))';
            lon = [0; 180];
            lat = [-90; 90];
            sshs = lon + reshape(1:numel(dates), 1, 1, []) + 0 * lat';
            sshErrors = 2 * sshs;
            rawPath = fullfile(sshFolder, 'MEaSUREs.nc');
            writeSSHGridFixture(rawPath, dates, lon, lat, sshs, sshErrors);

            % A spatial-only cache must be ignored on a miss for the GRACE grid.
            sshs(:) = NaN;
            writeSSHGridFixture(fullfile(sshFolder, 'MEaSUREs-H90O180_linear.nc'), dates, lon, lat, sshs, sshErrors);

            limits = datetime(2020, 1, [16, 17]);
            [subset, ~, subsetDates] = ulmo.ssh.ssh2lonlatt('MEaSUREs', limits, TimeStep = 'GRACE', MeshSize = 90, BeQuiet = true);
            testCase.verifyEqual(subsetDates, datetime(2020, 1, 16, 12, 0, 0));
            testCase.verifyEqual(subset(2, 2), 90 + 16);

            testCase.assertTrue(isfile(fullfile(sshFolder, 'MEaSUREs-Tgrace-H90O180_linear.nc')));
            testCase.verifyFalse(isfile(fullfile(sshFolder, 'MEaSUREs-Tgrace.nc')));

            % A cache hit must work without the raw grid or reference epochs.
            delete(rawPath);
            delete(refFile);
            [ssh, sigma, labels, x, y] = ulmo.ssh.ssh2lonlatt('MEaSUREs', TimeStep = "GRACE", MeshSize = 90, BeQuiet = true);
            testCase.verifyEqual(labels, [subsetDates; datetime(2020, 2, 15, 12, 0, 0)]);
            testCase.verifyEqual(x, 0:90:360);
            testCase.verifyEqual(y, (-90:90:90)');
            testCase.verifyEqual(ssh(2, 2, 2), 90 + mean(32:60));
            % At (90, 0), interpolate the February RMS from all four native cells.
            februaryRms = sqrt(mean(sshErrors(:, :, 32:60).^2, 3));
            testCase.verifyEqual(sigma(2, 2, 2), mean(februaryRms, 'all'), 'RelTol', 1e-12);
        end

        function testStericGraceCache(testCase)
            % Difference components subtract separately processed epoch means.
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', folder.Folder));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('ORIGINALGRACEDATA', folder.Folder));
            stericFolder = fullfile(folder.Folder, 'STERIC', 'EN4c14');
            refFolder = fullfile(folder.Folder, 'RL06', 'CSR');
            mkdir(stericFolder);
            mkdir(refFolder);
            refFile = fullfile(refFolder, 'GSM-2_test_BA01_0600');
            writelines(["# End of YAML header"; ...
                "GRCOF2 0 0 1 0 0 0 20200101.0000 20200201.0000 0"], refFile);

            dates = datetime(2020, [1; 1; 2; 2], [1; 20; 1; 29]);
            lon = [0, 180];
            lat = [-90; 0; 90];
            stericSl = zeros(size(lat)) + lon + reshape([10, 100, 20, 40], 1, 1, []);
            halostericSl = repmat(reshape([3, NaN, 4, 6], 1, 1, []), 3, 2);
            rawPath = fullfile(stericFolder, 'EN4c14-StericSeaLevel.mat');
            save(rawPath, 'dates', 'lon', 'lat', 'stericSl', 'halostericSl');

            % A spatial-only cache with different values must be ignored.
            stericSl(:) = NaN;
            save(fullfile(stericFolder, 'EN4c14-StericSeaLevel-H90-linear.mat'), ...
                'dates', 'lon', 'lat', 'stericSl', 'halostericSl');
            limits = datetime(2020, 1, [16, 17]);
            args = {'Component', 'non-halosteric', 'BeQuiet', true};
            subset = ulmo.steric.steric2lonlatt('EN4c14', limits, args{:}, TimeStep = 'GRACE', MeshSize = 90);
            testCase.verifyEqual(subset(2, 2), 142);
            total = ulmo.steric.steric2lonlatt('EN4c14', limits, TimeStep = 'GRACE', MeshSize = 90, ...
                Component = 'total', BeQuiet = true);
            testCase.verifyEqual(total(2, 2), 145);

            % The wider request must succeed using only the shared configuration cache.
            delete(rawPath);
            delete(refFile);
            [steric, sigma, labels, x, y] = ulmo.steric.steric2lonlatt('EN4c14', args{:}, TimeStep = "GRACE", MeshSize = 90);
            testCase.verifyEqual(labels, datetime(2020, [1; 2], [16; 15], 12, 0, 0));
            testCase.verifyEqual(squeeze(steric(2, 2, :)), [142; 115]);
            testCase.verifyEqual(x, 0:90:360);
            testCase.verifyEqual(y, (-90:90:90)');
            % Unavailable steric uncertainty is represented by a zero grid.
            testCase.verifyEqual(sigma, zeros(size(steric), 'like', steric));
        end

        function testStericGraceTimeSelection(testCase)
            % Time selection slices the complete cached record without changing epoch samples.
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', folder.Folder));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('ORIGINALGRACEDATA', folder.Folder));
            stericFolder = fullfile(folder.Folder, 'STERIC', 'EN4c14');
            refFolder = fullfile(folder.Folder, 'RL06', 'CSR');
            mkdir(stericFolder);
            mkdir(refFolder);
            writelines(["# End of YAML header"; ...
                "GRCOF2 0 0 1 0 0 0 20200101.0000 20200201.0000 0"], ...
                fullfile(refFolder, 'GSM-2_test_BA01_0600'));
            dates = [datetime(2020, 1, 16, 12, 0, 0); datetime(2020, 2, 1); datetime(2020, 2, 15, 12, 0, 0)];
            lon = [0, 180];
            lat = [-90; 0; 90];
            stericSl = repmat(reshape([4, 8, 12], 1, 1, []), 3, 2);
            save(fullfile(stericFolder, 'EN4c14-StericSeaLevel.mat'), 'dates', 'lon', 'lat', 'stericSl');

            args = {'Component', 'total', 'BeQuiet', true};
            [fullGrid, ~, labels] = ulmo.steric.steric2lonlatt('EN4c14', args{:}, TimeStep = 'GRACE');
            testCase.verifyEqual(labels, dates([1, 3]));
            testCase.verifyEqual(squeeze(fullGrid(1, 1, :)), [4; 10]);
            ranges = [datetime(2022, 1, 1), datetime(2022, 3, 1); ...
                datetime(2020, 2, 10), datetime(2020, 4, 1); ...
                datetime(2019, 12, 1), dates(1)];

            for iRange = 1:size(ranges, 1)
                limits = ranges(iRange, :);
                keep = labels >= limits(1) & labels <= limits(2);
                [grid, ~, selected] = ulmo.steric.steric2lonlatt('EN4c14', limits, args{:}, TimeStep = 'GRACE');
                testCase.verifyEqual(selected, labels(keep));
                testCase.verifyEqual(grid, fullGrid(:, :, keep));
            end

        end

        function testInterpTemporal(testCase)
            % Coarse steps sample the interpolant even when several inputs span one step.
            dates = datetime(2020, 1, 1) + days(0:30)';
            mesh = reshape((0:30) .^ 2, 1, 1, []);
            mesh = cat(1, mesh, mesh + 100);
            [values, labels] = interptemporal(dates, mesh, days(10.5), BeQuiet = true);
            testCase.verifyEqual(labels(:), dates(1) + days([0; 10.5; 21]));
            expected = [0; (100 + 121) / 2; 441];
            testCase.verifyEqual(squeeze(values(1, 1, :)), expected);
            testCase.verifyEqual(squeeze(values(2, 1, :)), expected + 100);

            % Numeric dates and a time range use the same fixed grid and requested method.
            [values, labels] = interptemporal(datenum(dates), mesh, 10.5, 'previous', ...
                TimeRange = dates([10, 15]), BeQuiet = true); %#ok<DATNM>
            testCase.verifyEqual(labels, datenum(dates(1)) + 10.5); %#ok<DATNM>
            testCase.verifyEqual(values, [100; 200]);
        end

        function testInterpTemporalRejectsAveragingOptions(testCase)
            % Named epochs and means belong to the product readers.
            dates = datetime(2020, 1, 1:3);
            mesh = reshape(1:3, 1, 1, []);
            testCase.verifyError(@() interptemporal(dates, mesh, 'GRACE'), 'MATLAB:validators:mustBeA');
            testCase.verifyError(@() interptemporal(dates, mesh, "midmonth"), 'MATLAB:validators:mustBeA');
            % Reject averaging on native, coarser and empty output grids.
            limits = datetime(2020, 2, 1:2);
            for step = days([1, 2])
                testCase.verifyError(@() interptemporal(dates, mesh, step, 'mean'), ...
                    'ULMO:interpTemporal:InvalidMethod');
            end
            testCase.verifyError(@() interptemporal(dates, mesh, days(1), 'mean', ...
                TimeRange = limits), 'ULMO:interpTemporal:InvalidMethod');
        end

        function testMidmonthProductMeans(testCase)
            % Both readers average the entire month even with a point interpolation method.
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', folder.Folder));
            fixtures = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fixtures));
            sshFolder = fullfile(folder.Folder, 'SSH');
            stericFolder = fullfile(folder.Folder, 'STERIC', 'EN4c14');
            mkdir(sshFolder);
            mkdir(stericFolder);
            dates = datetime(2020, 1, [1; 16; 31]);
            lon = [0; 180];
            lat = [-90; 0; 90];
            sshs = repmat(reshape([0, 3, 15], 1, 1, []), 2, 3);
            stericSl = permute(sshs, [2, 1, 3]);
            writeSSHGridFixture(fullfile(sshFolder, 'MEaSUREs.nc'), dates, lon, lat, sshs);
            save(fullfile(stericFolder, 'EN4c14-StericSeaLevel.mat'), 'stericSl', 'dates', 'lon', 'lat');
            % An old nearest-midpoint cache would return 3 instead of the monthly mean.
            sshs = sshs(:, :, 2);
            dates = datetime(2020, 1, 16, 12, 0, 0);
            save(fullfile(sshFolder, 'MEaSUREs-Tmidmonth-nearest.mat'), 'sshs', 'dates', 'lon', 'lat');

            [ssh, ~, sshDate] = ulmo.ssh.ssh2lonlatt('MEaSUREs', TimeStep = 'midmonth', Interpolation = 'nearest', BeQuiet = true);
            [steric, ~, stericDate] = ulmo.steric.steric2lonlatt('EN4c14', TimeStep = 'midmonth', Component = 'total', BeQuiet = true);
            testCase.verifyEqual(sshDate, dates);
            testCase.verifyEqual(stericDate, dates);
            testCase.verifyEqual(ssh, 6 * ones(3, 2));
            testCase.verifyEqual(steric, ssh);
        end

        function testFillGraceEpochs(testCase)
            refs = [datetime(2017, 6, 3), datetime(2017, 6, 28, 18, 0, 0); ...
                datetime(2018, 6, 5, 6, 0, 0), datetime(2018, 6, 29)];
            [filled, synthetic] = fillgraceepochs(refs, [datetime(2017, 6, 1), datetime(2018, 7, 1)]);
            gap = filled(synthetic, :);

            testCase.verifyEqual(gap(1, 1), refs(1, 2));
            testCase.verifyEqual(gap(end, 2), refs(2, 1));
            testCase.verifyEqual(gap(1:end - 1, 2), gap(2:end, 1));
            testCase.verifyEqual(filled(~synthetic, :), refs);
        end

        function testFillGraceEpochsSubset(testCase)
            refs = [datetime(2017, 6, 3), datetime(2017, 6, 28, 18, 0, 0); ...
                datetime(2018, 6, 5, 6, 0, 0), datetime(2018, 6, 29)];
            [filled, ~] = fillgraceepochs(refs, [datetime(2017, 6, 1), datetime(2018, 7, 1)]);
            [subset, ~] = fillgraceepochs(refs, datetime(2017, [9 11], 16));
            labels = mean(filled, 2);
            keep = labels >= datetime(2017, 9, 16) & labels <= datetime(2017, 11, 16);

            testCase.verifyEqual(subset, filled(keep, :));
        end

        function testMustBeTimeStep(testCase)
            testCase.verifyWarningFree(@() mustBeTimeStep([]));
            testCase.verifyWarningFree(@() mustBeTimeStep('midmonth'));
            testCase.verifyWarningFree(@() mustBeTimeStep('GRACE'));
            testCase.verifyWarningFree(@() mustBeTimeStep(days(10)));

            testCase.verifyError(@() mustBeTimeStep('invalid'), 'ULMO:notValidTimeStep');
            testCase.verifyError(@() mustBeTimeStep(-days(5)), 'ULMO:notValidTimeStep');
            testCase.verifyError(@() mustBeTimeStep([days(1), days(2)]), 'ULMO:notValidTimeStep');
        end

    end

end

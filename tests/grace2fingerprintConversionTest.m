%% GRACE2FINGERPRINTCONVERSIONTEST - Checks quantity conversion of cached GRACE fingerprints.
%
% Created by
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

classdef grace2fingerprintConversionTest < matlab.unittest.TestCase
    properties (TestParameter)
        target = {"POT", "GRAV"}
        outputFormat = {"traditional", "timefirst"}
        selected = {2, 2:3}
    end

    properties
        Args
        Dates
        LoadShcs
        LoadStdShcs
    end

    methods (TestClassSetup)
        function configure(testCase)
            import matlab.unittest.fixtures.EnvironmentVariableFixture
            import matlab.unittest.fixtures.PathFixture
            import matlab.unittest.fixtures.TemporaryFolderFixture

            repo = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(PathFixture(repo));
            testCase.applyFixture(PathFixture(fullfile(repo, 'aux')));
            testCase.applyFixture(PathFixture(fullfile(repo, 'toolbox')));
            testCase.assertEqual(which('convertgravity'), fullfile(repo, 'aux', 'convertgravity.m'));
            testCase.assertEqual(which('grace2fingerprint'), fullfile(repo, 'grace2fingerprint.m'));

            temp = testCase.applyFixture(TemporaryFolderFixture);
            testCase.applyFixture(EnvironmentVariableFixture('IFILES', temp.Folder));
            constants = fullfile(temp.Folder, 'EARTHMODELS', 'CONSTANTS');
            mkdir(constants);
            Earth = struct('GM_EGM96', 3.986004415e14, 'a_EGM96', 6378136.3);
            save(fullfile(constants, 'Earth.mat'), 'Earth');
            mkdir(fullfile(temp.Folder, 'LOVENUMS'));
            loadinggravitationalpotential = [0; 0.021; -0.3; -0.2];
            save(fullfile(temp.Folder, 'LOVENUMS', 'lovenumbers-ISSM.mat'), 'loadinggravitationalpotential');

            ocean = ulmo.GeoRegion('alloceans');
            testCase.Args = {{'CSR', 'RL06', 60}, 3, ocean, "GIA", 'synthetic', ...
                "TimeFormat", 'datetime', "BeQuiet", true};
            folder = fullfile(temp.Folder, 'FINGERPRINT');
            mkdir(folder);
            path = fullfile(folder, "CSR0660-synthetic-Ls3-" + ocean.Id + ".mat");
            dates = datetime(2003, [1; 2; 3], 15);
            rslLoadPlmt = reshape(-29:30, 10, 2, 3);
            rslLoadStdPlmt = reshape(1:60, 10, 2, 3) / 100;
            creationTime = datetime('now', 'TimeZone', 'UTC');
            save(path, 'rslLoadPlmt', 'rslLoadStdPlmt', 'dates', 'creationTime');
            testCase.Dates = dates;
            testCase.LoadShcs = rslLoadPlmt;
            testCase.LoadStdShcs = rslLoadStdPlmt;
        end
    end

    methods (Test)
        function defaultLoad(testCase)
            % The default time-first output retains the cached values and dates.
            [values, sigma, dates] = grace2fingerprint(testCase.Args{:});
            testCase.verifyEqual(dates, testCase.Dates);
            testCase.verifyEqual(values(:, :, 3:4), permute(testCase.LoadShcs, [3, 1, 2]));
            testCase.verifyEqual(sigma(:, :, 3:4), permute(testCase.LoadStdShcs, [3, 1, 2]));
        end

        function selectedEpochs(testCase, target, outputFormat, selected)
            % Compare the truncated series with independent single-epoch conversions.
            timeRange = testCase.Dates(selected([1, end]));
            [values, sigma, dates] = grace2fingerprint(testCase.Args{:}, Unit = target, ...
                OutputFormat = outputFormat, TimeRange = timeRange, Truncation = 2);
            testCase.verifyEqual(dates, testCase.Dates(selected));
            if outputFormat == "timefirst"
                values = permute(values, [2, 3, 1]);
                sigma = permute(sigma, [2, 3, 1]);
            end
            labels = [0 0; 1 0; 1 1; 2 0; 2 1; 2 2];
            for iEpoch = 1:numel(selected)
                loadField = [labels, testCase.LoadShcs(1:6, :, selected(iEpoch))];
                loadStd = [labels, testCase.LoadStdShcs(1:6, :, selected(iEpoch))];
                expected = convertgravity(loadField, "SD", target);
                expectedStd = convertgravity(loadStd, "SD", target);
                testCase.verifyEqual(values(:, 1:2, iEpoch), labels);
                testCase.verifyEqual(sigma(:, 1:2, iEpoch), labels);
                testCase.verifyEqual(values(:, 3:4, iEpoch), expected(:, 3:4), RelTol = 1e-14);
                testCase.verifyEqual(sigma(:, 3:4, iEpoch), expectedStd(:, 3:4), RelTol = 1e-14);
            end
        end

        function emptyTimeRange(testCase)
            % A time range outside the cache has no degree vector to read.
            [values, sigma, dates] = grace2fingerprint(testCase.Args{:}, Unit = "POT", ...
                TimeRange = testCase.Dates(1:2) - calyears(1));
            testCase.verifyEmpty(dates);
            testCase.verifySize(values, [0, 10, 4]);
            testCase.verifySize(sigma, [0, 10, 4]);
        end
    end
end

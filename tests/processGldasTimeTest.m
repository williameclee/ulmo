%% PROCESSGLDASTIMETEST - Checks GLDAS time processing on the full record.

classdef processGldasTimeTest < matlab.unittest.TestCase

    properties (Constant)
        Times = datetime(2004, [1; 2; 3], [16; 15; 16], 12, 0, 0)
        Bounds = [datetime(2004, (1:3).', 1), datetime(2004, (2:4).', 1)]
        Grids = cat(3, [0, NaN; 1, 2], [30, NaN; 61, 2], [60, NaN; 121, 2])
    end

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root, IncludingSubfolders = true));
            folder = fullfile(root, 'toolbox', '+ulmo', '+hydrology', 'private');
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(folder));
        end

    end

    methods (Test)

        function preservesNativeMonthsAndGaps(testCase)
            months = [1, 3];
            inTimes = testCase.Times(months);
            inGldas = testCase.Grids(:, :, months);
            for step = {[], 'MIDMONTH'}
                [gldas, times] = processGldasTime(inGldas, inTimes, testCase.Bounds(months, :), ...
                    TimeStep = step{1}, Interpolation = "mean");
                testCase.verifyEqual(times, inTimes);
                testCase.verifyEqual(gldas, inGldas);
            end
        end

        function interpolatesFromFirstMidpoint(testCase)
            % A 31-day step puts the second output one day after the February midpoint.
            expected = cat(3, testCase.Grids(:, :, 1), [31, NaN; 63, 2]);
            for step = {31, hours(744)}
                [gldas, times] = processGldasTime(testCase.Grids, testCase.Times, ...
                    testCase.Bounds, TimeStep = step{1});
                testCase.verifyEqual(times, testCase.Times(1) + days([0; 31]));
                testCase.verifyEqual(gldas, expected, AbsTol = 1e-12);
            end
        end

        function weightsAllCentredWindows(testCase)
            % The second window includes two days of March even though the March midpoint lies outside it.
            data = testCase.Grids;
            expected = cat(3, data(:, :, 1), (29 * data(:, :, 2) + 2 * data(:, :, 3)) / 31);
            for step = {31, days(31)}
                [gldas, times] = processGldasTime(data, testCase.Times, testCase.Bounds, ...
                    TimeStep = step{1}, Interpolation = "mean");
                testCase.verifyEqual(times, testCase.Times(1) + days([0; 31]));
                testCase.verifyEqual(gldas, expected, AbsTol = 1e-12);
            end
        end

        function defaultsToGraceIncludingSyntheticWindows(testCase)
            testCase.writeGraceFiles();
            % Extend the input beyond the mission and give each month a different value.
            bounds = [datetime(2003, 12, 1), datetime(2004, 1, 1); testCase.Bounds; ...
                datetime(2004, 4, 1), datetime(2004, 5, 1)];
            data = reshape([0, 10, 20, 30, 40], 1, 1, []);
            [gldas, times] = processGldasTime(data, mean(bounds, 2), bounds);
            expected = [datetime(2004, 1, 2), datetime(2004, 1, 30); ...
                datetime(2004, 1, 30), datetime(2004, 3, 3); ...
                datetime(2004, 3, 3), datetime(2004, 4, 1)];
            testCase.verifyEqual(times, mean(expected, 2));
            testCase.verifyEqual(gldas(:), [10; (2 * 10 + 29 * 20 + 2 * 30) / 33; 30], AbsTol = 1e-12);
        end

        function rejectsIncompleteFixedWindow(testCase)
            % The first centred window starts before the first available month.
            testCase.verifyError(@() processGldasTime(testCase.Grids, testCase.Times, ...
                testCase.Bounds, TimeStep = 32, Interpolation = "mean"), 'ULMO:averageGldas:Coverage');
        end

        function rejectsInvalidTimeSteps(testCase)
            for step = {0, -days(1), 'unknown'}
                testCase.verifyError(@() processGldasTime(testCase.Grids, testCase.Times, ...
                    testCase.Bounds, TimeStep = step{1}), 'ULMO:notValidTimeStep');
            end
        end

    end

    methods (Access = private)

        function writeGraceFiles(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'ORIGINALGRACEDATA', fixture.Folder));
            folder = fullfile(fixture.Folder, 'RL06', 'CSR');
            mkdir(folder);
            writelines("GRCOF2 0 0 0 0 0 0 20040102.0000 20040130.0000 0", ...
                fullfile(folder, 'GSM-2_jan_BA01_0600'));
            writelines("GRCOF2 0 0 0 0 0 0 20040303.0000 20040401.0000 0", ...
                fullfile(folder, 'GSM-2_mar_BA01_0600'));
        end

    end

end

%% PROCESSGLDASTIMETEST - Checks full GLDAS time series and averaging windows.

classdef processGldasTimeTest < matlab.unittest.TestCase

    properties (Constant)
        Times = datetime(2004, [1; 2; 3], [16; 15; 16], 12, 0, 0)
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
            inTimes = testCase.Times([1, 3]);
            inGldas = testCase.Grids(:, :, [1, 3]);
            for step = {[], 'MIDMONTH'}
                [times, timeBounds, gldas] = processGldasTime(inTimes, inGldas, ...
                    TimeStep = step{1}, Interpolation = "mean");
                testCase.verifyEqual(times, inTimes);
                testCase.verifyEmpty(timeBounds);
                testCase.verifyEqual(gldas, inGldas);
            end
        end

        function interpolatesFromFirstMidpoint(testCase)
            % A 31-day step puts the second output one day after the February midpoint.
            expected = cat(3, testCase.Grids(:, :, 1), [31, NaN; 63, 2]);
            for step = {31, hours(744)}
                [times, timeBounds, gldas] = processGldasTime(testCase.Times, testCase.Grids, ...
                    TimeStep = step{1});
                testCase.verifyEqual(times, testCase.Times(1) + days([0; 31]));
                testCase.verifyEmpty(timeBounds);
                testCase.verifyEqual(gldas, expected, AbsTol = 1e-12);
            end
        end

        function returnsAllCentredWindows(testCase)
            [times, timeBounds, gldas] = processGldasTime(testCase.Times, testCase.Grids, ...
                TimeStep = days(31), Interpolation = "mean");
            expected = testCase.Times(1) + days([0; 31]);
            testCase.verifyEqual(times, expected);
            testCase.verifyEqual(timeBounds, [expected - days(15.5), expected + days(15.5)]);
            testCase.verifyEmpty(gldas);
        end

        function defaultsToGraceWithoutExtendingTheRecord(testCase)
            testCase.writeGraceFiles();
            inTimes = [datetime(2003, 12, 16); testCase.Times; datetime(2004, 4, 16)];
            [times, timeBounds, gldas] = processGldasTime(inTimes, ones(2, 2, 5));
            expected = [datetime(2004, 1, 2), datetime(2004, 1, 30); ...
                datetime(2004, 1, 30), datetime(2004, 3, 3); ...
                datetime(2004, 3, 3), datetime(2004, 4, 1)];
            testCase.verifyEqual(timeBounds, expected);
            testCase.verifyEqual(times, mean(expected, 2));
            testCase.verifyEmpty(gldas);
        end

        function rejectsInvalidTimeSteps(testCase)
            for step = {0, -days(1), 'unknown'}
                testCase.verifyError(@() processGldasTime(testCase.Times, testCase.Grids, ...
                    TimeStep = step{1}), 'ULMO:notValidTimeStep');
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

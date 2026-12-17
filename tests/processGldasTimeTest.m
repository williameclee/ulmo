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
                [gldas, times, hasFullCoverage] = processGldasTime(inGldas, inTimes, testCase.Bounds(months, :), ...
                    TimeStep = step{1}, Interpolation = "mean");
                testCase.verifyTrue(hasFullCoverage);
                testCase.verifyEqual(times, inTimes);
                testCase.verifyEqual(gldas, inGldas);
            end
        end

        function interpolatesFromFirstMidpoint(testCase)
            % A 31-day step puts the second output one day after the February midpoint.
            expected = cat(3, testCase.Grids(:, :, 1), [31, NaN; 63, 2]);
            for step = {31, hours(744)}
                [gldas, times, hasFullCoverage] = processGldasTime(testCase.Grids, testCase.Times, ...
                    testCase.Bounds, TimeStep = step{1});
                testCase.verifyTrue(hasFullCoverage);
                testCase.verifyEqual(times, testCase.Times(1) + days([0; 31]));
                testCase.verifyEqual(gldas, expected, AbsTol = 1e-12);
            end
        end

        function weightsAllCentredWindows(testCase)
            % The second window includes two days of March even though the March midpoint lies outside it.
            data = testCase.Grids;
            expected = cat(3, data(:, :, 1), (29 * data(:, :, 2) + 2 * data(:, :, 3)) / 31);
            for step = {31, days(31)}
                [gldas, times, hasFullCoverage] = processGldasTime(data, testCase.Times, testCase.Bounds, ...
                    TimeStep = step{1}, Interpolation = "mean");
                testCase.verifyTrue(hasFullCoverage);
                testCase.verifyEqual(times, testCase.Times(1) + days([0; 31]));
                testCase.verifyEqual(gldas, expected, AbsTol = 1e-12);
            end
        end

        function defaultsToGraceIncludingSyntheticWindows(testCase)
            testCase.writeGraceFiles([datetime(2004, 1, 2), datetime(2004, 1, 30); ...
                datetime(2004, 3, 3), datetime(2004, 4, 1)]);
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

        function weightsUnequalOverlaps(testCase)
            window = [datetime(2004, 1, 16), datetime(2004, 2, 16)];
            testCase.writeGraceFiles(window);
            [gldas, times] = processGldasTime(testCase.Grids, testCase.Times, testCase.Bounds);
            expected = (16 * testCase.Grids(:, :, 1) + 15 * testCase.Grids(:, :, 2)) / 31;
            testCase.verifyEqual(gldas, expected, AbsTol = 1e-12);
            testCase.verifyEqual(times, mean(window, 2));
        end

        function countsFractionalDays(testCase)
            testCase.writeGraceFiles([datetime(2004, 1, 31, 18, 0, 0), datetime(2004, 2, 1, 12, 0, 0)]);
            gldas = processGldasTime(testCase.Grids, testCase.Times, testCase.Bounds);
            expected = (6 * testCase.Grids(:, :, 1) + 12 * testCase.Grids(:, :, 2)) / 18;
            testCase.verifyEqual(gldas, expected, AbsTol = 1e-12);
        end

        function preservesMissingCellsOnlyInContributingMonths(testCase)
            data = cat(3, [10, NaN], [NaN, 20], [30, 40]);
            windows = [testCase.Bounds(1:2, :); datetime(2004, 2, 1), datetime(2004, 4, 1)];
            testCase.writeGraceFiles(windows);
            [gldas, times] = processGldasTime(data, testCase.Times, testCase.Bounds);
            expected = cat(3, [10, NaN], [NaN, 20], [NaN, (29 * 20 + 31 * 40) / 60]);
            testCase.verifyEqual(gldas, expected, AbsTol = 1e-12);
            testCase.verifyEqual(times, mean(windows, 2));
        end

        function allowsGapOutsideRequestedWindows(testCase)
            testCase.writeGraceFiles(testCase.Bounds(1, :));
            months = [1, 3];
            [gldas, times, hasFullCoverage] = processGldasTime(testCase.Grids(:, :, months), ...
                testCase.Times(months), testCase.Bounds(months, :));
            testCase.verifyEqual(gldas, testCase.Grids(:, :, 1));
            testCase.verifyTrue(hasFullCoverage);
            testCase.verifyEqual(times, testCase.Times(1));
        end

        function keepsMidpointForPartiallyCoveredGraceWindow(testCase)
            window = [datetime(2004, 1, 16), datetime(2004, 3, 16)];
            testCase.writeGraceFiles(window);
            months = [1, 3];
            [gldas, times] = processGldasTime(testCase.Grids(:, :, months), ...
                testCase.Times(months), testCase.Bounds(months, :));
            testCase.verifyEqual(times, mean(window, 2));
            testCase.verifyEqual(gldas, nan(2, 2));
        end

        function preservesCoveredMonthsAroundMissingGraceWindow(testCase)
            % The synthetic February window has no GLDAS observations.
            months = [1, 3];
            testCase.writeGraceFiles(testCase.Bounds(months, :));
            [gldas, times, hasFullCoverage] = processGldasTime(testCase.Grids(:, :, months), ...
                testCase.Times(months), testCase.Bounds(months, :));
            testCase.verifyFalse(hasFullCoverage);
            testCase.verifyEqual(times, testCase.Times);
            expected = testCase.Grids;
            expected(:, :, 2) = NaN;
            testCase.verifyEqual(gldas, expected);
        end

        function rejectsDuplicateContributingMonth(testCase)
            testCase.writeGraceFiles(testCase.Bounds(2, :));
            months = [1, 2, 2, 3];
            testCase.verifyError(@() processGldasTime(testCase.Grids(:, :, months), ...
                testCase.Times(months), testCase.Bounds(months, :)), 'ULMO:averageGldas:DuplicateMonth');
        end

        function rejectsNonpositiveWindows(testCase)
            first = datetime(2004, 1, 2);
            for last = [first, first - days(1)]
                testCase.writeGraceFiles([first, last]);
                testCase.verifyError(@() processGldasTime(testCase.Grids, testCase.Times, ...
                    testCase.Bounds), 'ULMO:averageGldas:InvalidWindows');
            end
        end

        function returnsNaNOnlyForIncompleteFixedWindow(testCase)
            % The first window starts before January. The second is fully covered.
            [gldas, times, hasFullCoverage] = processGldasTime(testCase.Grids, testCase.Times, ...
                testCase.Bounds, TimeStep = 32, Interpolation = "mean");
            testCase.verifyFalse(hasFullCoverage);
            testCase.verifyEqual(times, testCase.Times(1) + days([0; 32]));
            testCase.verifyEqual(gldas(:, :, 1), nan(2, 2));
            expected = (28.5 * testCase.Grids(:, :, 2) + 3.5 * testCase.Grids(:, :, 3)) / 32;
            testCase.verifyEqual(gldas(:, :, 2), expected, AbsTol = 1e-12);
        end

        function rejectsInvalidTimeSteps(testCase)
            for step = {0, -days(1), 'unknown'}
                testCase.verifyError(@() processGldasTime(testCase.Grids, testCase.Times, ...
                    testCase.Bounds, TimeStep = step{1}), 'ULMO:notValidTimeStep');
            end
        end

    end

    methods (Access = private)

        function writeGraceFiles(testCase, windows)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'ORIGINALGRACEDATA', fixture.Folder));
            folder = fullfile(fixture.Folder, 'RL06', 'CSR');
            mkdir(folder);
            for iWindow = 1:size(windows, 1)
                bounds = string(windows(iWindow, :), 'yyyyMMdd.HHmm');
                name = "GSM-2_" + iWindow + "_BA01_0600";
                writelines("GRCOF2 0 0 0 0 0 0 " + join(bounds) + " 0", fullfile(folder, name));
            end
        end

    end

end

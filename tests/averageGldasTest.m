%% AVERAGEGLDASTEST - Checks monthly overlaps independently of the output schedule.

classdef averageGldasTest < matlab.unittest.TestCase

    properties (Constant)
        Bounds = [datetime(2004, (1:3).', 1), datetime(2004, (2:4).', 1)]
        Grids = reshape([10, 41, 101], 1, 1, [])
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

        function weightsUnequalOverlapsAndLeapFebruary(testCase)
            windows = [datetime(2004, 1, 16), datetime(2004, 2, 16); ...
                datetime(2004, 2, 1), datetime(2004, 4, 1)];
            [gldas, times] = averageGldas(testCase.Grids, testCase.Bounds, windows);
            expected = [(16 * 10 + 15 * 41) / 31; (29 * 41 + 31 * 101) / 60];
            testCase.verifyEqual(gldas(:), expected, AbsTol = 1e-12);
            testCase.verifyEqual(times, mean(windows, 2));
        end

        function countsFractionalDays(testCase)
            window = [datetime(2004, 1, 31, 18, 0, 0), datetime(2004, 2, 1, 12, 0, 0)];
            gldas = averageGldas(testCase.Grids, testCase.Bounds, window);
            testCase.verifyEqual(gldas, (6 * 10 + 12 * 41) / 18, AbsTol = 1e-12);
        end

        function preservesMissingCellsOnlyInContributingMonths(testCase)
            data = cat(3, [10, NaN], [NaN, 20], [30, 40]);
            windows = [testCase.Bounds(1, :); testCase.Bounds(2, :); ...
                datetime(2004, 2, 1), datetime(2004, 4, 1)];
            gldas = averageGldas(data, testCase.Bounds, windows);
            expected = cat(3, [10, NaN], [NaN, 20], [NaN, (29 * 20 + 31 * 40) / 60]);
            testCase.verifyEqual(gldas, expected, AbsTol = 1e-12);
        end

        function allowsGapOutsideRequestedWindows(testCase)
            months = [1, 3];
            bounds = testCase.Bounds(months, :);
            data = testCase.Grids(:, :, months);
            [gldas, times] = averageGldas(data, bounds, bounds);
            testCase.verifyEqual(gldas, data);
            testCase.verifyEqual(times, mean(bounds, 2));
        end

        function rejectsGapInsideWindow(testCase)
            window = [datetime(2004, 1, 16), datetime(2004, 3, 16)];
            testCase.verifyError(@() averageGldas(testCase.Grids(:, :, [1, 3]), ...
                testCase.Bounds([1, 3], :), window), 'ULMO:averageGldas:Coverage');
        end

        function rejectsDuplicateContributingMonth(testCase)
            months = [1, 2, 2, 3];
            testCase.verifyError(@() averageGldas(testCase.Grids(:, :, months), ...
                testCase.Bounds(months, :), testCase.Bounds(2, :)), 'ULMO:averageGldas:DuplicateMonth');
        end

        function rejectsInvalidWindows(testCase)
            first = testCase.Bounds(1, 1);
            for last = {first, first - days(1), NaT}
                testCase.verifyError(@() averageGldas(testCase.Grids, testCase.Bounds, ...
                    [first, last{1}]), 'ULMO:averageGldas:InvalidWindows');
            end
        end

    end

end

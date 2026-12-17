%% FORMATOUTPUTTEST - Checks temporal truncation of processed GLDAS grids.

classdef formatOutputTest < matlab.unittest.TestCase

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

        function includesBothNumericLimits(testCase)
            limits = datenum(testCase.Times(2:3)); %#ok<DATNM>
            [gldas, times] = formatOutput(testCase.Grids, testCase.Times, limits);
            testCase.verifyEqual(times, testCase.Times(2:3));
            testCase.verifyEqual(gldas, testCase.Grids(:, :, 2:3));
        end

        function reusesInterpolatedGridsForDifferentRanges(testCase)
            [gldas, times] = processGldasTime(testCase.Grids, testCase.Times, testCase.Bounds, TimeStep = 31);
            midpoint = testCase.Times(2) + days(1);
            [subset, subsetTimes] = formatOutput(gldas, times, [midpoint, midpoint]);
            testCase.verifyEqual(subsetTimes, midpoint);
            testCase.verifyEqual(subset, [31, NaN; 63, 2], AbsTol = 1e-12);

            [fullGrid, fullTimes] = formatOutput(gldas, times);
            testCase.verifyEqual(fullTimes, [testCase.Times(1); midpoint]);
            testCase.verifyEqual(fullGrid, cat(3, testCase.Grids(:, :, 1), subset));
        end

        function retainsFullMeanAtOneMidpoint(testCase)
            [gldas, times] = processGldasTime(testCase.Grids, testCase.Times, testCase.Bounds, ...
                TimeStep = 31, Interpolation = "mean");
            [subset, subsetTimes] = formatOutput(gldas, times, times([2, 2]));
            testCase.verifyEqual(subsetTimes, times(2));
            testCase.verifyEqual(subset, (29 * testCase.Grids(:, :, 2) + 2 * testCase.Grids(:, :, 3)) / 31, ...
                AbsTol = 1e-12);
        end

        function returnsEmptyOutputOutsideRecord(testCase)
            limits = datetime(2005, 1, [1, 2]);
            [gldas, times] = formatOutput(testCase.Grids, testCase.Times, limits);
            testCase.verifySize(times, [0, 1]);
            testCase.verifySize(gldas, [2, 2, 0]);
        end

        function rejectsReversedLimits(testCase)
            testCase.verifyError(@() formatOutput(testCase.Grids, testCase.Times, ...
                testCase.Times([2, 1])), 'ULMO:notValidTimeRange');
        end

    end

end

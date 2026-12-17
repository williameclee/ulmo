%% FORMATOUTPUTTEST - Checks GLDAS time limits, units and output layouts.

classdef formatOutputTest < matlab.unittest.TestCase

    properties (Constant)
        Lon = [-0.5; 0.5]
        Lat = [1.5, 2.5]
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

        function defaultsToMeshgridAndSurfaceLoad(testCase)
            [grid, sigma, times, lon, lat] = formatOutput(testCase.Grids, testCase.Times, ...
                testCase.Lon, testCase.Lat);
            testCase.verifyEqual(grid, permute(testCase.Grids, [2, 1, 3]));
            testCase.verifyEqual(sigma, []);
            testCase.verifyEqual(times, testCase.Times);
            testCase.verifyEqual(lon, testCase.Lon.');
            testCase.verifyEqual(lat, testCase.Lat.');
        end

        function convertsWaterHeightWithoutChangingProcessedGrids(testCase)
            [mm, sigma, ~, lon, lat] = formatOutput(testCase.Grids, testCase.Times, ...
                testCase.Lon, testCase.Lat, Unit = "mm", OutputFormat = MeshFormat.ndgrid);
            testCase.verifyEqual(mm, testCase.Grids);
            testCase.verifyEqual(sigma, []);
            testCase.verifyEqual(lon, testCase.Lon);
            testCase.verifyEqual(lat, testCase.Lat);

            metres = formatOutput(testCase.Grids, testCase.Times, testCase.Lon, testCase.Lat, ...
                testCase.Times([2, 2]), Unit = "m");
            testCase.verifyEqual(metres, [0.030, 0.061; NaN, 0.002]);
        end

        function includesBothNumericLimits(testCase)
            limits = datenum(testCase.Times(2:3)); %#ok<DATNM>
            [gldas, ~, times] = formatOutput(testCase.Grids, testCase.Times, testCase.Lon, testCase.Lat, limits);
            testCase.verifyEqual(times, testCase.Times(2:3));
            testCase.verifyEqual(gldas, permute(testCase.Grids(:, :, 2:3), [2, 1, 3]));
        end

        function reusesInterpolatedGridsForDifferentRanges(testCase)
            [gldas, times] = processGldasTime(testCase.Grids, testCase.Times, testCase.Bounds, TimeStep = 31);
            midpoint = testCase.Times(2) + days(1);
            [subset, ~, subsetTimes] = formatOutput(gldas, times, testCase.Lon, testCase.Lat, ...
                [midpoint, midpoint], OutputFormat = "ndgrid");
            testCase.verifyEqual(subsetTimes, midpoint);
            testCase.verifyEqual(subset, [31, NaN; 63, 2], AbsTol = 1e-12);

            [fullGrid, ~, fullTimes] = formatOutput(gldas, times, testCase.Lon, testCase.Lat, ...
                OutputFormat = "ndgrid");
            testCase.verifyEqual(fullTimes, [testCase.Times(1); midpoint]);
            testCase.verifyEqual(fullGrid, cat(3, testCase.Grids(:, :, 1), subset));
        end

        function retainsFullMeanAtOneMidpoint(testCase)
            [gldas, times] = processGldasTime(testCase.Grids, testCase.Times, testCase.Bounds, ...
                TimeStep = 31, Interpolation = "mean");
            [subset, ~, subsetTimes] = formatOutput(gldas, times, testCase.Lon, testCase.Lat, ...
                times([2, 2]), OutputFormat = "ndgrid");
            testCase.verifyEqual(subsetTimes, times(2));
            testCase.verifyEqual(subset, (29 * testCase.Grids(:, :, 2) + 2 * testCase.Grids(:, :, 3)) / 31, ...
                AbsTol = 1e-12);
        end

        function returnsEmptyOutputOutsideRecord(testCase)
            limits = datetime(2005, 1, [1, 2]);
            [gldas, ~, times] = formatOutput(testCase.Grids, testCase.Times, testCase.Lon, testCase.Lat, limits);
            testCase.verifySize(times, [0, 1]);
            testCase.verifySize(gldas, [2, 2, 0]);
        end

        function rejectsReversedLimits(testCase)
            testCase.verifyError(@() formatOutput(testCase.Grids, testCase.Times, ...
                testCase.Lon, testCase.Lat, testCase.Times([2, 1])), 'ULMO:notValidTimeRange');
        end

    end

end

%% SELECTGLDASDATESTEST - Checks GLDAS date selection, interpolation and averaging windows.

classdef selectGldasDatesTest < matlab.unittest.TestCase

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
            times = testCase.Times([1, 3]);
            data = testCase.Grids(:, :, [1, 3]);
            for step = {[], 'MIDMONTH'}
                [dates, epochs, grids] = selectGldasDates(times, data, [], ...
                    TimeStep = step{1}, Interpolation = "mean");
                testCase.verifyEqual(dates, times);
                testCase.verifyEmpty(epochs);
                testCase.verifyEqual(grids, data);
            end
        end

        function includesBothNativeLimits(testCase)
            limits = datenum(testCase.Times(2:3)); %#ok<DATNM>
            [dates, ~, grids] = selectGldasDates(testCase.Times, testCase.Grids, limits, TimeStep = []);
            testCase.verifyEqual(dates, testCase.Times(2:3));
            testCase.verifyEqual(grids, testCase.Grids(:, :, 2:3));
        end

        function interpolatesFromFirstMidpointBeforeApplyingLimits(testCase)
            % A 31-day step puts the second output one day after the February midpoint.
            date = testCase.Times(2) + days(1);
            for step = {31, hours(744)}
                [dates, epochs, grids] = selectGldasDates(testCase.Times, testCase.Grids, ...
                    [date, date], TimeStep = step{1});
                testCase.verifyEqual(dates, date);
                testCase.verifyEmpty(epochs);
                testCase.verifyEqual(grids, [31, NaN; 63, 2], AbsTol = 1e-12);
            end
        end

        function returnsOneGridPerFixedDate(testCase)
            [dates, ~, grids] = selectGldasDates(testCase.Times, testCase.Grids, [], TimeStep = 31);
            testCase.verifyEqual(dates, testCase.Times(1) + days([0; 31]));
            testCase.verifySize(grids, [2, 2, 2]);
            testCase.verifyEqual(grids(:, :, 1), testCase.Grids(:, :, 1));
        end

        function returnsEmptySelectionOutsideRecord(testCase)
            limits = datetime(2005, 1, [1, 2]);
            for step = {"midmonth", days(31)}
                [dates, ~, grids] = selectGldasDates(testCase.Times, testCase.Grids, limits, TimeStep = step{1});
                testCase.verifySize(dates, [0, 1]);
                testCase.verifySize(grids, [2, 2, 0]);
            end
        end

        function keepsWholeFixedWindowAtSingleMidpoint(testCase)
            date = testCase.Times(1) + days(31);
            limits = datenum([date, date]); %#ok<DATNM>
            [dates, epochs, grids] = selectGldasDates(testCase.Times, testCase.Grids, ...
                limits, TimeStep = days(31), Interpolation = "mean");
            testCase.verifyEqual(dates, date);
            testCase.verifyEqual(epochs, [date - days(15.5), date + days(15.5)]);
            testCase.verifyEmpty(grids);
        end

        function defaultsToGraceWithoutExtendingTheRecord(testCase)
            testCase.writeGraceFiles();
            times = [datetime(2003, 12, 16); testCase.Times; datetime(2004, 4, 16)];
            [dates, epochs, grids] = selectGldasDates(times, ones(2, 2, 5));
            expected = [datetime(2004, 1, 2), datetime(2004, 1, 30); ...
                datetime(2004, 1, 30), datetime(2004, 3, 3); ...
                datetime(2004, 3, 3), datetime(2004, 4, 1)];
            testCase.verifyEqual(epochs, expected);
            testCase.verifyEqual(dates, mean(expected, 2));
            testCase.verifyEmpty(grids);
        end

        function selectsEntireSyntheticGraceWindow(testCase)
            testCase.writeGraceFiles();
            gap = [datetime(2004, 1, 30), datetime(2004, 3, 3)];
            date = mean(gap);
            [dates, epochs] = selectGldasDates(testCase.Times, testCase.Grids, ...
                [date, date], TimeStep = "GRACE");
            testCase.verifyEqual(dates, date);
            testCase.verifyEqual(epochs, gap);
        end

        function rejectsInvalidTimeStepsAndLimits(testCase)
            for step = {0, -days(1), 'unknown'}
                testCase.verifyError(@() selectGldasDates(testCase.Times, testCase.Grids, ...
                    [], TimeStep = step{1}), 'ULMO:notValidTimeStep');
            end
            testCase.verifyError(@() selectGldasDates(testCase.Times, testCase.Grids, ...
                testCase.Times([2, 1])), 'ULMO:notValidTimeRange');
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

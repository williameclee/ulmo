%% SELECTTIMERANGETEST - Checks inclusive selection of timestamps and epoch bounds.
classdef selectTimeRangeTest < matlab.unittest.TestCase

    methods (TestClassSetup)
        function addPaths(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'aux', 'validation')));
        end
    end

    methods (Test)
        function treatsBothVectorOrientationsAsTimestamps(testCase)
            % A two-element row and column give the same two timestamps.
            time = datetime(2020, 1, [1, 3]);
            for input = {time, time.'}
                [selected, idxs] = ulmo.time.selectTimeRange(input{1}, time);
                testCase.verifyEqual(selected, time.');
                testCase.verifyEqual(idxs, [1; 2]);
                [selected, idxs] = ulmo.time.selectTimeRange(input{1}, [datenum(time(2)), Inf]); %#ok<DATNM>
                testCase.verifyEqual(selected, time(2));
                testCase.verifyEqual(idxs, 2);
            end
        end

        function selectsIntersectingRowsInSourceOrder(testCase)
            % Include containment, partial overlaps and contact at either limit.
            bounds = datetime(2020, 1, [6, 7; 2, 6; 1, 2; 5, 6; 2, 3; 4, 6; 2, 4; 3, 5]);
            [selected, idxs] = ulmo.time.selectTimeRange(bounds, datetime(2020, 1, [3, 5]));
            expected = [2; 4; 5; 6; 7; 8];
            testCase.verifyEqual(idxs, expected);
            testCase.verifyEqual(selected, bounds(expected, :));
        end

        function preservesEpochColumns(testCase)
            % Empty limits select all rows. A range in a gap selects none.
            bounds = datetime(2020, 1, [1, 2; 5, 6]);
            [selected, idxs] = ulmo.time.selectTimeRange(bounds, []);
            testCase.verifyEqual(selected, bounds);
            testCase.verifyEqual(idxs, [1; 2]);
            [selected, idxs] = ulmo.time.selectTimeRange(bounds, datetime(2020, 1, [3, 4]));
            testCase.verifySize(selected, [0, 2]);
            testCase.verifyEmpty(idxs);
        end

        function rejectsExtraColumns(testCase)
            % A non-vector matrix must contain exactly two columns.
            testCase.verifyError(@() ulmo.time.selectTimeRange(NaT(2, 3), []), ...
                'ULMO:selectTimeRange:InvalidTime');
        end
    end
end

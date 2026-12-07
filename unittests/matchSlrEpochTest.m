%% matchSlrEpochTest - Checks SLR row selection within a GRACE epoch.
classdef matchSlrEpochTest < matlab.unittest.TestCase
    methods (Test)
        function closestAvailableRow(testCase)
            % Preserve source indices when the closest row lacks one coefficient.
            midpoint = datetime(2020, 1, 16);
            bounds = midpoint + days([-15, 15]);
            dates = midpoint + days([5; 0; -2]);
            testCase.verifyEqual(matchSlrEpoch(bounds, midpoint, dates, true(3, 1)), 2);
            testCase.verifyEqual(matchSlrEpoch(bounds, midpoint, dates, [true; false; true]), 3);
        end

        function strictEpochBounds(testCase)
            % Exclude both endpoints and accept a sole interior row eight days away.
            midpoint = datetime(2020, 1, 16);
            bounds = midpoint + days([-15, 15]);
            dates = midpoint + days([-16; -15; 8; 15; 16]);
            testCase.verifyEqual(matchSlrEpoch(bounds, midpoint, dates, true(5, 1)), 3);
            testCase.verifyEmpty(matchSlrEpoch(bounds, midpoint, dates, [true; true; false; true; true]));
        end
    end
end

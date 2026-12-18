%% AVERAGETEMPORALTEST - Checks time coordinates and epoch bounds for gridded data.
%
% Created by
%   2026/12/18, En-Chi Lee (williameclee@gmail.com)

classdef averageTemporalTest < matlab.unittest.TestCase

    methods (Test)

        function distinguishesTwoSamplesFromOneEpoch(testCase)
            % Equal timestamps are valid samples but cannot bound an epoch.
            target = datetime(2020, 1, [1, 3]);
            pair = datetime(2020, 1, [2, 2]);
            grids = reshape([2, 6], 1, 1, 2);
            [values, time] = ulmo.time.averageTemporal(pair, grids, target);
            testCase.verifyEqual(values, 4);
            testCase.verifyEqual(time, pair(1));
            testCase.verifyEqual(ulmo.time.averageTemporal(pair.', grids, target), values);
            testCase.verifyError(@() ulmo.time.averageTemporal(pair, 2, target), ...
                'ULMO:Epochs:InvalidWindows');
        end

        function rejectsIncompatibleCoordinates(testCase)
            % A matrix with the right number of elements is not a sample vector.
            target = datetime(2020, 1, [1, 5]);
            grids = zeros(1, 1, 4);
            dates = datetime(2020, 1, 1:4);
            for coordinates = {dates(1:3), reshape(dates, 2, 2), reshape(dates, 1, 1, 4), ...
                    repmat(target, 3, 1), repmat(dates, 4, 1)}
                testCase.verifyError(@() ulmo.time.averageTemporal(coordinates{1}, grids, target), ...
                    'ULMO:Epochs:DimensionMismatch');
            end
            testCase.verifyError(@() ulmo.time.averageTemporal(target.', 1, target), ...
                'ULMO:Epochs:DimensionMismatch');
        end

        function rejectsExtraGridDimensions(testCase)
            % A fourth dimension would be folded into the time index.
            dates = datetime(2020, 1, [1, 2]);
            testCase.verifyError(@() ulmo.time.averageTemporal(dates, zeros(1, 1, 2, 2), dates), ...
                'ULMO:Epochs:DimensionMismatch');
        end

        function rejectsInvalidInputBounds(testCase)
            % Validate every row, including rows outside the target epoch.
            target = datetime(2020, 1, [1, 2]);
            grids = zeros(1, 1, 2);
            for bounds = {datetime(2020, 1, [4, 3]), [target(2), NaT]}
                testCase.verifyError(@() ulmo.time.averageTemporal([target; bounds{1}], grids, target), ...
                    'ULMO:Epochs:InvalidWindows');
            end
            serial = datenum(target); %#ok<DATNM>
            testCase.verifyError(@() ulmo.time.averageTemporal([serial; serial(2), Inf], grids, target), ...
                'ULMO:Epochs:InvalidWindows');
        end

        function rejectsInvalidTargetBounds(testCase)
            % A target must have exactly two finite bounds in increasing order.
            dates = datetime(2020, 1, [1, 2]);
            serial = datenum(dates); %#ok<DATNM>
            for target = {dates.', dates(1), [dates, dates(2)], flip(dates), dates([1, 1]), ...
                    [NaT, dates(2)], [serial(1), Inf], [NaN, serial(2)]}
                testCase.verifyError(@() ulmo.time.averageTemporal(dates(1), 1, target{1}), ...
                    'ULMO:Epochs:InvalidWindows');
            end
        end

        function acceptsEmptyTargetSchedule(testCase)
            % Epoch selection can return no rows.
            [values, time] = ulmo.time.averageTemporal(datetime(2020, 1, 1), single(3), NaT(0, 2));
            testCase.verifySize(values, [1, 1, 0]);
            testCase.verifyClass(values, 'single');
            testCase.verifySize(time, [0, 1]);
        end

    end

end

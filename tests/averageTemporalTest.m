%% AVERAGETEMPORALTEST - Checks gridded sample and epoch averaging.
%
% Created by
%   2026/12/18, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/23, En-Chi Lee (williameclee@gmail.com)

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
                'ULMO:mustBeTimeBounds:InvalidTimeBounds');
        end

        function averagesOneInputEpoch(testCase)
            % One grid covers the first target but only part of the second.
            bounds = datetime(2020, 1, [1, 3]);
            targets = datetime(2020, 1, [1, 2; 2, 4]);
            [values, time] = ulmo.time.averageTemporal(bounds, single([4, 8]), targets);
            testCase.verifyEqual(values, single(cat(3, [4, 8], [NaN, NaN])));
            testCase.verifyEqual(time, mean(targets, 2));
        end

        function preservesOneGridWithOneWeight(testCase)
            % A single overlap weight must still return a full spatial grid.
            bounds = datetime(2020, 1, [1, 3]);
            grid = [1, NaN; 3, 4];
            [values, time] = ulmo.time.averageTemporal(bounds, grid, bounds);
            testCase.verifyFalse(issparse(values));
            testCase.verifyEqual(values, grid);
            testCase.verifyEqual(time, datetime(2020, 1, 2));
        end

        function sharesSamplesAcrossHalfOpenTargets(testCase)
            % Both targets include the second sample. Each cell omits its own NaNs.
            start = datetime(2020, 1, 1);
            dates = start + hours([0, 3, 12, 18]);
            targets = start + hours([0, 12; 3, 18]);
            grids = single(cat(3, [2, NaN], [6, 4], [NaN, 8], [20, 30]));
            [values, time] = ulmo.time.averageTemporal(dates, grids, targets);
            testCase.verifyEqual(values, single(cat(3, [4, 4], [6, 6])));
            testCase.verifyEqual(time, start + hours([6; 10.5]));
        end

        function distinguishesSerialDatesFromBounds(testCase)
            % The same row describes two samples or one epoch, depending on grid count.
            start = datetime(2020, 1, 1);
            pair = datenum(start) + [0, 1]; %#ok<DATNM>
            targets = pair(1) + [0, 0.5; 0.5, 1; 1, 1.5];
            [samples, sampleTime] = ulmo.time.averageTemporal(pair, reshape([2, 8], 1, 1, 2), targets);
            [means, meanTime] = ulmo.time.averageTemporal(pair, 5, targets);
            testCase.verifyEqual(samples(:), [2; NaN; 8]);
            testCase.verifyEqual(means(:), [5; 5; NaN]);
            testCase.verifyEqual(sampleTime, start + hours([6; 18; 30]));
            testCase.verifyEqual(meanTime, sampleTime);
        end

        function keepsMidpointsAcrossGaps(testCase)
            % Neither an internal gap nor a wholly missing epoch permits a mean.
            start = datetime(2020, 1, 1);
            bounds = start + days([0, 1; 2, 3]);
            targets = start + days([0, 1; 0, 3; 1, 2; 2, 3]);
            grids = cat(3, [2; 4], [6; 8]);
            [values, time] = ulmo.time.averageTemporal(bounds, grids, targets);
            testCase.verifyEqual(values, cat(3, [2; 4], nan(2, 1, 2), [6; 8]));
            testCase.verifyEqual(time, start + days([0.5; 1.5; 1.5; 2.5]));
        end

        function keepsWeightsAlignedWithInputGrids(testCase)
            % The second grid covers three quarters of the target.
            start = datetime(2020, 1, 1);
            bounds = start + hours([0, 6; 6, 24]);
            target = start + hours([0, 24]);
            grids = reshape(int16([1, 3]), 1, 1, 2);
            testCase.verifyEqual(ulmo.time.averageTemporal(bounds, grids, target), 2.5);
            testCase.verifyEqual(ulmo.time.averageTemporal(bounds, single(grids), target), single(2.5));
        end

        function rejectsDecreasingEpochStarts(testCase)
            % Validate the entire input schedule, even outside the target.
            bounds = datetime(2020, 1, [1, 2; 3, 4; 2, 3]);
            grids = reshape([1, 3, 2], 1, 1, []);
            invalid = 'ULMO:mustBeTimeBounds:InvalidTimeBounds';
            testCase.verifyError(@() ulmo.time.averageTemporal(bounds, grids, bounds(1, :)), invalid);
            testCase.verifyError(@() ulmo.time.averageTemporal(bounds(1), 1, bounds), invalid);
        end

        function permitsUnsortedSamplesAndEqualTargetStarts(testCase)
            % Two timestamps for two grids are samples. Only target starts must be sorted.
            samples = datetime(2020, 1, [2, 1]);
            targets = datetime(2020, 1, [1, 3; 1, 2]);
            grids = reshape([6, 2], 1, 1, 2);
            [values, time] = ulmo.time.averageTemporal(samples, grids, targets);
            testCase.verifyEqual(values(:), [4; 2]);
            testCase.verifyEqual(time, mean(targets, 2));
        end

        function weightsContributingEpochs(testCase)
            % The first grid contributes six hours and the second contributes twelve.
            start = datetime(2020, 1, 1);
            bounds = start + hours([0, 12; 12, 24; 24, 36]);
            grids = cat(3, [3, NaN], [9, 6], [NaN, 12]);
            targets = start + hours([6, 24; 12, 24]);
            [values, time] = ulmo.time.averageTemporal(bounds, grids, targets);
            testCase.verifyEqual(values, cat(3, [7, NaN], [9, 6]), AbsTol = 1e-12);
            testCase.verifyEqual(time, start + hours([15; 18]));
        end

        function checksOverlapOnlyForContributingEpochs(testCase)
            % The two later epochs overlap outside the first target.
            bounds = datetime(2020, 1, [1, 2; 2, 4; 3, 5]);
            grids = reshape([2, 4, 8], 1, 1, []);
            testCase.verifyEqual(ulmo.time.averageTemporal(bounds, grids, bounds(1, :)), 2);
            testCase.verifyError(@() ulmo.time.averageTemporal(bounds, grids, bounds(2, :)), ...
                'ULMO:averageTemporal:OverlappingEpochs');
        end

        function checksOverlapPerTarget(testCase)
            % The inputs overlap only in the gap between the two targets.
            bounds = datetime(2020, 1, [1, 3; 2, 4]);
            targets = datetime(2020, 1, [1, 2; 3, 4]);
            grids = reshape([2, 8], 1, 1, 2);
            [values, time] = ulmo.time.averageTemporal(bounds, grids, targets);
            testCase.verifyEqual(values, grids);
            testCase.verifyEqual(time, mean(targets, 2));

            % Adding a target that spans the gap must expose the overlap.
            gap = datetime(2020, 1, [2, 3]);
            targets = [targets(1, :); gap; targets(2, :)];
            testCase.verifyError(@() ulmo.time.averageTemporal(bounds, grids, targets), ...
                'ULMO:averageTemporal:OverlappingEpochs');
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
            invalid = 'ULMO:mustBeTimeBounds:InvalidTimeBounds';
            for bounds = {datetime(2020, 1, [4, 3]), [target(2), NaT]}
                testCase.verifyError(@() ulmo.time.averageTemporal([target; bounds{1}], grids, target), invalid);
            end
            % Check numeric bounds before converting serial dates to datetime.
            serial = datenum(target); %#ok<DATNM>
            for bounds = {[serial(2), Inf], serial + 1i, [-realmax, realmax]}
                testCase.verifyError(@() ulmo.time.averageTemporal([serial; bounds{1}], grids, target), invalid);
            end
        end

        function rejectsInvalidTargetShapes(testCase)
            % Target schedules need two columns even when no epochs were selected.
            dates = datetime(2020, 1, [1, 2]);
            for target = {dates.', [dates, dates(2)], NaT(0, 1), NaT(0, 3), ...
                    zeros(0, 1), zeros(0, 3), zeros(1, 0), zeros(2, 0), zeros(0, 2, 2)}
                testCase.verifyError(@() ulmo.time.averageTemporal(dates(1), 1, target{1}), ...
                    'MATLAB:validation:IncompatibleSize');
            end
        end

        function rejectsInvalidTargetBounds(testCase)
            % MATLAB expands a scalar to two equal endpoints. The width must be positive.
            dates = datetime(2020, 1, [1, 2]);
            serial = datenum(dates); %#ok<DATNM>
            for target = {dates(1), flip(dates), dates([1, 1]), ...
                    [NaT, dates(2)], [serial(1), Inf], [NaN, serial(2)], serial + 1i, [-realmax, realmax]}
                testCase.verifyError(@() ulmo.time.averageTemporal(dates(1), 1, target{1}), ...
                    'ULMO:mustBeTimeBounds:InvalidTimeBounds');
            end
        end

        function acceptsEmptyTargetSchedule(testCase)
            % Both samples and epoch means give empty outputs for an empty schedule.
            start = datetime(2020, 1, 1);
            for coordinates = {start, [start, start + days(1)]}
                for target = {[], NaT(0, 0), zeros(0, 2), NaT(0, 2)}
                    [values, time] = ulmo.time.averageTemporal(coordinates{1}, single(3), target{1});
                    testCase.verifySize(values, [1, 1, 0]);
                    testCase.verifyClass(values, 'single');
                    testCase.verifySize(time, [0, 1]);
                    testCase.verifyClass(time, 'datetime');
                end
            end
        end

    end

end

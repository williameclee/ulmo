%% MATCHEPOCHSTEST - Checks timestamp selection within target epochs.
%
% Created by
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

classdef matchEpochsTest < matlab.unittest.TestCase
    methods (TestClassSetup)
        function addToolbox(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
        end
    end

    methods (Test)
        function matchesInOriginalOrder(testCase)
            % Preserve target order and source indices across unequal epoch lengths.
            t = datetime(2020, 1, 1);
            bounds = t + days([10, 20; 0, 4; 5, 8]);
            source = t + days([1, NaN, 17, 6.5, 14.5]);
            [idx, offset] = ulmo.time.matchEpochs(bounds, source, MustBeUnique=true);
            testCase.verifyEqual(idx, [5; 1; 4]);
            testCase.verifyEqual(offset, hours([12; 24; 0]));
        end

        function excludesBothEndpoints(testCase)
            % Neither a boundary shared by two epochs nor an exterior point qualifies.
            t = datetime(2020, 1, 1);
            bounds = t + days([0, 2; 2, 4; 4, 5]);
            [idx, offset] = ulmo.time.matchEpochs(bounds, t + days([-1; 0; 2; 4; 6]), ...
                MustBeUnique=true);
            testCase.verifyEqual(idx, zeros(3, 1));
            testCase.verifyEqual(ismissing(offset), true(3, 1));
        end

        function breaksTiesBySourceOrder(testCase)
            % The later timestamp occurs first and is repeated.
            t = datetime(2020, 1, 1);
            [idx, offset] = ulmo.time.matchEpochs(t + hours([-4, 4]), t + hours([1; -1; 1]));
            testCase.verifyEqual(idx, 1);
            testCase.verifyEqual(offset, hours(1));
        end

        function limitsMidpointDifferenceInclusively(testCase)
            % An exact match remains valid even at zero tolerance.
            t = datetime(2020, 1, 1);
            bounds = t + hours([0, 6; 6, 12; 12, 18]);
            source = t + hours([2; 11; 15]);
            [idx, offset] = ulmo.time.matchEpochs(bounds, source, MaxDifference=hours(1));
            testCase.verifyEqual(idx, [1; 0; 3]);
            testCase.verifyEqual(offset([1, 3]), hours([1; 0]));
            testCase.verifyTrue(ismissing(offset(2)));
            idx = ulmo.time.matchEpochs(bounds, source, MaxDifference=seconds(0));
            testCase.verifyEqual(idx, [0; 0; 3]);
        end

        function rejectsReuseOnlyWhenRequested(testCase)
            % Both epochs prefer the first source even though an alternative exists.
            t = datetime(2020, 1, 1);
            bounds = t + days([0, 6; 1, 7]);
            source = t + days([3; 5.5]);
            testCase.verifyEqual(ulmo.time.matchEpochs(bounds, source), [1; 1]);
            testCase.verifyError(@() ulmo.time.matchEpochs(bounds, source, MustBeUnique=true), ...
                'ULMO:matchEpochs:RepeatedMatch');
        end

        function handlesEmptyAndMissingTimes(testCase)
            % Return one unmatched result per target even without a valid source.
            bounds = datetime(2020, 1, [1, 2; 2, 3]);
            for source = {NaT(0, 1), NaT(2, 1)}
                [idx, offset] = ulmo.time.matchEpochs(bounds, source{1});
                testCase.verifyEqual(idx, zeros(2, 1));
                testCase.verifyEqual(ismissing(offset), true(2, 1));
            end
            [idx, offset] = ulmo.time.matchEpochs(NaT(0, 2), bounds(:, 1));
            testCase.verifySize(idx, [0, 1]);
            testCase.verifySize(offset, [0, 1]);
        end

        function rejectsInvalidLimits(testCase)
            % Epochs require positive widths and the tolerance must be nonnegative.
            t = datetime(2020, 1, 1);
            testCase.verifyError(@() ulmo.time.matchEpochs([t, t], t), ...
                'ULMO:mustBeTimeBounds:InvalidTimeBounds');
            for limit = [seconds(-1), seconds(NaN)]
                testCase.verifyError(@() ulmo.time.matchEpochs([t, t + days(1)], t, ...
                    MaxDifference=limit), 'ULMO:matchEpochs:InvalidMaxDifference');
            end
        end
    end
end

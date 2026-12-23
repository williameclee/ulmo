%% MUSTBETIMEBOUNDSTEST - Checks epoch bounds with and without observation times.
classdef mustBeTimeBoundsTest < matlab.unittest.TestCase

    methods (TestClassSetup)
        function addToolbox(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
        end
    end

    methods (Test)
        function acceptsAllTimeTypes(testCase)
            % Overlapping epochs are valid here. Numeric precision can differ.
            bounds = [0, 2; 1, 3];
            for epochs = {bounds, days(bounds), datetime(2020, 1, 1) + days(bounds)}
                t = epochs{1}(:, 1);
                testCase.verifyWarningFree(@() ulmo.time.mustBeTimeBounds(epochs{1}));
                testCase.verifyWarningFree(@() ulmo.time.mustBeTimeBounds(epochs{1}, t));
            end
            testCase.verifyWarningFree(@() ulmo.time.mustBeTimeBounds(single(bounds), [1, 2]));
        end

        function checksOrderOnlyWhenRequired(testCase)
            % Decreasing starts are valid by default, with or without observation times.
            bounds = [2, 3; 0, 4];
            invalid = 'ULMO:mustBeTimeBounds:InvalidTimeBounds';
            for epochs = {bounds, days(bounds), datetime(2020, 1, 1) + days(bounds)}
                b = epochs{1};
                t = b(:, 1);
                testCase.verifyWarningFree(@() ulmo.time.mustBeTimeBounds(b));
                testCase.verifyWarningFree(@() ulmo.time.mustBeTimeBounds(b, t));
                testCase.verifyError(@() ulmo.time.mustBeTimeBounds(b, RequireSorted = true), invalid);
                testCase.verifyError(@() ulmo.time.mustBeTimeBounds(b, t, RequireSorted = true), invalid);
            end
        end

        function checksOnlyEpochStarts(testCase)
            % Equal starts and decreasing ends are valid. Observation counts still apply.
            bounds = [0, 4; 0, 3; 1, 2];
            testCase.verifyWarningFree(@() ulmo.time.mustBeTimeBounds(bounds, RequireSorted = true));
            testCase.verifyWarningFree(@() ulmo.time.mustBeTimeBounds(bounds, [2, 1, 1], RequireSorted = true));
            testCase.verifyError(@() ulmo.time.mustBeTimeBounds(bounds, [], RequireSorted = true), ...
                'ULMO:mustBeTimeBounds:InvalidTimeBounds');
        end

        function rejectsInvalidShapes(testCase)
            % Each row must give exactly two endpoints, even for one epoch.
            for bounds = {[0; 1], [0, 1, 2], cat(3, [0, 1], [2, 3])}
                testCase.verifyError(@() ulmo.time.mustBeTimeBounds(bounds{1}), ...
                    'ULMO:mustBeTimeBounds:InvalidTimeBounds');
            end
        end

        function rejectsInvalidTypes(testCase)
            % Complex values and non-time arrays cannot define epochs.
            for bounds = {[1i, 2], ["a", "b"], [false, true]}
                testCase.verifyError(@() ulmo.time.mustBeTimeBounds(bounds{1}), ...
                    'ULMO:mustBeTimeBounds:InvalidTimeBounds');
            end
        end

        function rejectsNonfiniteEndpoints(testCase)
            % Both endpoints must be finite in every row.
            for bounds = {[0, 1; NaN, 2], [0, Inf], days([-Inf, 1]), [datetime(2020, 1, 1), NaT]}
                testCase.verifyError(@() ulmo.time.mustBeTimeBounds(bounds{1}), ...
                    'ULMO:mustBeTimeBounds:InvalidTimeBounds');
            end
        end

        function rejectsInvalidWidths(testCase)
            % Finite endpoints can still give an infinite width.
            for bounds = {[0, 1; 2, 2], days([2, 1]), datetime(2020, 1, [2, 1]), [-realmax, realmax]}
                testCase.verifyError(@() ulmo.time.mustBeTimeBounds(bounds{1}), ...
                    'ULMO:mustBeTimeBounds:InvalidTimeBounds');
            end
        end

        function rejectsMismatchedTypes(testCase)
            % Matching observation counts alone are insufficient.
            start = datetime(2020, 1, 1);
            invalid = 'ULMO:mustBeTimeBounds:InvalidTimeBounds';
            testCase.verifyError(@() ulmo.time.mustBeTimeBounds([0, 1], days(1)), invalid);
            testCase.verifyError(@() ulmo.time.mustBeTimeBounds(days([0, 1]), start), invalid);
            testCase.verifyError(@() ulmo.time.mustBeTimeBounds([start, start + days(1)], 1), invalid);
        end

        function rejectsMismatchedCounts(testCase)
            % An explicitly supplied empty t has zero observations.
            for t = {[], [1, 2]}
                testCase.verifyError(@() ulmo.time.mustBeTimeBounds([0, 1], t{1}), ...
                    'ULMO:mustBeTimeBounds:InvalidTimeBounds');
            end
        end
    end
end

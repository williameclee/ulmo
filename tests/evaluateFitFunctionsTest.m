%% EVALUATEFITFUNCTIONSTEST - Checks step and relaxation functions at samples and over epochs.
%
% Created by
%   2026/12/21, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/25, En-Chi Lee (williameclee@gmail.com)

classdef evaluateFitFunctionsTest < matlab.unittest.TestCase

    properties (TestParameter)
        timeType = {'datetime', 'datenum', 'duration'}
        useBounds = {false, true}
    end

    methods (TestClassSetup)
        function addToolbox(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
        end
    end

    methods (Test)
        function preservesIndependentOnsetOrder(testCase)
            % The step is one at onset. Relaxation starts at zero.
            time = days([2, -1, 0, 1]);
            [step, relax] = ulmo.seismic.evaluateFitFunctions(time, ...
                StepTimes = days([1; 0]), RelaxationTimes = days([0, 2, 0]), ...
                RelaxationTimescales = days([2; 1; 4]));
            testCase.verifyEqual(step, [1 1; 0 0; 0 1; 1 1]);
            expected = 1 - exp(-[1 0 0.5; 0 0 0; 0 0 0; 0.5 0 0.25]);
            testCase.verifyEqual(relax, expected, AbsTol = 2e-15);
        end

        function handlesExactBoundaries(testCase)
            % Cover epochs before, ending at, crossing, starting at and after onset.
            bounds = days([-3 -2; -1 0; -1 1; 0 1; 1 2]);
            [step, relax] = ulmo.seismic.evaluateFitFunctions(mean(bounds, 2), ...
                StepTimes = days(0), RelaxationTimes = days(0), ...
                RelaxationTimescales = days(1), TimeBounds = bounds);
            testCase.verifyEqual(step, [0; 0; 0.5; 1; 1]);
            testCase.verifyEqual(relax, ...
                [0; 0; exp(-1)/2; exp(-1); 1 - exp(-1) + exp(-2)], AbsTol = 2e-15);
        end

        function averagesCalendarMonthSteps(testCase)
            % Each column uses its own earthquake day and each row its full month.
            startTime = [datetime(2004, 12, 1); datetime(2010, 2, 1)];
            bounds = [startTime, startTime + calmonths(1)];
            events = [datetime(2004, 12, 26), datetime(2010, 2, 27)];
            step = ulmo.seismic.evaluateFitFunctions(mean(bounds, 2), ...
                StepTimes = events, TimeBounds = bounds);
            testCase.verifyEqual(step, [6/31 0; 1 2/28], AbsTol = 2e-15);
        end

        function agreesWithNumericalIntegration(testCase)
            % Integrate in days, including a short active interval and a very slow response.
            bounds = [-2.5 -1; -0.25 0.125; 0.75 1.25; 3.5 19.75];
            onsets = [1.125, -0.125, 0];
            timescales = [0.025, 2, 1e12];
            [~, actual] = ulmo.seismic.evaluateFitFunctions(days(mean(bounds, 2)), ...
                TimeBounds = days(bounds), RelaxationTimes = days(onsets), ...
                RelaxationTimescales = days(timescales));

            expected = zeros(size(bounds, 1), numel(onsets));
            for iOnset = 1:numel(onsets)
                response = @(t) -expm1(-(t - onsets(iOnset)) ./ timescales(iOnset));
                for iEpoch = 1:size(bounds, 1)
                    first = bounds(iEpoch, 1);
                    last = bounds(iEpoch, 2);
                    if last > onsets(iOnset)
                        area = integral(response, max(first, onsets(iOnset)), last, ...
                            AbsTol = 0, RelTol = 1e-13);
                        expected(iEpoch, iOnset) = area / (last - first);
                    end
                end
            end
            % A fixed absolute tolerance could hide cancellation at long timescales.
            testCase.verifyEqual(actual, expected, RelTol = 2e-12);
        end

        function matchesTimeRepresentations(testCase, timeType, useBounds)
            % Numeric dates are serial days. A numeric timescale is in years.
            switch timeType
                case 'datetime'
                    asTime = @(d) datetime(2020, 1, 1) + days(d);
                case 'datenum'
                    startDate = datenum(2020, 1, 1); %#ok<DATNM>
                    asTime = @(d) startDate + d;
                case 'duration'
                    asTime = @days;
            end
            time = asTime([0; 0.5; 2]);
            bounds = [];
            if useBounds
                bounds = asTime([-0.25 0.25; 0.25 0.75; 1 3]);
            end
            args = {'StepTimes', asTime(0), 'RelaxationTimes', asTime([0.5, 0]), ...
                'TimeBounds', bounds};
            [step, relax] = ulmo.seismic.evaluateFitFunctions(time, args{:}, ...
                RelaxationTimescales = 2);
            [~, withDurations] = ulmo.seismic.evaluateFitFunctions(time, args{:}, ...
                RelaxationTimescales = years([2, 2]));
            testCase.verifyEqual(relax, withDurations);
            if useBounds
                testCase.verifyEqual(step, [0.5; 1; 1]);
                % Only the last quarter day of the middle epoch contributes.
                expected = integral(@(d) -expm1(-d ./ days(years(2))), 0, 0.25) / 0.5;
                testCase.verifyEqual(relax(2, 1), expected, RelTol = 1e-12);
            else
                testCase.verifyEqual(step, ones(3, 1));
                lag = [0 0; 0 0.5; 1.5 2];
                testCase.verifyEqual(relax, -expm1(-lag ./ days(years(2))), RelTol = 1e-12);
            end
        end

        function samplesPointsForEmptyBounds(testCase)
            % Empty schedules of any supported type must bypass epoch validation.
            time = datenum(2020, 1, 1) + [0; 1; 2]; %#ok<DATNM>
            args = {'StepTimes', time(2), 'RelaxationTimes', time(1), 'RelaxationTimescales', days(1)};
            [step, relax] = ulmo.seismic.evaluateFitFunctions(time, args{:});
            for bounds = {[], NaT(0, 2), days(zeros(0, 2))}
                [actualStep, actualRelax] = ulmo.seismic.evaluateFitFunctions(time, args{:}, ...
                    TimeBounds = bounds{1});
                testCase.verifyEqual(actualStep, step);
                testCase.verifyEqual(actualRelax, relax);
            end
        end

        function keepsEmptyColumns(testCase, useBounds)
            % Omitting either or both sets of events preserves the observation rows.
            time = datetime(2020, 1, [1; 2; 3]);
            bounds = [];
            if useBounds
                bounds = [time - hours(12), time + hours(12)];
            end
            [step, relax] = ulmo.seismic.evaluateFitFunctions(time, TimeBounds = bounds);
            testCase.verifySize(step, [3, 0]);
            testCase.verifySize(relax, [3, 0]);
            [~, relax] = ulmo.seismic.evaluateFitFunctions(time, ...
                TimeBounds = bounds, StepTimes = time(2));
            testCase.verifySize(relax, [3, 0]);
            step = ulmo.seismic.evaluateFitFunctions(time, TimeBounds = bounds, ...
                RelaxationTimes = time(2), RelaxationTimescales = 1);
            testCase.verifySize(step, [3, 0]);
        end

        function preservesMissingSamples(testCase)
            % A missing first timestamp must not affect later finite samples.
            onset = datetime(2020, 1, 1);
            for time = {[NaT; onset; onset + days(1)], NaT(3, 1)}
                [step, relax] = ulmo.seismic.evaluateFitFunctions(time{1}, ...
                    StepTimes = onset, RelaxationTimes = onset, RelaxationTimescales = days(1));
                missing = isnat(time{1});
                testCase.verifyEqual(isnan(step), missing);
                testCase.verifyEqual(isnan(relax), missing);
                testCase.verifyEqual(step(~missing), ones(nnz(~missing), 1));
            end
        end

        function rejectsInvalidOnsetsAndTypes(testCase)
            % Onsets must be finite and use the observation time type.
            time = datetime(2020, 1, 1);
            testCase.verifyError(@() ulmo.seismic.evaluateFitFunctions(time, StepTimes = NaT), ...
                'ULMO:evaluateFitFunctions:InvalidOnsets');
            testCase.verifyError(@() ulmo.seismic.evaluateFitFunctions(time, ...
                RelaxationTimes = days(0), RelaxationTimescales = 1), ...
                'ULMO:evaluateFitFunctions:TimeTypeMismatch');
        end

        function rejectsInvalidBounds(testCase)
            % Require one finite interval of positive width per observation.
            invalid = 'ULMO:mustBeTimeBounds:InvalidTimeBounds';
            for bounds = {[1 1], [1 0], [0 NaN], [0 Inf], [0 1; 1 2], [0; 1]}
                testCase.verifyError(@() ulmo.seismic.evaluateFitFunctions(days(1), ...
                    TimeBounds = days(bounds{1})), invalid);
            end
            testCase.verifyError(@() ulmo.seismic.evaluateFitFunctions(datetime(2020, 1, 1), ...
                TimeBounds = [0, 1]), invalid);
            for bounds = {[0, 1i], [-realmax, realmax]}
                testCase.verifyError(@() ulmo.seismic.evaluateFitFunctions(1, TimeBounds = bounds{1}), invalid);
            end
        end

        function rejectsInvalidTimescales(testCase)
            % Require one positive finite value or one per relaxation onset.
            for timescale = {[], 0, -1, Inf, NaN, days([1, 0]), [1, 2, 3]}
                testCase.verifyError(@() ulmo.seismic.evaluateFitFunctions(days(1), ...
                    RelaxationTimes = days([0, 1]), RelaxationTimescales = timescale{1}), ...
                    'ULMO:evaluateFitFunctions:InvalidTimescales');
            end
            testCase.verifyError(@() ulmo.seismic.evaluateFitFunctions(days(1), ...
                RelaxationTimescales = 1), 'ULMO:evaluateFitFunctions:InvalidTimescales');
        end
    end
end

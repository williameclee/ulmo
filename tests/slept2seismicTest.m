%% SLEPT2SEISMICTEST - Checks co-seismic steps and post-seismic relaxation.
% Checks signed amplitudes, standard errors and matched covariance against
% synthetic signals and direct fits in the supplied Slepian basis.
%
% Created by
%   2026/11/12, En-Chi Lee (williameclee@arizona.edu)

classdef slept2seismicTest < matlab.unittest.TestCase

    properties (TestParameter)
        weightMode = {'none', 'shared', 'perMode'}
        background = struct('default', 2, 'linear', 1, 'constant', 0)
        numericDates = {false, true}
        numericEvents = {false, true}
        numericRange = {false, true}
        eventCount = {1, 2}
        modeCount = {1, 3}
        useBounds = {false, true}
        timeScales = struct('shared', days(180), 'perEvent', days([300, 90]))
        scale = {1, -1000}
    end

    methods (TestClassSetup)

        function addUlmoPath(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'aux', 'validation')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
        end

    end

    methods (Test)

        function matchesDirectFitter(testCase, weightMode, background)
            [dates, events, slept, sigma] = syntheticseries();
            slept(17, 1) = NaN;
            slept(23, 2) = Inf;
            dates(29) = NaT;

            if strcmp(weightMode, 'none')
                sigma = [];
            elseif strcmp(weightMode, 'shared')
                sigma = sigma(:, 1);
            else
                sigma(35, 3) = NaN;
            end

            periods = years([1, 0.5]);
            if background == 1, periods = 1.7; end
            if background == 0, periods = []; end
            range = dates([8, end - 8]).';
            [~, ~, ~, ~, ~, ~, expected, expectedSigma] = fittimeseries( ...
                dates, slept, sigma, background, periods, ...
                StepTimes = events, FitRange = range);
            [actual, actualSigma] = ulmo.seismic.slept2seismic(slept, dates, events, sigma, ...
                PolynomialDegree = background, Periods = periods, FitRange = range);
            testCase.verifyEqual(actual, expected);
            testCase.verifyEqual(actualSigma, expectedSigma);
            testCase.verifyGreaterThan(actualSigma, zeros(size(actualSigma)));
        end

        function matchesPairedFit(testCase, eventCount, modeCount, useBounds)
            % Noise and missing observations give distinct covariances in each mode.
            [time, eventTime, slept, stdSlept] = syntheticseries();
            eventTime = eventTime(1:eventCount);
            tau = days([300, 90]);
            tau = tau(1:eventCount);
            slept(17, 1) = NaN;
            slept = slept(:, 1:modeCount);
            stdSlept = stdSlept(:, 1:modeCount);
            fitRange = time([8, end - 8]).';
            timeBound = [];
            if useBounds
                % Each event falls inside an asymmetric epoch.
                timeBound = [time - days(4), time + days(8)];
            end

            [~, ~, ~, ~, ~, ~, expectedStep, expectedStepStd, expectedRelax, expectedRelaxStd, eventCov] = ...
                fittimeseries(time, slept, stdSlept, 1, 1, StepTimes = eventTime, ...
                RelaxationTimes = eventTime, RelaxationTimeScales = tau, ...
                FitRange = fitRange, TimeBounds = timeBound);
            expectedCov = zeros(eventCount, modeCount);
            for iEvent = 1:eventCount
                for iMode = 1:modeCount
                    expectedCov(iEvent, iMode) = eventCov(iEvent, eventCount + iEvent, iMode);
                end
            end
            testCase.verifyGreaterThan(abs(expectedCov), zeros(size(expectedCov)));

            % Convert the bounds independently of the observation times.
            if useBounds, timeBound = datenum(timeBound); end %#ok<DATNM>
            eventTime = datenum(eventTime.'); %#ok<DATNM>
            [step, stepStd, relax, relaxStd, stepRelaxCov] = ulmo.seismic.slept2seismic( ...
                slept, time, eventTime, stdSlept, PolynomialDegree = 1, Periods = 1, ...
                RelaxationTimeScales = tau.', FitRange = fitRange, TimeBounds = timeBound);
            testCase.verifyEqual(step, expectedStep);
            testCase.verifyEqual(stepStd, expectedStepStd);
            testCase.verifyEqual(relax, expectedRelax);
            testCase.verifyEqual(relaxStd, expectedRelaxStd);
            testCase.verifyEqual(stepRelaxCov, expectedCov);
        end

        function recoversSignedRelaxationFields(testCase, timeScales)
            % Construct both signals independently of the fitter and its evaluator.
            [time, eventTime, ~, ~, backgroundSignal, stepAmp] = syntheticseries();
            relaxAmp = [-3, 2, 1; 4, -1, -5];
            elapsed = time - eventTime;
            stepFun = double(elapsed >= seconds(0));
            relaxFun = 1 - exp(-max(elapsed, seconds(0)) ./ timeScales);
            slept = backgroundSignal + stepFun * stepAmp + relaxFun * relaxAmp;

            [step, stepStd, relax, relaxStd] = ulmo.seismic.slept2seismic( ...
                slept, time, eventTime, RelaxationTimeScales = timeScales);
            testCase.verifyEqual(step, stepAmp, AbsTol = 1e-10);
            testCase.verifyEqual(relax, relaxAmp, AbsTol = 1e-10);
            testCase.verifyLessThan(max([stepStd, relaxStd], [], 'all'), 1e-10);
        end

        function preservesEventPairsAndUnits(testCase, scale)
            % Reverse the events with their timescales and rescale the input units.
            [time, eventTime, slept, stdSlept] = syntheticseries();
            tau = days([300, 90]);
            [step, stepStd, relax, relaxStd, stepRelaxCov] = ulmo.seismic.slept2seismic( ...
                slept, time, eventTime, stdSlept(:, 1), RelaxationTimeScales = tau);
            [newStep, newStepStd, newRelax, newRelaxStd, newCov] = ulmo.seismic.slept2seismic( ...
                scale * slept, time, fliplr(eventTime), abs(scale) * stdSlept(:, 1), ...
                RelaxationTimeScales = fliplr(tau));
            testCase.verifyEqual(newStep, scale * flipud(step), AbsTol = 1e-8);
            testCase.verifyEqual(newStepStd, abs(scale) * flipud(stepStd), AbsTol = 1e-8);
            testCase.verifyEqual(newRelax, scale * flipud(relax), AbsTol = 1e-8);
            testCase.verifyEqual(newRelaxStd, abs(scale) * flipud(relaxStd), AbsTol = 1e-8);
            testCase.verifyEqual(newCov, scale^2 * flipud(stepRelaxCov), RelTol = 1e-9);
        end

        function convertsDateInputs(testCase, numericDates, numericEvents, numericRange)
            [dates, events, slept, sigma] = syntheticseries();
            range = dates([9, end - 7]).';
            [expected, expectedSigma] = ulmo.seismic.slept2seismic(slept, dates, events, sigma, FitRange = range);
            if numericDates, dates = datenum(dates); end %#ok<DATNM>
            if numericEvents, events = datenum(events); end %#ok<DATNM>
            if numericRange, range = datenum(range); end %#ok<DATNM>
            % Date orientation must not change event or mode ordering.
            [actual, actualSigma] = ulmo.seismic.slept2seismic(slept, dates.', events.', sigma, FitRange = range);
            testCase.verifyEqual(actual, expected, AbsTol = 1e-10);
            testCase.verifyEqual(actualSigma, expectedSigma, AbsTol = 1e-10);
        end

        function recoversSignedIncrementalFields(testCase, eventCount, modeCount, scale)
            [dates, events, ~, ~, signal, amplitudes] = syntheticseries();

            events = events(1:eventCount);
            amplitudes = amplitudes(1:eventCount, 1:modeCount);
            slept = scale * (signal(:, 1:modeCount) + double(dates >= events) * amplitudes);
            [actual, actualSigma] = ulmo.seismic.slept2seismic(slept, dates, events);
            testCase.verifySize(actual, [eventCount, modeCount]);
            testCase.verifySize(actualSigma, [eventCount, modeCount]);
            testCase.verifyEqual(actual, scale * amplitudes, AbsTol = 1e-8);
            testCase.verifyLessThan(max(actualSigma, [], 'all'), 1e-8);
        end

        function defaultsMatchExplicitFit(testCase)
            [dates, events, slept] = syntheticseries();
            [actual, actualSigma, relax, relaxStd, stepRelaxCov] = ...
                ulmo.seismic.slept2seismic(slept, dates, events);
            [~, ~, ~, ~, ~, ~, expected, expectedSigma] = fittimeseries( ...
                dates, slept, [], 2, years([1, 0.5]), StepTimes = events);
            testCase.verifyEqual(actual, expected);
            testCase.verifyEqual(actualSigma, expectedSigma);
            testCase.verifyEqual(relax, zeros(size(expected)));
            testCase.verifyEqual(relaxStd, zeros(size(expected)));
            testCase.verifyEqual(stepRelaxCov, zeros(size(expected)));
            [serial, serialSigma] = ulmo.seismic.slept2seismic(slept, datenum(dates), datenum(events)); %#ok<DATNM>
            testCase.verifyEqual(serial, expected, AbsTol = 1e-10);
            testCase.verifyEqual(serialSigma, expectedSigma, AbsTol = 1e-10);
            [emptySigma, emptySigmaErrors] = ulmo.seismic.slept2seismic(slept, dates, events, []);
            testCase.verifyEqual(emptySigma, actual);
            testCase.verifyEqual(emptySigmaErrors, actualSigma);
        end

        function averagesStepsWithoutRelaxation(testCase)
            % An event halfway through an epoch contributes half its step.
            [time, eventTime, ~, ~, backgroundSignal, stepAmp] = syntheticseries();
            timeBound = [time - days(5), time + days(5)];
            stepFun = double(time > eventTime) + 0.5 * (time == eventTime);
            slept = backgroundSignal + stepFun * stepAmp;
            [step, ~, relax, relaxStd, stepRelaxCov] = ulmo.seismic.slept2seismic( ...
                slept, datenum(time), eventTime, TimeBounds = timeBound, RelaxationTimeScales = []); %#ok<DATNM>
            testCase.verifyEqual(step, stepAmp, AbsTol = 1e-10);
            testCase.verifyEqual(relax, zeros(size(stepAmp)));
            testCase.verifyEqual(relaxStd, zeros(size(stepAmp)));
            testCase.verifyEqual(stepRelaxCov, zeros(size(stepAmp)));
        end

        function preservesModeOrderAndUnits(testCase)
            [dates, events, slept, sigma] = syntheticseries();
            [expected, expectedSigma] = ulmo.seismic.slept2seismic(slept, dates, events, sigma);
            order = [3, 1, 2];
            scaleFactors = [-1000, 0.01, 2];
            [actual, actualSigma] = ulmo.seismic.slept2seismic(slept(:, order) .* scaleFactors, ...
                dates, events, sigma(:, order) .* abs(scaleFactors));
            testCase.verifyEqual(actual, expected(:, order) .* scaleFactors, AbsTol = 1e-8);
            testCase.verifyEqual(actualSigma, expectedSigma(:, order) .* abs(scaleFactors), AbsTol = 1e-8);
        end

        function fitsEventsJointly(testCase)
            [dates, events, slept] = syntheticseries();
            [joint, jointSigma] = ulmo.seismic.slept2seismic(slept, dates, events);
            [reversed, reversedSigma] = ulmo.seismic.slept2seismic(slept, dates, fliplr(events));
            testCase.verifyEqual(reversed, flipud(joint), AbsTol = 1e-10);
            testCase.verifyEqual(reversedSigma, flipud(jointSigma), AbsTol = 1e-10);
            independent = ulmo.seismic.slept2seismic(slept, dates, events(1));
            testCase.verifyGreaterThan(norm(independent - joint(1, :)), 0.1);
        end

        function rejectsNonTimeFirstInputs(testCase)
            [dates, events, slept, sigma] = syntheticseries();
            identifier = 'ULMO:slept2seismic:SizeMismatch';
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept.', dates, events), identifier);
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, dates, events, sigma.'), identifier);
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, dates, events, sigma(:, 1).'), identifier);
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, dates, events, sigma(:, 1:2)), identifier);
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, dates(1:end - 1), events), identifier);
        end

        function inheritsTimeScaleValidation(testCase)
            % Two events require one shared duration or two finite positive durations.
            [time, eventTime, slept] = syntheticseries();
            for tau = {days([10, 20, 30]), days(0), days(-1), days(NaN), days(Inf), 10}
                testCase.verifyError(@() ulmo.seismic.slept2seismic( ...
                    slept, time, eventTime, RelaxationTimeScales = tau{1}), ...
                    'ULMO:fittimeseries:InvalidRelaxationTimeScales');
            end
        end

        function inheritsEventValidation(testCase)
            [dates, events, slept] = syntheticseries();
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, dates, [events(1), events(1)]), ...
                'ULMO:fittimeseries:InvalidStepTimes');
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, dates, NaT), ...
                'ULMO:fittimeseries:InvalidStepTimes');
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, dates, dates(1)), ...
                'ULMO:fittimeseries:RankDeficient');
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, dates, dates(end) + days(1)), ...
                'ULMO:fittimeseries:RankDeficient');
        end

        function inheritsSelectionAndWeightValidation(testCase)
            [dates, events, slept, sigma] = syntheticseries();
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, dates, events, ...
                FitRange = [events(1), dates(end)]), 'ULMO:fittimeseries:RankDeficient');
            slept(dates < events(1), 2) = NaN;
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, dates, events), ...
                'ULMO:fittimeseries:RankDeficient');
            sigma(1) = 0;
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, dates, events, sigma), ...
                'ULMO:fittimeseries:InvalidSigma');
        end

    end

end

function [dates, events, slept, sigma, background, amplitudes] = syntheticseries()
% Whole-day dates round-trip exactly through MATLAB serial date numbers.
dates = datetime(2003, 1, 1) + days((0:15:2190)');
t = years(dates - dates(1));

events = dates([99, 50]).';
amplitudes = [4, -3, 0.5; -2, 6, -1];
background = [2 + 3 * t + 0.2 * t .^ 2, ...
    -1 + 0.5 * t - 0.1 * t .^ 2, 4 - 0.7 * t + 0.05 * t .^ 2] ...
    + cos(2 * pi * t) * [1, 2, -1] + sin(2 * pi * t) * [2, -1, 3] ...
    + cos(4 * pi * t) * [-1, 0.2, 0.7] + sin(4 * pi * t) * [0.5, 1, -2];
slept = background + double(dates >= events) * amplitudes ...
    + [0.02 * sin(5 * t), 0.03 * cos(3 * t), 0.01 * sin(7 * t)];
sigma = [1 + 0.1 * t, 2 - 0.1 * t, 0.5 + 0.05 * t];
end

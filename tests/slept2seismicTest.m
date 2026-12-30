%% SLEPT2SEISMICTEST - Checks co-seismic steps and post-seismic relaxation.
% Checks signed amplitudes, standard errors and matched covariance against
% synthetic signals and direct fits in the supplied Slepian basis.
%
% Created by
%   2026/11/12, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

classdef slept2seismicTest < matlab.unittest.TestCase

    properties (TestParameter)
        weightMode = {'none', 'shared', 'perMode'}
        background = struct('default', 2, 'linear', 1, 'constant', 0)
        nEqs = {1, 2}
        nModes = {1, 3}
        useBounds = {false, true}
        timescales = struct('shared', days(180), 'perEarthquake', days([300, 90]))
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
            [time, origins, slept, stdSlept] = syntheticSeries();
            slept(17, 1) = NaN;
            slept(23, 2) = Inf;
            time(29) = NaT;

            if strcmp(weightMode, 'none')
                stdSlept = [];
            elseif strcmp(weightMode, 'shared')
                stdSlept = stdSlept(:, 1);
            else
                stdSlept(35, 3) = NaN;
            end

            periods = years([1, 0.5]);
            if background == 1, periods = years(1.7); end
            if background == 0, periods = []; end
            fitRange = time([8, end - 8]).';
            [~, ~, ~, ~, ~, ~, expectedStep, expectedStepStd] = fittimeseries( ...
                time, slept, stdSlept, background, periods, ...
                StepTimes = origins, FitRange = fitRange);
            [step, stepStd] = ulmo.seismic.slept2seismic(slept, time, origins, stdSlept, ...
                PolynomialDegree = background, Periods = periods, FitRange = fitRange);
            testCase.verifyEqual(step, expectedStep);
            testCase.verifyEqual(stepStd, expectedStepStd);
            testCase.verifyGreaterThan(stepStd, zeros(size(stepStd)));
        end

        function matchesPairedFit(testCase, nEqs, nModes, useBounds)
            % Noise and missing observations give distinct covariances in each mode.
            [time, origins, slept, stdSlept] = syntheticSeries();
            origins = origins(1:nEqs);
            eqTimescales = days([300, 90]);
            eqTimescales = eqTimescales(1:nEqs);
            slept(17, 1) = NaN;
            slept = slept(:, 1:nModes);
            stdSlept = stdSlept(:, 1:nModes);
            fitRange = time([8, end - 8]).';
            timeBound = [];
            if useBounds
                % Each earthquake falls inside an asymmetric epoch.
                timeBound = [time - days(4), time + days(8)];
            end

            [~, ~, ~, ~, ~, ~, expectedStep, expectedStepStd, expectedRelax, expectedRelaxStd, amplitudeCov] = ...
                fittimeseries(time, slept, stdSlept, 1, years(1), StepTimes = origins, ...
                RelaxationTimes = origins, RelaxationTimescales = eqTimescales, ...
                FitRange = fitRange, TimeBounds = timeBound);
            expectedStepRelaxCov = zeros(nEqs, nModes);
            for iEq = 1:nEqs
                for iMode = 1:nModes
                    expectedStepRelaxCov(iEq, iMode) = amplitudeCov(iEq, nEqs + iEq, iMode);
                end
            end
            testCase.verifyGreaterThan(abs(expectedStepRelaxCov), zeros(size(expectedStepRelaxCov)));

            [step, stepStd, relax, relaxStd, stepRelaxCov] = ulmo.seismic.slept2seismic( ...
                slept, time, origins, stdSlept, PolynomialDegree = 1, Periods = years(1), ...
                RelaxationTimescales = eqTimescales.', FitRange = fitRange, TimeBounds = timeBound);
            testCase.verifyEqual(step, expectedStep);
            testCase.verifyEqual(stepStd, expectedStepStd);
            testCase.verifyEqual(relax, expectedRelax);
            testCase.verifyEqual(relaxStd, expectedRelaxStd);
            testCase.verifyEqual(stepRelaxCov, expectedStepRelaxCov);
        end

        function recoversSignedRelaxationFields(testCase, timescales)
            % Construct both signals independently of the fitter and its evaluator.
            [time, origins, ~, ~, backgroundSignal, stepAmp] = syntheticSeries();
            relaxAmp = [-3, 2, 1; 4, -1, -5];
            elapsed = time - origins;
            stepFun = double(elapsed >= seconds(0));
            relaxFun = 1 - exp(-max(elapsed, seconds(0)) ./ timescales);
            slept = backgroundSignal + stepFun * stepAmp + relaxFun * relaxAmp;

            [step, stepStd, relax, relaxStd] = ulmo.seismic.slept2seismic( ...
                slept, time, origins, RelaxationTimescales = timescales);
            testCase.verifyEqual(step, stepAmp, AbsTol = 1e-10);
            testCase.verifyEqual(relax, relaxAmp, AbsTol = 1e-10);
            testCase.verifyLessThan(max([stepStd, relaxStd], [], 'all'), 1e-10);
        end

        function preservesEarthquakePairsAndUnits(testCase, scale)
            % Reverse the earthquakes with their timescales and rescale the input units.
            [time, origins, slept, stdSlept] = syntheticSeries();
            eqTimescales = days([300, 90]);
            [step, stepStd, relax, relaxStd, stepRelaxCov] = ulmo.seismic.slept2seismic( ...
                slept, time, origins, stdSlept(:, 1), RelaxationTimescales = eqTimescales);
            [newStep, newStepStd, newRelax, newRelaxStd, newStepRelaxCov] = ulmo.seismic.slept2seismic( ...
                scale * slept, time, fliplr(origins), abs(scale) * stdSlept(:, 1), ...
                RelaxationTimescales = fliplr(eqTimescales));
            testCase.verifyEqual(newStep, scale * flipud(step), AbsTol = 1e-8);
            testCase.verifyEqual(newStepStd, abs(scale) * flipud(stepStd), AbsTol = 1e-8);
            testCase.verifyEqual(newRelax, scale * flipud(relax), AbsTol = 1e-8);
            testCase.verifyEqual(newRelaxStd, abs(scale) * flipud(relaxStd), AbsTol = 1e-8);
            testCase.verifyEqual(newStepRelaxCov, scale^2 * flipud(stepRelaxCov), RelTol = 1e-9);
        end

        function preservesDateOrientation(testCase)
            [time, origins, slept, stdSlept] = syntheticSeries();
            fitRange = time([9, end - 7]).';
            [expectedStep, expectedStepStd] = ulmo.seismic.slept2seismic(slept, time, origins, stdSlept, FitRange = fitRange);
            % Date orientation must not change earthquake or mode ordering.
            [step, stepStd] = ulmo.seismic.slept2seismic(slept, time.', origins.', stdSlept, FitRange = fitRange);
            testCase.verifyEqual(step, expectedStep, AbsTol = 1e-10);
            testCase.verifyEqual(stepStd, expectedStepStd, AbsTol = 1e-10);
        end

        function recoversSignedIncrementalFields(testCase, nEqs, nModes, scale)
            [time, origins, ~, ~, signal, amplitudes] = syntheticSeries();

            origins = origins(1:nEqs);
            amplitudes = amplitudes(1:nEqs, 1:nModes);
            slept = scale * (signal(:, 1:nModes) + double(time >= origins) * amplitudes);
            [step, stepStd] = ulmo.seismic.slept2seismic(slept, time, origins);
            testCase.verifySize(step, [nEqs, nModes]);
            testCase.verifySize(stepStd, [nEqs, nModes]);
            testCase.verifyEqual(step, scale * amplitudes, AbsTol = 1e-8);
            testCase.verifyLessThan(max(stepStd, [], 'all'), 1e-8);
        end

        function defaultsMatchExplicitFit(testCase)
            [time, origins, slept] = syntheticSeries();
            [step, stepStd, relax, relaxStd, stepRelaxCov] = ...
                ulmo.seismic.slept2seismic(slept, time, origins);
            [~, ~, ~, ~, ~, ~, expectedStep, expectedStepStd] = fittimeseries( ...
                time, slept, [], 2, years([1, 0.5]), StepTimes = origins);
            testCase.verifyEqual(step, expectedStep);
            testCase.verifyEqual(stepStd, expectedStepStd);
            testCase.verifyEqual(relax, zeros(size(expectedStep)));
            testCase.verifyEqual(relaxStd, zeros(size(expectedStep)));
            testCase.verifyEqual(stepRelaxCov, zeros(size(expectedStep)));
            [unweightedStep, unweightedStepStd] = ulmo.seismic.slept2seismic(slept, time, origins, []);
            testCase.verifyEqual(unweightedStep, step);
            testCase.verifyEqual(unweightedStepStd, stepStd);
        end

        function averagesStepsWithoutRelaxation(testCase)
            % An earthquake halfway through an epoch contributes half its step.
            [time, origins, ~, ~, backgroundSignal, stepAmp] = syntheticSeries();
            timeBound = [time - days(5), time + days(5)];
            stepFun = double(time > origins) + 0.5 * (time == origins);
            slept = backgroundSignal + stepFun * stepAmp;
            [step, ~, relax, relaxStd, stepRelaxCov] = ulmo.seismic.slept2seismic( ...
                slept, time, origins, TimeBounds = timeBound, RelaxationTimescales = []);
            testCase.verifyEqual(step, stepAmp, AbsTol = 1e-10);
            testCase.verifyEqual(relax, zeros(size(stepAmp)));
            testCase.verifyEqual(relaxStd, zeros(size(stepAmp)));
            testCase.verifyEqual(stepRelaxCov, zeros(size(stepAmp)));
        end

        function preservesModeOrderAndUnits(testCase)
            [time, origins, slept, stdSlept] = syntheticSeries();
            [expectedStep, expectedStepStd] = ulmo.seismic.slept2seismic(slept, time, origins, stdSlept);
            order = [3, 1, 2];
            scaleFactors = [-1000, 0.01, 2];
            [step, stepStd] = ulmo.seismic.slept2seismic(slept(:, order) .* scaleFactors, ...
                time, origins, stdSlept(:, order) .* abs(scaleFactors));
            testCase.verifyEqual(step, expectedStep(:, order) .* scaleFactors, AbsTol = 1e-8);
            testCase.verifyEqual(stepStd, expectedStepStd(:, order) .* abs(scaleFactors), AbsTol = 1e-8);
        end

        function fitsEarthquakesJointly(testCase)
            [time, origins, slept] = syntheticSeries();
            [joint, jointStd] = ulmo.seismic.slept2seismic(slept, time, origins);
            [reversed, reversedStd] = ulmo.seismic.slept2seismic(slept, time, fliplr(origins));
            testCase.verifyEqual(reversed, flipud(joint), AbsTol = 1e-10);
            testCase.verifyEqual(reversedStd, flipud(jointStd), AbsTol = 1e-10);
            independent = ulmo.seismic.slept2seismic(slept, time, origins(1));
            testCase.verifyGreaterThan(norm(independent - joint(1, :)), 0.1);
        end

        function rejectsNumericTimeInputs(testCase)
            % Serial dates need explicit conversion before fitting.
            [time, origins, slept] = syntheticSeries();
            serialTime = datenum(time); %#ok<DATNM>
            serialOrigins = datenum(origins); %#ok<DATNM>
            id = 'MATLAB:validation:UnableToConvert';
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, serialTime, origins), id);
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, time, serialOrigins), id);
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, time, origins, ...
                FitRange = serialTime([1, end])), id);
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, time, origins, ...
                TimeBounds = [serialTime - 1, serialTime + 1]), 'ULMO:mustBeTimeBounds:InvalidTimeBounds');
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, time, origins, ...
                Periods = 1), 'fittimeseries:InvalidPeriods');
        end

        function rejectsNonTimeFirstInputs(testCase)
            [time, origins, slept, stdSlept] = syntheticSeries();
            identifier = 'ULMO:slept2seismic:SizeMismatch';
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept.', time, origins), identifier);
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, time, origins, stdSlept.'), identifier);
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, time, origins, stdSlept(:, 1).'), identifier);
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, time, origins, stdSlept(:, 1:2)), identifier);
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, time(1:end - 1), origins), identifier);
        end

        function inheritsTimescaleValidation(testCase)
            % Two earthquakes require one shared duration or two finite positive durations.
            [time, origins, slept] = syntheticSeries();
            for timescale = {days([10, 20, 30]), days(0), days(-1), days(NaN), days(Inf), 10}
                testCase.verifyError(@() ulmo.seismic.slept2seismic( ...
                    slept, time, origins, RelaxationTimescales = timescale{1}), ...
                    'ULMO:fittimeseries:InvalidRelaxationTimescales');
            end
        end

        function inheritsOriginValidation(testCase)
            [time, origins, slept] = syntheticSeries();
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, time, [origins(1), origins(1)]), ...
                'ULMO:fittimeseries:InvalidStepTimes');
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, time, NaT), ...
                'ULMO:fittimeseries:InvalidStepTimes');
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, time, time(1)), ...
                'ULMO:fittimeseries:RankDeficient');
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, time, time(end) + days(1)), ...
                'ULMO:fittimeseries:RankDeficient');
        end

        function inheritsSelectionAndWeightValidation(testCase)
            [time, origins, slept, stdSlept] = syntheticSeries();
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, time, origins, ...
                FitRange = [origins(1), time(end)]), 'ULMO:fittimeseries:RankDeficient');
            slept(time < origins(1), 2) = NaN;
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, time, origins), ...
                'ULMO:fittimeseries:RankDeficient');
            stdSlept(1) = 0;
            testCase.verifyError(@() ulmo.seismic.slept2seismic(slept, time, origins, stdSlept), ...
                'ULMO:fittimeseries:InvalidSigma');
        end

    end

end

function [time, origins, slept, stdSlept, background, amplitudes] = syntheticSeries()
time = datetime(2003, 1, 1) + days((0:15:2190)');
t = years(time - time(1));

origins = time([99, 50]).';
amplitudes = [4, -3, 0.5; -2, 6, -1];
background = [2 + 3 * t + 0.2 * t .^ 2, ...
    -1 + 0.5 * t - 0.1 * t .^ 2, 4 - 0.7 * t + 0.05 * t .^ 2] ...
    + cos(2 * pi * t) * [1, 2, -1] + sin(2 * pi * t) * [2, -1, 3] ...
    + cos(4 * pi * t) * [-1, 0.2, 0.7] + sin(4 * pi * t) * [0.5, 1, -2];
slept = background + double(time >= origins) * amplitudes ...
    + [0.02 * sin(5 * t), 0.03 * cos(3 * t), 0.01 * sin(7 * t)];
stdSlept = [1 + 0.1 * t, 2 - 0.1 * t, 0.5 + 0.05 * t];
end

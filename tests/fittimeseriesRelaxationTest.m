%% FITTIMESERIESRELAXATIONTEST - Checks relaxation fits and joint event covariance.
classdef fittimeseriesRelaxationTest < matlab.unittest.TestCase
    properties (TestParameter)
        weighted = {false, true}
        startYear = {0, 2002}
        useBounds = {false, true}
        reconstruction = {"includeharmonics", "omitharmonics", "onlyharmonics"}
        timeType = {"duration", "datetime"}
    end

    methods (TestClassSetup)
        function addUlmoPath(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
        end
    end

    methods (Test)
        function agreesWithJointQR(testCase, weighted, useBounds, reconstruction)
            % Check unsorted steps, a relaxation without a step and two
            % timescales at one step. Use distinct missing rows per series.
            t = (0:0.125:12).';
            stepTimes = [7.03125, 3];
            onsets = [3, 5.5, 3];
            timescales = [1.75, 0.75, 0.3125];
            bounds = [];
            if useBounds
                % Asymmetric epochs distinguish the timestamps from the midpoints.
                bounds = [t - 0.046875, t + 0.0625];
            end
            events = referenceEvents(t, bounds, stepTimes, onsets, timescales);
            design = [ones(size(t)), t, cos(pi * t), sin(pi * t), events];
            amplitudes = [2, -1; 0.3, 0.5; 1, 3; -2, 0.1; 4, -3; ...
                -1, 2; 0.5, -0.75; -2, 1; 3, 0.25];
            x = design * amplitudes + 0.02 * [cos(5 * t), sin(8 * t)];
            x([20, 53], 1) = NaN;
            x(19, 2) = Inf;
            sigma = [];
            if weighted
                sigma = [0.5 + t / 10, 1.6 - t / 10];
                sigma(56, 2) = NaN;
            end

            [poly, harmon, fitted, ~, ~, ~, step, stepStd, relax, relaxStd, eventCov] = ...
                fittimeseries(years(t.'), x.', sigma.', 1, years(2), ...
                StepTimes = years(stepTimes.'), RelaxationTimes = years(onsets.'), ...
                RelaxationTimescales = years(timescales.'), TimeBounds = years(bounds), ...
                FitRange = years([0.5, 11]), Reconstruction = reconstruction);

            testCase.verifySize(fitted, size(x.'));
            testCase.verifySize(relax, [3, 2]);
            testCase.verifySize(relaxStd, [3, 2]);
            testCase.verifySize(eventCov, [5, 5, 2]);
            switch reconstruction
                case "includeharmonics"
                    columns = 1:9;
                case "omitharmonics"
                    columns = [1, 2, 5:9];
                case "onlyharmonics"
                    columns = 3:4;
            end

            for iSeries = 1:2
                valid = t >= 0.5 & t <= 11 & isfinite(x(:, iSeries));
                if weighted
                    valid = valid & isfinite(sigma(:, iSeries));
                end
                A = design(valid, :);
                y = x(valid, iSeries);
                if weighted
                    A = A ./ sigma(valid, iSeries);
                    y = y ./ sigma(valid, iSeries);
                end

                % Pivot the unscaled design and restore the original column order.
                [Q, R, P] = qr(A, "econ");
                beta = P * (R \ (Q.' * y));
                variance = norm(y - A * beta)^2 / (numel(y) - numel(beta));
                covariance = variance * P * (R \ (R.' \ P.'));
                expectedCov = covariance(5:end, 5:end);
                testCase.verifyEqual([poly(:, iSeries); harmon(1, :, iSeries).'], ...
                    beta(1:4), AbsTol = 1e-10);
                testCase.verifyEqual([step(:, iSeries); relax(:, iSeries)], ...
                    beta(5:end), AbsTol = 1e-10);
                testCase.verifyEqual([stepStd(:, iSeries); relaxStd(:, iSeries)], ...
                    sqrt(diag(expectedCov)), AbsTol = 1e-11);
                testCase.verifyEqual(eventCov(:, :, iSeries), expectedCov, AbsTol = 1e-11);
                % Reconstruct even the missing rows and times outside FitRange.
                testCase.verifyEqual(fitted(iSeries, :).', ...
                    design(:, columns) * beta(columns), AbsTol = 1e-10);
            end
        end

        function recoversRelaxationsWithoutSteps(testCase, timeType, useBounds)
            % A shared timescale spans two days on both time axes.
            u = (0:0.25:12).';
            onsets = [6, 2];
            bounds = [];
            if useBounds
                bounds = [u - 0.125, u + 0.125];
            end
            growth = referenceEvents(u, bounds, [], onsets, 2);
            amplitudes = [3, -2, 1; -1, 4, 0.5];
            x = 2 + growth * amplitudes;
            t = days(u);
            onsets = days(onsets);
            bounds = days(bounds);
            if timeType == "datetime"
                origin = datetime(2020, 2, 25, 'TimeZone', 'UTC');
                t = origin + t;
                onsets = origin + onsets;
                bounds = origin + bounds;
            end

            [~, ~, fitted, ~, ~, ~, step, stepStd, relax, relaxStd, eventCov] = ...
                fittimeseries(t, x, [], 0, [], ...
                RelaxationTimes = onsets, RelaxationTimescales = days(2), TimeBounds = bounds);
            testCase.verifySize(step, [0, 3]);
            testCase.verifySize(stepStd, [0, 3]);
            testCase.verifySize(eventCov, [2, 2, 3]);
            testCase.verifyEqual(relax, amplitudes, AbsTol = 1e-11);
            testCase.verifyEqual(fitted, x, AbsTol = 1e-11);
            testCase.verifyLessThan(max(relaxStd, [], 'all'), 1e-11);
        end

        function averagesStepsWithoutRelaxations(testCase)
            % Keep descending observation order. The epoch at onset contains half the step.
            t = (10:-1:0).';
            x = 1 + 4 * double(t > 4) + 2 * double(t == 4);
            [~, ~, fitted, ~, ~, ~, step, ~, relax, relaxStd, eventCov] = ...
                fittimeseries(days(t), x, [], 0, [], StepTimes = days(4), TimeBounds = days([t - 0.5, t + 0.5]));
            testCase.verifyEqual(step, 4, AbsTol = 1e-12);
            testCase.verifyEqual(fitted, x, AbsTol = 1e-12);
            testCase.verifySize(relax, [0, 1]);
            testCase.verifySize(relaxStd, [0, 1]);
            testCase.verifySize(eventCov, [1, 1]);
        end

        function samplesEventsForEmptyBounds(testCase)
            % Empty bounds give the same point samples as omitted bounds.
            t = (0:10).';
            x = 1 + double(t >= 4) + sin(t);
            args = {'StepTimes', days(4), 'RelaxationTimes', days(2), 'RelaxationTimescales', days(3)};
            expected = cell(1, 11);
            actual = cell(1, 11);
            [expected{:}] = fittimeseries(days(t), x, [], 0, [], args{:});
            for bounds = {[], NaT(0, 2), days(zeros(0, 2))}
                [actual{:}] = fittimeseries(days(t), x, [], 0, [], args{:}, TimeBounds = bounds{1});
                testCase.verifyEqual(actual, expected);
            end
        end

        function preservesEmptyEventDimensions(testCase)
            % Explicit empty options preserve the first eight outputs.
            t = (0:10).';
            x = [t, 2 - t];
            original = cell(1, 8);
            actual = cell(1, 11);
            [original{:}] = fittimeseries(days(t), x, [], 1);
            [actual{:}] = fittimeseries(days(t), x, [], 1, [], ...
                RelaxationTimes = [], RelaxationTimescales = [], TimeBounds = []);
            testCase.verifyEqual(actual(1:8), original);
            testCase.verifySize(actual{9}, [0, 2]);
            testCase.verifySize(actual{10}, [0, 2]);
            testCase.verifySize(actual{11}, [0, 0, 2]);
        end

        function countsEveryRelaxation(testCase)
            % The second series retains exactly as many rows as parameters.
            t = (0:5).';
            x = [t, t];
            x(end, 2) = NaN;
            testCase.verifyError(@() fittimeseries(days(t), x, [], 1, [], StepTimes = days(2), ...
                RelaxationTimes = days([1, 2]), RelaxationTimescales = days([1, 2])), ...
                'ULMO:fittimeseries:InsufficientData');
        end

        function rejectsAliasedHarmonics(testCase, weighted, startYear)
            % Only the second series is sampled quarterly. Its semiannual
            % sine must vanish for both small and large elapsed times.
            month = (0:240).';
            elapsed = month / 12;
            t = years(startYear + elapsed);
            onset = years(startYear + 8);
            x = [sin(elapsed), cos(elapsed)];
            missing = mod(month, 3) ~= 0;
            sigma = [];
            if weighted
                sigma = [1 + elapsed / 20, 2 - elapsed / 20];
                sigma(missing, 2) = NaN;
            else
                x(missing, 2) = NaN;
            end

            id = 'ULMO:fittimeseries:RankDeficient';
            testCase.verifyError(@() fittimeseries(t, x, sigma, 1, years([1, 0.5])), id);
            testCase.verifyError(@() fittimeseries(t, x, sigma, 1, years([1, 0.5]), ...
                StepTimes = onset), id);
            testCase.verifyError(@() fittimeseries(t, x, sigma, 1, years([1, 0.5]), ...
                StepTimes = onset, RelaxationTimes = onset, RelaxationTimescales = years(2)), id);
        end

        function rejectsRankLossAfterSelection(testCase)
            % Removing all samples after onset leaves a zero relaxation column.
            t = (0:10).';
            x = [t, t];
            sigma = ones(size(x));
            sigma(t > 5, 2) = NaN;
            id = 'ULMO:fittimeseries:RankDeficient';
            testCase.verifyError(@() fittimeseries(days(t), x, sigma, 1, [], ...
                RelaxationTimes = days(5), RelaxationTimescales = days(2)), id);
            testCase.verifyError(@() fittimeseries(days(t), x, [], 1, [], FitRange = days([0, 5]), ...
                RelaxationTimes = days(5), RelaxationTimescales = days(2)), id);
            % After both onsets the two exponential responses differ only
            % by a scale and a constant, so the intercept makes them dependent.
            x(t < 4, 2) = NaN;
            testCase.verifyError(@() fittimeseries(days(t), x, [], 0, [], ...
                RelaxationTimes = days([1, 3]), RelaxationTimescales = days(2)), id);
        end

        function rejectsInvalidRelaxations(testCase)
            % Distinguish duplicate pairs from repeated onsets with different scales.
            t = (0:10).';
            fit = @(onsets, timescales) fittimeseries(days(t), t, [], 0, [], ...
                RelaxationTimes = onsets, RelaxationTimescales = timescales);
            duplicate = 'ULMO:fittimeseries:DuplicateRelaxation';
            testCase.verifyError(@() fit(days([2, 2]), days(1)), duplicate);
            testCase.verifyError(@() fit(days([2, 3, 2]), days([1, 4, 1])), duplicate);

            for onset = {days(NaN), days(Inf), 2 + 1i, 2, datetime(2000, 1, 1)}
                testCase.verifyError(@() fit(onset{1}, days(1)), 'ULMO:fittimeseries:InvalidRelaxationTimes');
            end
            invalidScale = 'ULMO:fittimeseries:InvalidRelaxationTimescales';
            for timescale = {[], days(0), days(-1), days(Inf), days(NaN), 1i, 1, days([1, 2, 3]), days([1, -1])}
                testCase.verifyError(@() fit(days([2, 3]), timescale{1}), invalidScale);
            end
            testCase.verifyError(@() fit([], days(2)), invalidScale);
        end

        function rejectsInvalidBounds(testCase)
            % Every observation needs two compatible bounds and a positive width.
            t = (0:10).';
            valid = days([t, t + 1]);
            invalid = 'ULMO:mustBeTimeBounds:InvalidTimeBounds';
            for bounds = {valid.', valid(2:end, :), days(valid), days([t, t]), days([t, t - 1]), ...
                    days([t, t + NaN]), days([t, t + Inf]), days(valid) + 1i}
                testCase.verifyError(@() fittimeseries(days(t), t, [], 0, [], ...
                    StepTimes = days(2), TimeBounds = bounds{1}), invalid);
            end
            % Validate bounds even when the fit does not evaluate any events.
            testCase.verifyError(@() fittimeseries(days(t), t, TimeBounds = valid(2:end, :)), invalid);
        end
    end
end

function events = referenceEvents(t, bounds, stepTimes, onsets, timescales)
% Evaluate the analytic antiderivatives at both ends of each epoch.
stepTimes = reshape(stepTimes, 1, []);
if isempty(bounds)
    step = double(t >= stepTimes);
    relax = 1 - exp(-max(t - onsets, 0) ./ timescales);
else
    a = bounds(:, 1);
    b = bounds(:, 2);
    step = (max(b - stepTimes, 0) - max(a - stepTimes, 0)) ./ (b - a);
    integralGrowth = @(u) u - timescales .* (1 - exp(-u ./ timescales));
    relax = (integralGrowth(max(b - onsets, 0)) - ...
        integralGrowth(max(a - onsets, 0))) ./ (b - a);
end
events = [step, relax];
end

%% FITTIMESERIESRELAXATIONTEST - Checks relaxation fits and joint event covariance.
classdef fittimeseriesRelaxationTest < matlab.unittest.TestCase
    properties (TestParameter)
        weighted = {false, true}
        startYear = {0, 2002}
        useBounds = {false, true}
        reconstruction = {"includeharmonics", "omitharmonics", "onlyharmonics"}
        timeType = {"numeric", "duration", "datetime"}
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
            % Check unsorted jumps, a relaxation without a jump and two
            % timescales at one jump. Use distinct missing rows per series.
            t = (0:0.125:12).';
            jumpTimes = [7.03125, 3];
            onsets = [3, 5.5, 3];
            tau = [1.75, 0.75, 0.3125];
            bounds = [];
            if useBounds
                % Asymmetric epochs distinguish the timestamps from the midpoints.
                bounds = [t - 0.046875, t + 0.0625];
            end
            events = referenceEvents(t, bounds, jumpTimes, onsets, tau);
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

            [poly, harmon, fitted, ~, ~, ~, jumps, jumpSigmas, relaxations, ...
                relaxationSigmas, eventCov] = fittimeseries(t.', x.', sigma.', 1, 2, ...
                JumpTimes = jumpTimes.', RelaxationTimes = onsets.', ...
                RelaxationTimeScales = tau.', TimeBounds = bounds, ...
                FitRange = [0.5, 11], Reconstruction = reconstruction);

            testCase.verifySize(fitted, size(x.'));
            testCase.verifySize(relaxations, [3, 2]);
            testCase.verifySize(relaxationSigmas, [3, 2]);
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
                testCase.verifyEqual([jumps(:, iSeries); relaxations(:, iSeries)], ...
                    beta(5:end), AbsTol = 1e-10);
                testCase.verifyEqual([jumpSigmas(:, iSeries); relaxationSigmas(:, iSeries)], ...
                    sqrt(diag(expectedCov)), AbsTol = 1e-11);
                testCase.verifyEqual(eventCov(:, :, iSeries), expectedCov, AbsTol = 1e-11);
                % Reconstruct even the missing rows and times outside FitRange.
                testCase.verifyEqual(fitted(iSeries, :).', ...
                    design(:, columns) * beta(columns), AbsTol = 1e-10);
            end
        end

        function recoversRelaxationsWithoutJumps(testCase, timeType, useBounds)
            % A shared timescale spans two days on all three time axes.
            u = (0:0.25:12).';
            onsets = [6, 2];
            bounds = [];
            if useBounds
                bounds = [u - 0.125, u + 0.125];
            end
            growth = referenceEvents(u, bounds, [], onsets, 2);
            amplitudes = [3, -2, 1; -1, 4, 0.5];
            x = 2 + growth * amplitudes;
            tau = 2;
            switch timeType
                case "numeric"
                    t = u;
                case "duration"
                    t = days(u);
                    onsets = days(onsets);
                    bounds = days(bounds);
                    tau = days(2);
                case "datetime"
                    origin = datetime(2020, 2, 25, 'TimeZone', 'UTC');
                    t = origin + days(u);
                    onsets = origin + days(onsets);
                    bounds = origin + days(bounds);
                    tau = days(2);
            end

            [~, ~, fitted, ~, ~, ~, jumps, jumpSigmas, relaxations, ...
                relaxationSigmas, eventCov] = fittimeseries(t, x, [], 0, [], ...
                RelaxationTimes = onsets, RelaxationTimeScales = tau, TimeBounds = bounds);
            testCase.verifySize(jumps, [0, 3]);
            testCase.verifySize(jumpSigmas, [0, 3]);
            testCase.verifySize(eventCov, [2, 2, 3]);
            testCase.verifyEqual(relaxations, amplitudes, AbsTol = 1e-11);
            testCase.verifyEqual(fitted, x, AbsTol = 1e-11);
            testCase.verifyLessThan(max(relaxationSigmas, [], 'all'), 1e-11);
        end

        function averagesJumpsWithoutRelaxations(testCase)
            % Keep descending observation order. The epoch at onset contains half the step.
            t = (10:-1:0).';
            x = 1 + 4 * double(t > 4) + 2 * double(t == 4);
            [~, ~, fitted, ~, ~, ~, jump, ~, rel, relSigma, eventCov] = ...
                fittimeseries(t, x, [], 0, [], JumpTimes = 4, TimeBounds = [t - 0.5, t + 0.5]);
            testCase.verifyEqual(jump, 4, AbsTol = 1e-12);
            testCase.verifyEqual(fitted, x, AbsTol = 1e-12);
            testCase.verifySize(rel, [0, 1]);
            testCase.verifySize(relSigma, [0, 1]);
            testCase.verifySize(eventCov, [1, 1]);
        end

        function samplesEventsForEmptyBounds(testCase)
            % Empty bounds give the same point samples as omitted bounds.
            t = (0:10).';
            x = 1 + double(t >= 4) + sin(t);
            args = {'JumpTimes', 4, 'RelaxationTimes', 2, 'RelaxationTimeScales', 3};
            expected = cell(1, 11);
            actual = cell(1, 11);
            [expected{:}] = fittimeseries(t, x, [], 0, [], args{:});
            for bounds = {[], NaT(0, 2), days(zeros(0, 2))}
                [actual{:}] = fittimeseries(t, x, [], 0, [], args{:}, TimeBounds = bounds{1});
                testCase.verifyEqual(actual, expected);
            end
        end

        function preservesEmptyEventDimensions(testCase)
            % Explicit empty options preserve the first eight outputs.
            t = (0:10).';
            x = [t, 2 - t];
            original = cell(1, 8);
            actual = cell(1, 11);
            [original{:}] = fittimeseries(t, x, [], 1);
            [actual{:}] = fittimeseries(t, x, [], 1, [], ...
                RelaxationTimes = [], RelaxationTimeScales = [], TimeBounds = []);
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
            testCase.verifyError(@() fittimeseries(t, x, [], 1, [], JumpTimes = 2, ...
                RelaxationTimes = [1, 2], RelaxationTimeScales = [1, 2]), ...
                'ULMO:fittimeseries:InsufficientData');
        end

        function rejectsAliasedHarmonics(testCase, weighted, startYear)
            % Only the second series is sampled quarterly. Its semiannual
            % sine must vanish for both elapsed years and decimal years.
            month = (0:240).';
            elapsed = month / 12;
            t = startYear + elapsed;
            onset = startYear + 8;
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
            testCase.verifyError(@() fittimeseries(t, x, sigma, 1, [1, 0.5]), id);
            testCase.verifyError(@() fittimeseries(t, x, sigma, 1, [1, 0.5], ...
                JumpTimes = onset), id);
            testCase.verifyError(@() fittimeseries(t, x, sigma, 1, [1, 0.5], ...
                JumpTimes = onset, RelaxationTimes = onset, RelaxationTimeScales = 2), id);
        end

        function rejectsRankLossAfterSelection(testCase)
            % Removing all samples after onset leaves a zero relaxation column.
            t = (0:10).';
            x = [t, t];
            sigma = ones(size(x));
            sigma(t > 5, 2) = NaN;
            id = 'ULMO:fittimeseries:RankDeficient';
            testCase.verifyError(@() fittimeseries(t, x, sigma, 1, [], ...
                RelaxationTimes = 5, RelaxationTimeScales = 2), id);
            testCase.verifyError(@() fittimeseries(t, x, [], 1, [], FitRange = [0, 5], ...
                RelaxationTimes = 5, RelaxationTimeScales = 2), id);
            % After both onsets the two exponential responses differ only
            % by a scale and a constant, so the intercept makes them dependent.
            x(t < 4, 2) = NaN;
            testCase.verifyError(@() fittimeseries(t, x, [], 0, [], ...
                RelaxationTimes = [1, 3], RelaxationTimeScales = 2), id);
        end

        function rejectsInvalidRelaxations(testCase)
            % Distinguish duplicate pairs from repeated onsets with different scales.
            t = (0:10).';
            fit = @(onsets, tau) fittimeseries(t, t, [], 0, [], ...
                RelaxationTimes = onsets, RelaxationTimeScales = tau);
            duplicate = 'ULMO:fittimeseries:DuplicateRelaxation';
            testCase.verifyError(@() fit([2, 2], 1), duplicate);
            testCase.verifyError(@() fit([2, 3, 2], [1, 4, 1]), duplicate);

            for onset = {NaN, Inf, 2 + 1i, days(2)}
                testCase.verifyError(@() fit(onset{1}, 1), 'ULMO:fittimeseries:InvalidRelaxationTimes');
            end
            invalidScale = 'ULMO:fittimeseries:InvalidRelaxationTimeScales';
            for tau = {[], 0, -1, Inf, NaN, 1i, days(1), [1, 2, 3], [1, -1]}
                testCase.verifyError(@() fit([2, 3], tau{1}), invalidScale);
            end
            testCase.verifyError(@() fit([], 2), invalidScale);
            testCase.verifyError(@() fittimeseries(days(t), t, [], 0, [], ...
                RelaxationTimes = days(2), RelaxationTimeScales = 1), invalidScale);
            testCase.verifyError(@() fittimeseries(days(t), t, [], 0, [], ...
                RelaxationTimes = days(2), RelaxationTimeScales = days(NaN)), invalidScale);
        end

        function rejectsInvalidBounds(testCase)
            % Every observation needs two compatible bounds and a positive width.
            t = (0:10).';
            valid = [t, t + 1];
            invalid = 'ULMO:mustBeTimeBounds:InvalidTimeBounds';
            for bounds = {valid.', valid(2:end, :), days(valid), [t, t], [t, t - 1], ...
                    [t, t + NaN], [t, t + Inf], valid + 1i}
                testCase.verifyError(@() fittimeseries(t, t, [], 0, [], ...
                    JumpTimes = 2, TimeBounds = bounds{1}), invalid);
            end
            % Validate bounds even when the fit does not evaluate any events.
            testCase.verifyError(@() fittimeseries(t, t, TimeBounds = valid(2:end, :)), invalid);
        end
    end
end

function events = referenceEvents(t, bounds, jumps, onsets, tau)
% Evaluate the analytic antiderivatives at both ends of each epoch.
jumps = reshape(jumps, 1, []);
if isempty(bounds)
    step = double(t >= jumps);
    growth = 1 - exp(-max(t - onsets, 0) ./ tau);
else
    a = bounds(:, 1);
    b = bounds(:, 2);
    step = (max(b - jumps, 0) - max(a - jumps, 0)) ./ (b - a);
    integralGrowth = @(u) u - tau .* (1 - exp(-u ./ tau));
    growth = (integralGrowth(max(b - onsets, 0)) - ...
        integralGrowth(max(a - onsets, 0))) ./ (b - a);
end
events = [step, growth];
end

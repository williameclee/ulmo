function tests = averageDerivativeMatrixTest
    tests = functiontests(localfunctions);
end

function setupOnce(tc)
    root = fileparts(fileparts(mfilename('fullpath')));
    tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));
    tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'aux')));
    tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
end

function testAnalyticCubicAndShortInterval(tc)
    tc.verifyEqual(averagederivativematrix(3, [1, 3]), ...
        [1, 2, 13/3, 10; 0, 1, 4, 13; 0, 0, 2, 12; 0, 0, 0, 6], AbsTol = 1e-12);
    tc.verifyEqual(averagederivativematrix(0, [-3, 5]), 1);
    tc.verifyEqual(averagederivativematrix(2, [2, 2 + eps(2)]), ...
        [1, 2, 4; 0, 1, 4; 0, 0, 2], AbsTol = 1e-14);
    tc.verifyError(@() averagederivativematrix(2, [1, 1]), ...
    'ULMO:averagederivativematrix:InvalidRange');
    tc.verifyError(@() averagederivativematrix(2, [2, 1]), ...
    'ULMO:averagederivativematrix:InvalidRange');
end

function testPolynomialOutputsAgainstQR(tc)
    % Check both polynomial formats against independent fits for each series.
    t = linspace(0, 6, 80)';
    G = [ones(size(t)), t, t .^ 2, cos(2 * pi * t), sin(2 * pi * t)];
    x = [G * [2; 3; .2; 1; 2] + .1 * sin(5 * t), G * [-1; .5; - .1; 2; 1] + .2 * cos(3 * t)];
    sigma = [1 + .1 * t, 2 - .1 * t];

    % On [1, 4], the means of t and t^2 are 2.5 and 7. The rows give
    % the mean level, trend and acceleration of a quadratic.
    A = [1, 2.5, 7; 0, 1, 5; 0, 0, 2];
    for weighted = [false, true]
        errors = [];
        if weighted
            errors = sigma;
        end
        [raw, ~, ~, rawSigmas, ~, rawCov] = fittimeseries(years(t), x, errors, 2, years(1));
        [avg, ~, ~, avgSigmas, ~, avgCov] = fittimeseries(years(t), x, errors, 2, years(1), ...
            PolynomialFormat = 'average-derivatives', AverageRange = years([1, 4]));

        for iSeries = 1:size(x, 2)
            X = G;
            y = x(:, iSeries);
            if weighted
                X = X ./ sigma(:, iSeries);
                y = y ./ sigma(:, iSeries);
            end
            [Q, R] = qr(X, 0);
            beta = R \ (Q' * y);
            variance = sum((y - X * beta) .^ 2) / (size(X, 1) - size(X, 2));
            inverseR = R \ eye(size(R));
            C = variance * (inverseR(1:3, :) * inverseR(1:3, :)');

            tc.verifyEqual(raw(:, iSeries), beta(1:3), AbsTol = 1e-10);
            tc.verifyEqual(avg(:, iSeries), A * beta(1:3), AbsTol = 1e-10);
            tc.verifyEqual(rawCov(:, :, iSeries), C, AbsTol = 1e-10);
            tc.verifyEqual(avgCov(:, :, iSeries), A * C * A', AbsTol = 1e-10);
            tc.verifyEqual(rawSigmas(:, iSeries), sqrt(diag(rawCov(:, :, iSeries))), AbsTol = 1e-10);
            tc.verifyEqual(avgSigmas(:, iSeries), sqrt(diag(avgCov(:, :, iSeries))), AbsTol = 1e-10);
        end
    end
end

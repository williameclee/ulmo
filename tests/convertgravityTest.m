%% CONVERTGRAVITYTEST - Checks degree, order and coefficient scaling in both time layouts.
%
% Created by
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

classdef convertgravityTest < matlab.unittest.TestCase
    properties (Constant)
        Radius = 6378136.3
        LoveNumbers = [0; 0.021; -0.3]
    end

    properties (TestParameter)
        epochCount = {1, 2}
        target = {"POT", "GRAV"}
    end

    methods (TestClassSetup)
        function configure(testCase)
            import matlab.unittest.fixtures.EnvironmentVariableFixture
            import matlab.unittest.fixtures.PathFixture
            import matlab.unittest.fixtures.TemporaryFolderFixture

            repo = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(PathFixture(repo));
            testCase.applyFixture(PathFixture(fullfile(repo, 'aux')));
            testCase.assertEqual(which('convertgravity'), fullfile(repo, 'aux', 'convertgravity.m'));

            temp = testCase.applyFixture(TemporaryFolderFixture);
            testCase.applyFixture(EnvironmentVariableFixture('IFILES', temp.Folder));
            folder = fullfile(temp.Folder, 'LOVENUMS');
            mkdir(folder);
            loadinggravitationalpotential = testCase.LoveNumbers;
            save(fullfile(folder, 'lovenumbers-ISSM.mat'), 'loadinggravitationalpotential');
        end
    end

    methods (Test)
        function stokesToGeoid(testCase, epochCount)
            % Only the cosine and sine coefficients acquire the radius factor.
            input = sampleField(epochCount);
            expected = input(:, 3:4, :) .* testCase.Radius;
            testCase.verifyConversion(input, "GRAV", "POT", expected);
        end

        function geoidToStokes(testCase, epochCount)
            % Check division independently of the forward conversion.
            input = sampleField(epochCount);
            expected = input(:, 3:4, :) ./ testCase.Radius;
            testCase.verifyConversion(input, "POT", "GRAV", expected);
        end

        function stokesToLoad(testCase, epochCount)
            % The intermediate geoid must retain the degrees used for Love numbers.
            input = sampleField(epochCount);
            degree = input(:, 1, 1);
            factor = testCase.Radius * 5517 / 3 .* (2 * degree + 1) ./ ...
                (1 + testCase.LoveNumbers(degree + 1));
            testCase.verifyConversion(input, "GRAV", "SD", input(:, 3:4, :) .* factor);
        end

        function loadToGeoidOrStokes(testCase, epochCount, target)
            % Apply one factor per degree to both coefficients in every epoch.
            input = sampleField(epochCount);
            degree = input(:, 1, 1);
            factor = 3 ./ (5517 * (2 * degree + 1)) .* (1 + testCase.LoveNumbers(degree + 1));
            if target == "GRAV"
                factor = factor / testCase.Radius;
            end
            testCase.verifyConversion(input, "SD", target, input(:, 3:4, :) .* factor);
        end

        function traditionalRoundTrip(testCase)
            % A round trip preserves the labels exactly and recovers both coefficients.
            input = sampleField(2);
            options = {"TimeDim", "traditional", "EquatorRadius", testCase.Radius, ...
                "GravityParam", 3.986004415e14};
            geoid = convertgravity(input, "GRAV", "POT", options{:});
            actual = convertgravity(geoid, "POT", "GRAV", options{:});
            testCase.verifyEqual(actual(:, 1:2, :), input(:, 1:2, :));
            testCase.verifyEqual(actual(:, 3:4, :), input(:, 3:4, :), RelTol = 1e-14);
        end
    end

    methods (Access = private)
        function verifyConversion(testCase, input, source, target, expected)
            options = {"EquatorRadius", testCase.Radius, "GravityParam", 3.986004415e14};
            traditional = convertgravity(input, source, target, options{:}, TimeDim = "traditional");
            timeFirst = convertgravity(permute(input, [3, 1, 2]), source, target, ...
                options{:}, TimeDim = "timefirst");
            reference = permute(timeFirst, [2, 3, 1]);

            testCase.verifyEqual(traditional(:, 1:2, :), input(:, 1:2, :));
            testCase.verifyEqual(reference(:, 1:2, :), input(:, 1:2, :));
            testCase.verifyEqual(traditional(:, 3:4, :), expected, RelTol = 1e-14);
            testCase.verifyEqual(traditional(:, 3:4, :), reference(:, 3:4, :), RelTol = 1e-14);
        end
    end
end

function field = sampleField(epochCount)
field = repmat([0 0 1 0; 1 0 -2 0; 1 1 3 4; 2 0 5 0; 2 1 6 -7; 2 2 -8 9], 1, 1, epochCount);
field(:, 3:4, :) = field(:, 3:4, :) .* reshape(1:epochCount, 1, 1, []);
end

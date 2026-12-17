%% INTERPTEMPORALTEST - Tests interpolation methods and sparse time series.
%
% Created by
%   2026/11/21, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

classdef interptemporalTest < matlab.unittest.TestCase

    properties (TestParameter)
        Method = {'pchip', 'spline', 'makima'};
    end

    methods (Test)

        function rejectsInvalidMethodForEmptyRange(testCase)
            dates = datetime(2020, 1, 1:3);
            mesh = reshape(1:3, 1, 1, []);
            limits = datetime(2020, 2, 1:2);
            testCase.verifyError(@() interptemporal(dates, mesh, days(1), "invalid", ...
                TimeRange = limits), 'MATLAB:unrecognizedStringChoice');
            % Both nearest and next start with this prefix.
            testCase.verifyError(@() interptemporal(dates, mesh, days(1), "ne", ...
                TimeRange = limits), 'MATLAB:ambiguousStringChoice');
        end

        function normalisesMethodBeforeHandlingSparseSeries(testCase)
            % A mixed-case prefix must select the same sparse handling as pchip.
            dates = datetime(2020, 1, [1; 3; 5]);
            mesh = reshape([8; NaN; NaN], 1, 1, []);
            values = interptemporal(dates, mesh, days(3), "PcH", BeQuiet = true);
            testCase.verifyEqual(reshape(values, 1, []), [8, NaN]);
        end

        function nonlinearInterpolationPreservesSparseSeries(testCase, Method)
            % A fully missing series and a single observation share the grid
            % with a series that can be interpolated.
            dates = datetime(2020, 1, [1; 3; 5]);
            mesh = reshape([0, NaN, NaN; 2, NaN, 8; 4, NaN, NaN]', 1, 3, []);
            [values, labels] = interptemporal(dates, mesh, days(1), Method, BeQuiet = true);

            testCase.verifyEqual(labels(:), dates(1) + days((0:4)'));
            testCase.verifyEqual(reshape(values, 3, []), ...
                [0, 1, 2, 3, 4; NaN, NaN, NaN, NaN, NaN; NaN, NaN, 8, NaN, NaN], AbsTol = 1e-12);
        end

        function nonlinearInterpolationHandlesOnlySparseSeries(testCase, Method)
            % The grid can contain no series with enough samples to interpolate.
            dates = datetime(2020, 1, [1; 3; 5]);
            mesh = reshape([NaN; 8; NaN], 1, 1, []);
            values = interptemporal(dates, mesh, days(1), Method, BeQuiet = true);
            testCase.verifyEqual(reshape(values, 1, []), [NaN, NaN, 8, NaN, NaN]);
        end

    end

end

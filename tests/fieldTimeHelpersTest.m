%% FIELDTIMEHELPERSTEST - Tests temporal field processing and projection cache tokens.
% Covers argument validation, independent fields, native timestamps,
% epoch selection, interpolation, averaging and cache tokens.
%
% Syntax
%   results = runtests('tests/fieldTimeHelpersTest.m')
%
% Created by
%   2026/11/07, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

classdef fieldTimeHelpersTest < matlab.unittest.TestCase
    methods (Test)
        function normalisationKeepsProjectionTokens(t)
            [step, method, useMean, token] = normalisetimeconfig(0.5, 'LINEAR');
            t.verifyEqual(step, hours(12)); t.verifyEqual(method, "linear");
            t.verifyFalse(useMean); t.verifyEqual(token, 'T43200s_linear');
            [step, ~, useMean, token] = normalisetimeconfig('GRACE', 'pchip');
            t.verifyEqual(step, "grace"); t.verifyTrue(useMean); t.verifyEqual(token, 'Tgrace');
            [~, ~, useMean, token] = normalisetimeconfig([], 'mean');
            t.verifyFalse(useMean); t.verifyEqual(token, 'Tnative');
            [step, ~, useMean, token] = normalisetimeconfig("", 'mean');
            t.verifyEqual(step, []);
            t.verifyFalse(useMean); t.verifyEqual(token, 'Tnative');
            [~, ~, useMean, token] = normalisetimeconfig('MIDMONTH', 'linear');
            t.verifyTrue(useMean); t.verifyEqual(token, 'Tmidmonth');
            [~, ~, ~, token] = normalisetimeconfig(seconds(1.25), "MEAN");
            t.verifyEqual(token, 'T1p25s_mean');
            [~, ~, ~, a] = normalisetimeconfig(days(1), 'linear');
            [~, ~, ~, b] = normalisetimeconfig(seconds(86400 +1e-7), 'linear');
            t.verifyNotEqual(a, b);
            [~, ~, ~, b] = normalisetimeconfig(days(1), 'mean');
            t.verifyNotEqual(a, b);
        end

        function requiresNamedTimeStepAndMethod(t)
            % Explicit native sampling still requires both options.
            time = datetime(2020, 1, 1);
            t.verifyError(@() processfieldtime(time, 1, Method = "mean"), ...
                'ULMO:processfieldtime:MissingTimeStep');
            t.verifyError(@() processfieldtime(time, 1, TimeStep = []), ...
                'ULMO:processfieldtime:MissingMethod');
        end

        function rejectsInvalidNativeTimestamps(t)
            % Check timestamps before returning the native fields.
            time = datetime(2020, 1, 1:2);
            field = reshape(1:2, 1, 1, []);
            native = @(dates) processfieldtime(dates, field, TimeStep = [], Method = "mean");
            t.verifyError(@() native(NaT(0, 1)), 'MATLAB:validators:mustBeNonempty');
            t.verifyError(@() native([time(1), NaT]), 'MATLAB:validators:mustBeFinite');
            t.verifyError(@() native(time([1 1])), 'ULMO:processfieldtime:InvalidTime');
            t.verifyError(@() native(flip(time)), 'ULMO:processfieldtime:InvalidTime');
        end

        function requiresNumericFieldsWithMatchingTimeSlices(t)
            % Check every field, including those whose outputs are omitted.
            time = datetime(2020, 1, 1:2);
            field = reshape(1:2, 1, 1, []);
            t.verifyError(@() processfieldtime(time, TimeStep = [], Method = "mean"), ...
                'ULMO:processfieldtime:EmptyFields');
            t.verifyError(@() processfieldtime(time, field, {field}, TimeStep = [], Method = "mean"), ...
                'MATLAB:validators:mustBeNumeric');
            t.verifyError(@() processfieldtime(time, field, ones(2), TimeStep = [], Method = "mean"), ...
                'ULMO:processfieldtime:DimensionMismatch');
            t.verifyError(@() processfieldtime(time, ones(1, 1, 2, 2), TimeStep = [], Method = "mean"), ...
                'ULMO:processfieldtime:DimensionMismatch');

            % A pair of timestamps cannot serve as epoch bounds for a single slice.
            t.verifyError(@() processfieldtime(time, ones(2), TimeStep = 1, Method = "mean"), ...
                'ULMO:processfieldtime:DimensionMismatch');
        end

        function singleTimestampAcceptsSpatialGrid(t)
            % A single time slice has an implicit third dimension of length one.
            time = datetime(2020, 1, 1);
            grid = single(reshape(1:6, 2, 3));
            [~, ~, actual] = processfieldtime(time, grid, TimeStep = [], Method = "linear");
            t.verifyEqual(actual, grid);
        end

        function mixedFieldsKeepOrderAndSpatialDimensions(t)
            % Skipping or omitting an output must preserve the other field's position.
            time = datetime(2020, 1, 1:4);
            series = reshape([1, NaN, 3, 5], 1, 1, []);
            grid = single(reshape(1:16, 2, 2, 4));
            [dates, ~, first] = processfieldtime(time, series, grid, TimeStep = 2, Method = "mean");
            [~, ~, ~, second] = processfieldtime(time, series, grid, TimeStep = 2, Method = "mean");
            t.verifyEqual(dates, time([2 4]).');
            t.verifyEqual(first, reshape([1, 4], 1, 1, []));
            t.verifyEqual(second, single(cat(3, [3, 5; 4, 6], [11, 13; 12, 14])));
        end

        function nativeKeepsDataAndIgnoresLimits(t)
            dates = datetime(2020, 1, 1:5);
            field = reshape([1 NaN 3 4 5], 1, 1, []);
            [when, bounds, actual] = processfieldtime(dates, field, ...
                TimeStep = [], Method = 'unused', TimeRange = dates([2 3]));
            t.verifyEqual(actual, field); t.verifyEqual(when, dates(:));
            t.verifyEqual(bounds, NaT(0, 2));
        end

        function monthlyFieldsUseIndependentSamples(t)
            dates = datetime(2020, 1, (1:60).');
            a = reshape(1:60, 1, 1, []);
            b = 2 * a;
            a(:, :, 1:10) = NaN;
            b(:, :, 20:31) = NaN;
            [when, bounds, actualA, actualB] = processfieldtime(dates, a, b, ...
                TimeStep = 'MIDMONTH', Method = 'linear');
            starts = datetime(2020, [1; 2], 1);
            t.verifyEqual(bounds, [starts, starts + calmonths(1)]);
            t.verifyEqual(when, [datetime(2020, 1, 16, 12, 0, 0); datetime(2020, 2, 15, 12, 0, 0)]);
            t.verifyEqual(actualA(:), [mean(11:31); mean(32:60)], AbsTol = 1e-13);
            t.verifyEqual(actualB(:), 2 * [mean(1:19); mean(32:60)], AbsTol = 1e-13);
        end

        function limitsSelectCentresWithoutClippingSamples(t)
            dates = datetime(2020, 1, (1:31).');
            field = reshape(1:31, 1, 1, []);
            limits = datetime(2020, 1, [15 17]);
            [when, ~, actual] = processfieldtime(dates, field, ...
                TimeStep = 'midmonth', Method = 'mean', TimeRange = limits);
            t.verifyEqual(actual, 16); t.verifyEqual(when, datetime(2020, 1, 16, 12, 0, 0));
            [when, ~, actual] = processfieldtime(dates, field, ...
                TimeStep = 'midmonth', Method = 'mean', TimeRange = datetime(2020, 1, [1 2]));
            t.verifyEmpty(when); t.verifySize(actual, [1 1 0]);
        end

        function fixedStepsMatchKnownLinearSignal(t)
            dates = datetime(2020, 1, (1:2:11).');
            field = reshape(2 * (0:2:10) + 3, 1, 1, []);
            [when, bounds, actual] = processfieldtime(dates, field, TimeStep = 1, Method = 'linear');
            t.verifyEqual(bounds, NaT(0, 2));
            t.verifyEqual(when, datetime(2020, 1, (1:11).'));
            t.verifyEqual(actual(:), (2 * (0:10) + 3).', AbsTol = 1e-12);
        end

        function fixedMeanUsesHalfOpenWindows(t)
            dates = datetime(2020, 1, (1:5).');
            field = reshape(1:5, 1, 1, []);
            [when, bounds, actual] = processfieldtime(dates, field, TimeStep = days(2), Method = 'mean');
            t.verifyEqual(bounds, dates(1) + days([0, 2; 2, 4; 4, 6]));
            t.verifyEqual(when, datetime(2020, 1, [2; 4; 6]));
            t.verifyEqual(actual(:), [1.5; 3.5; 5]);

            % An open lower limit starts at the first sample. The last epoch uses day four.
            limits = [-Inf, datenum(dates(3))]; %#ok<DATNM>
            [when, ~, actual] = processfieldtime(dates, field, ...
                TimeStep = days(2), Method = 'mean', TimeRange = limits);
            t.verifyEqual(when, dates([2, 4]));
            t.verifyEqual(actual(:), [1.5; 3.5]);

            % The upper limit selects the last start without clipping its samples.
            [when, ~, actual] = processfieldtime(dates, field, ...
                TimeStep = 2, Method = 'mean', TimeRange = dates([2 4]));
            t.verifyEqual(when, dates([3 5]));
            t.verifyEqual(actual(:), [2.5; 4.5]);
        end
    end
end

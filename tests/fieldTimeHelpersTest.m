%% FIELDTIMEHELPERSTEST - Tests temporal field processing and projection cache tokens.
% Covers native date handling, independent monthly means, selection by
% window centre, fixed-step interpolation and averaging, and cache tokens.
%
% Syntax
%   results = runtests('tests/fieldTimeHelpersTest.m')
%
% Created by
%   2026/11/07, En-Chi Lee (williameclee@gmail.com)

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

        function nativeKeepsDataAndIgnoresLimits(t)
            dates = datetime(2020, 1, 1:5);
            input.a = reshape([1 NaN 3 4 5], 1, 1, []);
            [actual, when, bounds] = processfieldtime(input, dates, [], 'unused', dates([2 3]));
            t.verifyEqual(actual, input); t.verifyEqual(when, dates(:));
            t.verifyEqual(bounds, NaT(0, 2));
        end

        function monthlyFieldsUseIndependentSamples(t)
            dates = datetime(2020, 1, (1:60).');
            input.a = reshape(1:60, 1, 1, []); input.b = 2 * input.a;
            input.a(:, :, 1:10) = NaN; input.b(:, :, 20:31) = NaN;
            [actual, when, bounds] = processfieldtime(input, dates, 'MIDMONTH', 'linear', []);
            starts = datetime(2020, [1; 2], 1);
            t.verifyEqual(bounds, [starts, starts + calmonths(1)]);
            t.verifyEqual(when, [datetime(2020, 1, 16, 12, 0, 0); datetime(2020, 2, 15, 12, 0, 0)]);
            t.verifyEqual(actual.a(:), [mean(11:31); mean(32:60)], AbsTol = 1e-13);
            t.verifyEqual(actual.b(:), 2 * [mean(1:19); mean(32:60)], AbsTol = 1e-13);
        end

        function limitsSelectCentresWithoutClippingSamples(t)
            dates = datetime(2020, 1, (1:31).');
            input.a = reshape(1:31, 1, 1, []);
            limits = datetime(2020, 1, [15 17]);
            [actual, when] = processfieldtime(input, dates, 'midmonth', 'mean', limits);
            t.verifyEqual(actual.a, 16); t.verifyEqual(when, datetime(2020, 1, 16, 12, 0, 0));
            [actual, when] = processfieldtime(input, dates, 'midmonth', 'mean', datetime(2020, 1, [1 2]));
            t.verifyEmpty(when); t.verifySize(actual.a, [1 1 0]);
        end

        function fixedStepsMatchKnownLinearSignal(t)
            dates = datetime(2020, 1, (1:2:11).');
            input.a = reshape(2 * (0:2:10) + 3, 1, 1, []);
            [actual, when, bounds] = processfieldtime(input, dates, 1, 'linear', []);
            t.verifyEqual(bounds, NaT(0, 2));
            t.verifyEqual(when, datetime(2020, 1, (1:11).'));
            t.verifyEqual(actual.a(:), (2 * (0:10) + 3).', AbsTol = 1e-12);
        end

        function fixedMeanUsesHalfOpenWindows(t)
            dates = datetime(2020, 1, (1:5).');
            input.a = reshape(1:5, 1, 1, []);
            [actual, when, bounds] = processfieldtime(input, dates, days(2), 'mean', []);
            t.verifyEqual(bounds, dates(1) + days([0, 2; 2, 4; 4, 6]));
            t.verifyEqual(when, datetime(2020, 1, [2; 4; 6]));
            t.verifyEqual(actual.a(:), [1.5; 3.5; 5]);

            % An open lower limit starts at the first sample. The last epoch uses day four.
            limits = [-Inf, datenum(dates(3))]; %#ok<DATNM>
            [actual, when] = processfieldtime(input, dates, days(2), 'mean', limits);
            t.verifyEqual(when, dates([2, 4]));
            t.verifyEqual(actual.a(:), [1.5; 3.5]);

            % The upper limit selects the last start without clipping its samples.
            [actual, when] = processfieldtime(input, dates, 2, 'mean', dates([2 4]));
            t.verifyEqual(when, dates([3 5]));
            t.verifyEqual(actual.a(:), [2.5; 4.5]);
        end

    end

end

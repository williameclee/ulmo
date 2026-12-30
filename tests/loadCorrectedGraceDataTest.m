%% LOADCORRECTEDGRACEDATATEST - Checks the GRACE observations used for seismic fitting.
%
% Created by
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

classdef loadCorrectedGraceDataTest < matlab.unittest.TestCase
    properties
        Product = {'CSR', 'RL06', 60}
        Time
        TimeBound
        EarthRadius = 6378136.3
    end

    methods (TestMethodSetup)
        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root, IncludingSubfolders = true));
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            installSolverFixtures(testCase, fixture.Folder, "seismic");

            % Three actual epochs with a gap in March. Degree 3 lies above L.
            starts = datetime(2004, [1; 2; 4], 1);
            testCase.TimeBound = [starts, starts + calmonths(1)];
            testCase.Time = mean(testCase.TimeBound, 2);
            rows = [0, 0, 1, 0; 1, 0, 2, 0; 1, 1, 3, 4; ...
                2, 0, 20, 0; 2, 1, 21, 31; 2, 2, 22, 32; ...
                3, 0, 40, 0; 3, 1, 41, 51; 3, 2, 42, 52; 3, 3, 43, 53];
            plmt = repmat(permute(rows, [3, 1, 2]), 3, 1, 1);
            plmt(:, :, 3:4) = plmt(:, :, 3:4) + [0; 100; 200];
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            ULMO_SEISMIC_FIXTURE = struct('calls', 0, 'time', testCase.Time, 'plmt', plmt, 'sigma', []);
            testCase.addTeardown(@clearFixture);
        end
    end

    methods (Test)
        function rejectsBandwidthAboveProductDegree(testCase)
            % Reject an excessive degree before reading any coefficients.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            L = testCase.Product{3} + 1;
            testCase.verifyError(@() ulmo.seismic.processing.loadCorrectedGraceData( ...
                testCase.Product, L, testCase.Time, testCase.TimeBound, testCase.EarthRadius), ...
                'ULMO:loadCorrectedGraceData:InvalidBandwidth');
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 0);
        end

        function rejectsBandwidthAboveLoadedDegree(testCase)
            % The product supports degree 4, but the fixture ends at degree 3.
            testCase.verifyError(@() ulmo.seismic.processing.loadCorrectedGraceData( ...
                testCase.Product, 4, testCase.Time, testCase.TimeBound, testCase.EarthRadius), ...
                'ULMO:loadCorrectedGraceData:InvalidBandwidth');
        end

        function alignsDatesAndReturnsSignedOrders(testCase)
            % The source order differs from the order of the supplied midpoints.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            order = [3, 1, 2];
            ULMO_SEISMIC_FIXTURE.time = testCase.Time(order);
            ULMO_SEISMIC_FIXTURE.plmt = ULMO_SEISMIC_FIXTURE.plmt(order, :, :);
            [gsm, isAvailable] = ulmo.seismic.processing.loadCorrectedGraceData( ...
                testCase.Product, 2, testCase.Time, testCase.TimeBound, testCase.EarthRadius);

            % Signed orders -2 through 2 select C22, C21, C20, S21 and S22.
            expected = [22; 21; 20; 31; 32] + [0, 100, 200];
            testCase.verifyEqual(gsm, [zeros(4, 3); expected]);
            testCase.verifyEqual(isAvailable, true(3, 1));
            testCase.verifyFalse(isfield(ULMO_SEISMIC_FIXTURE, 'gldasArguments'));
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.unit, "GRAV");
            args = ULMO_SEISMIC_FIXTURE.arguments;
            opts = cell2struct(args(2:2:end), args(1:2:end), 2);
            testCase.verifyEqual(opts.OutputFormat, "traditional");
            testCase.verifyTrue(opts.Deg1Correction);
            testCase.verifyEqual(opts.C2030Correction, "TN14");
            testCase.verifyFalse(opts.RecomputeDegree1);
        end

        function subtractsGldasAndKeepsMissingEpochs(testCase)
            % Only the second epoch lacks all GLDAS coefficients at degree 2.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            gldas = ULMO_SEISMIC_FIXTURE.plmt(:, 1:6, :);
            gldas(:, :, 3:4) = 0.25 * gldas(:, :, 3:4);
            gldas(2, 4:6, 3:4) = NaN;
            ULMO_SEISMIC_FIXTURE.gldas = gldas;
            [gsm, isAvailable] = ulmo.seismic.processing.loadCorrectedGraceData( ...
                testCase.Product, 2, testCase.Time, testCase.TimeBound, testCase.EarthRadius, ...
                RemoveGLDAS = true, SaveData = false, BeQuiet = true);

            expected = 0.75 * ([22; 21; 20; 31; 32] + [0, NaN, 200]);
            testCase.verifyEqual(gsm, [zeros(4, 3); expected]);
            testCase.verifyEqual(isAvailable, [true; false; true]);
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.gldasProduct, "NOAH21");
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.gldasDegree, 2);
            args = ULMO_SEISMIC_FIXTURE.gldasArguments;
            opts = cell2struct(args(2:2:end), cellstr(string(args(1:2:end))), 2);
            testCase.verifyEqual(opts.TimeStep, "GRACE");
            testCase.verifyEqual(opts.Quantity, "GRAV");
            testCase.verifyEqual(opts.Component, "total");
            testCase.verifyEqual(opts.EquatorRadius, testCase.EarthRadius);
            testCase.verifyEqual(opts.LoveNumSource, "ISSM");
            testCase.verifyEqual(opts.OutputFormat, "traditional");
            testCase.verifyFalse(opts.ForceNew);
            testCase.verifyFalse(opts.SaveData);
            testCase.verifyTrue(opts.BeQuiet);
        end

        function honoursLowDegreeOverrides(testCase)
            % Forward the requested corrections without forcing a GRACE refresh.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            ulmo.seismic.processing.loadCorrectedGraceData( ...
                testCase.Product, 2, testCase.Time, testCase.TimeBound, testCase.EarthRadius, ...
                Deg1Correction = false, C2030Correction = "TN11e", RecomputeDegree1 = 'ice6gd', ...
                SaveData = false, BeQuiet = true);
            args = ULMO_SEISMIC_FIXTURE.arguments;
            opts = cell2struct(args(2:2:end), args(1:2:end), 2);
            testCase.verifyFalse(opts.Deg1Correction);
            testCase.verifyEqual(opts.C2030Correction, "TN11e");
            testCase.verifyEqual(opts.RecomputeDegree1, 'ice6gd');
            testCase.verifyFalse(opts.ForceNew);
            testCase.verifyFalse(opts.SaveData);
            testCase.verifyTrue(opts.BeQuiet);
        end
    end
end

function clearFixture()
clear global ULMO_SEISMIC_FIXTURE
end

%% SHCONVERSIONTEST - Checks signed-order harmonics and degree-major coefficient arrays.
%
% Created by
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

classdef shConversionTest < matlab.unittest.TestCase

    methods (Test)

        function mapsDegreeTwoByHand(testCase)
            % Each coefficient identifies its own position in signed order.
            fieldShlmcs = [0 0 1 0; 1 0 3 0; 1 1 2 4; 2 0 7 0; 2 1 6 8; 2 2 5 9];
            fieldShmode = (1:9).';
            testCase.verifyEqual(ulmo.sh.shlmcs2shmode(fieldShlmcs), fieldShmode);
            testCase.verifyEqual(ulmo.sh.shmode2shlmcs(fieldShmode, DimensionOrder = "timelast"), fieldShlmcs);
            testCase.verifyEqual(ulmo.sh.shmode2shlmcs(fieldShmode), permute(fieldShlmcs, [3, 1, 2]));
        end

        function checksEveryModeAgainstSignedOrderFormula(testCase)
            for Lmax = [0, 1, 2, 60, 180]
                nModes = (Lmax + 1)^2;
                fieldShmode = reshape(single(1:3 * nModes), nModes, 3);
                fieldShlmcs = ulmo.sh.shmode2shlmcs(fieldShmode, DimensionOrder = "timelast");
                degree = double(fieldShlmcs(:, 1, 1));
                order = double(fieldShlmcs(:, 2, 1));
                centre = degree.^2 + degree + 1;
                testCase.verifyEqual(fieldShlmcs(:, 3, 1), single(centre - order));
                testCase.verifyEqual(fieldShlmcs(:, 4, 1), single((centre + order) .* (order > 0)));
                testCase.verifyEqual(ulmo.sh.shlmcs2shmode(fieldShlmcs, DimensionOrder = "timelast"), fieldShmode);
                timeFirst = ulmo.sh.shmode2shlmcs(fieldShmode);
                testCase.verifyEqual(timeFirst, permute(fieldShlmcs, [3, 1, 2]));
                testCase.verifyEqual(ulmo.sh.shlmcs2shmode(timeFirst), fieldShmode);
            end
        end

        function distinguishesMissingModesFromMissingEpochs(testCase)
            fieldShmode = [NaN 1 NaN; 2 NaN NaN; 3 3 NaN; 4 4 NaN];
            fieldShlmcs = ulmo.sh.shmode2shlmcs(fieldShmode);
            testCase.verifyEqual(fieldShlmcs(1:2, 1:2, 4), zeros(2));
            testCase.verifyEqual(fieldShlmcs(3, :, 1:2), fieldShlmcs(1, :, 1:2));
            testCase.verifyTrue(all(isnan(fieldShlmcs(3, :, 3:4)), 'all'));
            testCase.verifyEqual(ulmo.sh.shlmcs2shmode(fieldShlmcs), fieldShmode);
        end

        function preservesEmptySelections(testCase)
            for layout = ["timefirst", "timelast"]
                fieldShmode = zeros(9, 0);
                fieldShlmcs = ulmo.sh.shmode2shlmcs(fieldShmode, DimensionOrder = layout);
                if layout == "timefirst"
                    testCase.verifySize(fieldShlmcs, [0, 6, 4]);
                else
                    testCase.verifySize(fieldShlmcs, [6, 4, 0]);
                end
                testCase.verifyEqual(ulmo.sh.shlmcs2shmode(fieldShlmcs, DimensionOrder = layout), fieldShmode);
            end
        end

        function rejectsInvalidShapesAndLabels(testCase)
            testCase.verifyError(@() ulmo.sh.shmode2shlmcs(ones(5, 1)), 'ULMO:shmode2shlmcs:InvalidSize');
            testCase.verifyError(@() ulmo.sh.shlmcs2shmode(ones(5, 4)), 'ULMO:shlmcs2shmode:InvalidSize');
            testCase.verifyError(@() ulmo.sh.shlmcs2shmode(ones(6, 2)), 'ULMO:shlmcs2shmode:InvalidSize');
            fieldShlmcs = ulmo.sh.shmode2shlmcs(ones(9, 2));
            fieldShlmcs(2, 3, 2) = 0;
            testCase.verifyError(@() ulmo.sh.shlmcs2shmode(fieldShlmcs), 'ULMO:shlmcs2shmode:InvalidLabels');
        end

        function readsSelectedStandardDeviationsInBothLayouts(testCase)
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            path = fullfile(tmp.Folder, 'harmonics.nc');
            ulmo.nc.writeTimeCoordinate(path, datetime(2000, 1, (1:3).'));
            ulmo.nc.writeShCoordinate(path, 2);
            gsmStokesStdShlmcs = ulmo.sh.shmode2shlmcs(reshape(1:27, 9, 3) * 1e-12);
            ulmo.nc.writeShmodeVariable(path, 'gsm_stokes_std', ulmo.sh.shlmcs2shmode(gsmStokesStdShlmcs), ...
                LongName = 'GSM Stokes coefficients standard deviation', Units = '1');
            expected = gsmStokesStdShlmcs(2:3, 1:3, :);
            testCase.verifyEqual(ulmo.nc.readShmodeVariable(path, 'gsm_stokes_std', ...
                TimeSlice = [2, 2], Lmax = 1, ShFormat = "lmcs", DimensionOrder = "timefirst"), expected);
            testCase.verifyEqual(ulmo.nc.readShmodeVariable(path, 'gsm_stokes_std', ...
                TimeSlice = [2, 2], Lmax = 1, ShFormat = "lmcs"), permute(expected, [2, 3, 1]));
        end

        function readsEmptyAndSingleEpochLmcsArrays(testCase)
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            path = fullfile(tmp.Folder, 'harmonics.nc');
            ulmo.nc.writeTimeCoordinate(path, datetime(2000, 1, (1:2).'));
            ulmo.nc.writeShCoordinate(path, 1);
            ulmo.nc.writeShmodeVariable(path, 'gsm_stokes', [nan(4, 1), [NaN; 2; 3; 4]]);

            % A missing C00 leaves C10, C11 and S11 intact.
            expected = [0 0 NaN 0; 1 0 3 0; 1 1 2 4];
            for count = 0:1
                selected = expected(:, :, 1:count);
                testCase.verifyEqual(ulmo.nc.readShmodeVariable(path, 'gsm_stokes', ...
                    TimeSlice = [2, count], ShFormat = "lmcs", DimensionOrder = "timelast"), selected);
                testCase.verifyEqual(ulmo.nc.readShmodeVariable(path, 'gsm_stokes', ...
                    TimeSlice = [2, count], ShFormat = "lmcs", DimensionOrder = "timefirst"), ...
                    permute(selected, [3, 1, 2]));
            end
        end

    end
end

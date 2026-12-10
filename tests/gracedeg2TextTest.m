%% GRACEDEG2TEXTTEST - Checks local SLR text records against published coefficients and epoch midpoints.
classdef gracedeg2TextTest < matlab.unittest.TestCase

    methods (TestMethodSetup)

        function useTemporaryFolder(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('GRACEDATA', pwd));
            mkdir('Degree2');
        end

    end

    methods (Test)

        function gsfcEpochsWithAndWithoutC30(testCase)
            % Two TN14 v3 rows span the introduction of C30 at MJD 55987.
            writelines(["Title: NASA GSFC SLR C20 and C30 solutions"
                        "Product:"
                        "52368.0 2002.2548 -4.8416934147454E-04 1.1585 0.1628 NaN NaN NaN 52395.0 2002.3288"
                        "55987.0 2012.1639 -4.8416955531422E-04 -0.9799 0.1536 9.5721133188837E-07 0.4657 0.2093 56018.0 2012.2486"], ...
                fullfile('Degree2', 'TN-14_C30_C20_GSFC_SLR.txt'));
            [values, sigma, dates] = ulmo.grace.gracedeg2('TN14', BeQuiet=true, SaveData=false);
            testCase.verifyEqual(values, [-4.8416934147454e-4, NaN; -4.8416955531422e-4, 9.5721133188837e-7]);
            testCase.verifyEqual(sigma, [1.628e-11, NaN; 1.536e-11, 2.093e-11], 'RelTol', 2 * eps);
            testCase.verifyEqual(dates, [datetime(2002, 4, 17, 12, 0, 0); datetime(2012, 3, 16, 12, 0, 0)]);
        end

        function csrPreambleAndEarlyC30(testCase)
            % The first TN11e v1 row includes both coefficients and both standard deviations.
            writelines(["ls6% cat TN11E.txt"
                        "Title: UT/CSR SLR C20 and C30 solutions (Technical Note TN11E)"
                        "   Column  3: Replacement C20"
                        "   Mean C20: -4.841694573200E-04"
                        "   Mean C30: +9.571647583412E-07"
                        "Product:"
                        "52275.0 2002.0000 -4.84169369475E-04 0.8785 0.3338 9.571491941E-07 -0.1556 0.4978 52306.0 2002.0849"], ...
                fullfile('Degree2', 'TN11E.txt'));
            [values, sigma, dates] = ulmo.grace.gracedeg2('TN11e', BeQuiet=true, SaveData=false);
            testCase.verifyEqual(values, [-4.84169369475e-4, 9.571491941e-7]);
            testCase.verifyEqual(sigma, [3.338e-11, 4.978e-11], 'RelTol', 2 * eps);
            testCase.verifyEqual(dates, datetime(2002, 1, 16, 12, 0, 0));

            bounds = [datetime(2002, 1, 1), datetime(2002, 2, 1)];
            row = matchSlrEpoch(bounds, mean(bounds), dates, ~isnan(values(:, 2)));
            testCase.assertEqual(row, 1);
            testCase.verifyEqual(values(row, 2), 9.571491941e-7);
            testCase.verifyEqual(sigma(row, 2), 4.978e-11, 'RelTol', 2 * eps);
        end

        function missingProductLine(testCase)
            % A header field containing the marker text cannot start the table.
            writelines("Parent Product: TN14", fullfile('Degree2', 'TN-14_C30_C20_GSFC_SLR.txt'));
            testCase.verifyError(@() ulmo.grace.gracedeg2('TN14', BeQuiet=true, SaveData=false), 'ULMO:readGraceTN14TN11e:MissingProduct');
        end

    end

end

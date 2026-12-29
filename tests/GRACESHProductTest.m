%% GRACESHPRODUCTTEST - Checks GRACE product identity and source file selection.
%
% Created by
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

classdef GRACESHProductTest < matlab.unittest.TestCase
    properties (TestParameter)
        source = { ...
            {'CSR', 'RL05', 60, "CSR0560", "GSM-2_2*-2*_*_UTCSR_0060_0005*"}, ...
            {'GFZ', 'RL05', 90, "GFZ0590", "GSM-2_2*-2*_*_EIGEN_G---_005a"}, ...
            {'JPL', 'RL05', 90, "JPL0590", "GSM-2_2*-2*_*_JPLEM_0000_0005*"}, ...
            {'CSR', 'RL06', 60, "CSR0660", "GSM-2_*_BA01_06*"}, ...
            {'CSR', 'RL06', 96, "CSR0696", "GSM-2_*_BB01_06*"}, ...
            {'GFZ', 'RL06', 60, "GFZ0660", "GSM-2_*_BA01_06*"}, ...
            {'GFZ', 'RL06', 96, "GFZ0696", "GSM-2_*_BB01_06*"}, ...
            {'JPL', 'RL06', 60, "JPL0660", "GSM-2_*_BA01_06*"}, ...
            {'JPL', 'RL06', 96, "JPL0696", "GSM-2_*_BB01_06*"}, ...
            {'CSR mascon', 'RL06', 720, "CSRmascon06720", "GSU-2_*_B---_06*"}}
        unsupported = { ...
            {'CSR mascon', 'RL06', 60}, {'CSR mascon', 'RL05', 720}, ...
            {'CSR', 'RL05', 96}, {'JPL', 'RL05', 60}, {'GFZ', 'RL05', 60}, ...
            {'CSR', 'RL06', 90}, {'CSR', 'RL04', 60}, {'CSR', '06', 60}, ...
            {'csr m', 'RL06', 720}, {'gf', 'RL06', 60}, {'jp', 'RL06', 96}}
    end

    methods (TestClassSetup)
        function addProductPaths(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'aux')));
        end
    end

    methods (Test)
        function resolvesCatalogueEntry(testCase, source)
            % Canonicalise a column triple independently of the working folder.
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            [centre, release, degree, id, pattern] = source{:};
            product = ulmo.grace.GRACESHProduct({lower(string(centre)); lower(release); uint16(degree)});
            testCase.verifyEqual(product.Centre, string(centre));
            testCase.verifyEqual(product.Release, string(release));
            testCase.verifyEqual(product.Degree, degree);
            testCase.verifyEqual(product.Id, id);
            testCase.verifyEqual(product.FilePattern, pattern);
            if product.Centre == "CSR mascon"
                testCase.verifyEqual(product.FieldType, "GSU");
                testCase.verifyEqual(product.TN13Centre, "CSR");
            else
                testCase.verifyEqual(product.FieldType, "GSM");
                if product.Release == "RL05"
                    testCase.verifyTrue(ismissing(product.TN13Centre));
                else
                    testCase.verifyEqual(product.TN13Centre, product.Centre);
                end
            end
        end

        function rejectsUnknownCombination(testCase, unsupported)
            % Never expand a prefix or substitute a different source degree.
            testCase.verifyError(@() ulmo.grace.GRACESHProduct(unsupported), ...
                'ULMO:GRACESHProduct:UnsupportedProduct');
        end

        function rejectsMalformedInput(testCase)
            % Direct construction reports the malformed field or triple.
            construct = @ulmo.grace.GRACESHProduct;
            testCase.verifyError(@() construct("CSR0660"), 'ULMO:GRACESHProduct:InvalidProduct');
            testCase.verifyError(@() construct({'CSR', 'RL06'}), 'ULMO:GRACESHProduct:InvalidProduct');
            testCase.verifyError(@() construct({'CSR', 6, 60}), 'MATLAB:validators:mustBeTextScalar');
            testCase.verifyError(@() construct({string(missing), 'RL06', 60}), 'MATLAB:validators:mustBeNonmissing');
            testCase.verifyError(@() construct({'CSR', string(missing), 60}), 'MATLAB:validators:mustBeNonmissing');
            testCase.verifyError(@() construct({'CSR', 'RL06', -1}), 'MATLAB:expectedPositive');
        end

        function convertsBeforeEvaluatingDefaults(testCase)
            % A truncation can differ from the degree that identifies the product.
            [product, degree] = selectDegree({'CSR mascon', 'rl06', 720});
            testCase.verifyEqual(degree, 720);
            testCase.verifyEqual(ulmo.grace.GRACESHProduct(product), product);
            [sameProduct, truncation] = selectDegree(product, 60);
            testCase.verifyEqual(sameProduct, product);
            testCase.verifyEqual(truncation, 60);
            testCase.verifyError(@() selectDegree({'CSR mascon', 'RL06', 60}), ...
                'MATLAB:validation:UnableToConvert');
        end

        function resolvesFolderOnDemand(testCase)
            % Follow environment changes without creating the source folder.
            import matlab.unittest.fixtures.EnvironmentVariableFixture
            root = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            testCase.applyFixture(EnvironmentVariableFixture('IFILES', root));
            testCase.applyFixture(EnvironmentVariableFixture('GRACEDATA', ''));
            testCase.applyFixture(EnvironmentVariableFixture('ORIGINALGRACEDATA', ''));
            product = ulmo.grace.GRACESHProduct({'CSR mascon', 'RL06', 720});
            relative = fullfile("RL06", "CSR mascon");
            testCase.verifyEqual(product.locateSourceFolder(), fullfile(root, "GRACE", "raw", relative));
            testCase.applyFixture(EnvironmentVariableFixture('GRACEDATA', root));
            testCase.verifyEqual(product.locateSourceFolder(), fullfile(root, "raw", relative));
            testCase.applyFixture(EnvironmentVariableFixture('ORIGINALGRACEDATA', root));
            testCase.verifyEqual(product.locateSourceFolder(), fullfile(root, relative));
            testCase.verifyFalse(isfolder(product.locateSourceFolder()));
        end
    end
end

function [product, degree] = selectDegree(product, degree)
arguments (Input)
    product (1, 1) ulmo.grace.GRACESHProduct
    degree (1, 1) double {mustBePositive} = product.Degree
end
end

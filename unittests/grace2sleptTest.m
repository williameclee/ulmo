%% GRACE2SLEPTTEST - Checks regional projections of a selected Stokes field.
classdef grace2sleptTest < matlab.unittest.TestCase

    properties (TestParameter)
        domainName = {'indian', 'npacific'}
        buffer = {0, 1}
    end

    methods (Test)
        function projectsSelectedField(testCase, domainName, buffer)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            import matlab.unittest.fixtures.EnvironmentVariableFixture
            folder = testCase.applyFixture(TemporaryFolderFixture).Folder;
            for name = ["GRACE", "GRACEDATA", "IFILES", "ORIGINALGRACEDATA"]
                testCase.applyFixture(EnvironmentVariableFixture(name, folder));
            end

            % Only C20 and C21 contribute to these two orthonormal modes.
            domain = GeoDomain(domainName, 'Buffer', buffer);
            [~, ~, ~, ~, ~, ~, ~, ~, ~, ronm] = addmon(2);
            G = zeros(9, 2);
            G(ronm == 4, :) = [3, 4] / 5;
            G(ronm == 5, :) = [4, -3] / 5;
            V = [0.9; 0.8]; N = 2; EL = []; EM = [];
            mkdir(fullfile(folder, 'GLMALPHA'));
            save(fullfile(folder, 'GLMALPHA', sprintf('glmalpha-%s-2-2.mat', domain.Id)), ...
                'G', 'V', 'N', 'EL', 'EM');

            inputFolder = fullfile(folder, 'RL06', 'CSR');
            mkdir(inputFolder);
            testCase.assertTrue(java.io.File(inputFolder).setLastModified(946684800000));
            [~, ~, ~, lmcosi] = addmon(60);
            gracePlmt = repmat(permute(lmcosi, [3, 1, 2]), 2, 1, 1);
            graceStdPlmt = gracePlmt;
            gracePlmt(:, [4, 5], 3) = [1, 2; 3, 4];
            graceStdPlmt(:, [4, 5], 3) = [2, 1; 4, 3];
            dates = datetime(2020, [1; 2], 15);
            gravityParam = 3.986004415e14;
            equatorRadius = 6378136.3;
            source = fullfile(folder, 'CSR0660-TN13_TN11e.mat');
            save(source, 'gracePlmt', 'graceStdPlmt', 'dates', 'gravityParam', 'equatorRadius');
            args = {{'CSR', 6, 60}, domain, 2, 'Truncation', 2, 'Unit', 'GRAV', ...
                'C2030Correction', 'TN11e', 'BeQuiet', true};
            [values, sigma, midpoints] = grace2slept_new(args{:});
            testCase.verifyEqual(values, [11, -2; 25, 0] / 5, 'AbsTol', 1e-14);
            testCase.verifyEqual(sigma, sqrt([52, 73; 288, 337]) / 5, 'AbsTol', 1e-14);
            testCase.verifyEqual(midpoints, dates);

            % Explicit empty rotation angles and omitted angles give the same projection.
            [withPlaceholders, placeholderStd] = grace2slept_new(args{1:3}, [], [], [], args{4:end}, ...
                ForceNew=true, SaveData=false);
            testCase.verifyEqual(withPlaceholders, values);
            testCase.verifyEqual(placeholderStd, sigma);

            delete(source);
            [cached, cachedStd] = grace2slept_new(args{:});
            testCase.verifyEqual(cached, values);
            testCase.verifyEqual(cachedStd, sigma);
        end
    end
end

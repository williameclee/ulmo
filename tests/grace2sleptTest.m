%% GRACE2SLEPTTEST - Checks regional projections of a selected Stokes field.
%
% Last modified
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

classdef grace2sleptTest < matlab.unittest.TestCase

    properties (TestParameter)
        domainName = {'indian', 'npacific'}
        buffer = {0, 1}
    end

    methods (Test)
        function projectsSelectedField(testCase, domainName, buffer)
            [folder, source, dates] = prepareStokesField(testCase);

            % Only C20 and C21 contribute to these two orthonormal modes.
            domain = ulmo.GeoRegion(domainName, 'Buffer', buffer);
            [~, ~, ~, ~, ~, ~, ~, ~, ~, ronm] = addmon(2);
            G = zeros(9, 2);
            G(ronm == 4, :) = [3, 4] / 5;
            G(ronm == 5, :) = [4, -3] / 5;
            % Complete the cached basis with the other seven coordinate vectors.
            identity = eye(9);
            G = [G, identity(:, ronm ~= 4 & ronm ~= 5)];
            mkdir(fullfile(folder, 'GLMALPHA'));
            writeBasisFixture(fullfile(folder, 'GLMALPHA'), domain.Id, G, [0.9; 0.8; 0.3; zeros(6, 1)], 2);

            args = {{'csr', 'rl06', 60}, domain, 2, 'Truncation', 2, 'Unit', 'GRAV', ...
                'C2030Correction', 'TN11e', 'BeQuiet', true};
            [values, sigma, midpoints] = grace2slept_new(args{:});
            testCase.verifyEqual(values, [11, -2; 25, 0] / 5, 'AbsTol', 1e-14);
            testCase.verifyEqual(sigma, sqrt([52, 73; 288, 337]) / 5, 'AbsTol', 1e-14);
            testCase.verifyEqual(midpoints, dates);

            testCase.verifyError(@() grace2slept_new(args{1:3}, [], args{4:end}), ...
                'MATLAB:validation:IncompatibleSize');

            % A product object must reuse the projection created from the cell triple.
            delete(source);
            product = ulmo.grace.GRACESHProduct({'CSR', 'RL06', 60});
            [cached, cachedStd] = grace2slept_new(product, args{2:end});
            testCase.verifyEqual(cached, values);
            testCase.verifyEqual(cachedStd, sigma);
        end

        function projectsBandPassOutline(t)
            % Project two synthetic Stokes epochs onto the leading regional mode.
            [~, source, dates] = prepareStokesField(t);
            outline = [10 0; 20 0; 20 10; 10 10; 10 0];
            args = {{'CSR', 'RL06', 60}, outline, [1 4], 'Unit', 'GRAV', ...
                'C2030Correction', 'TN11e', 'Truncation', 'N', 'BeQuiet', true};
            [values, sigma, midpoints, ~, G, ~, V, N] = grace2slept_new(args{:});
            t.assertSize(G, [25, 1]);

            K = ulmo.slepian.kernelcp(4, outline, SaveData=false, BeQuiet=true);
            [~, ~, ~, ~, ~, ~, ~, ~, toBasis, ronm] = addmon(4);
            K = K(toBasis, toBasis);
            bandK = K(2:end, 2:end);
            t.verifyEqual(V, max(eig(bandK)), AbsTol=1e-12);
            t.verifyEqual(bandK * G(2:end), V * G(2:end), AbsTol=1e-12);
            t.verifyEqual(N, trace(bandK), AbsTol=1e-12);

            % The source contains only C20 and C21 with formal uncertainties.
            weights = [G(ronm == 4); G(ronm == 5)];
            t.verifyEqual(values, [1 2; 3 4] * weights, AbsTol=1e-14);
            t.verifyEqual(sigma, sqrt([2 1; 4 3].^2 * weights.^2), AbsTol=1e-14);
            t.verifyEqual(midpoints, dates);

            delete(source);
            [cached, cachedSigma] = grace2slept_new(args{:});
            t.verifyEqual(cached, values);
            t.verifyEqual(cachedSigma, sigma);
        end

        function projectsRotatedLowPassCap(t)
            % The GRACE area rule retains ceil(9/4) modes for this cap.
            [folder, source] = prepareStokesField(t);
            mkdir(folder, 'GLMALPHAPTO');
            mkdir(folder, 'DLMB');
            cap = {60, 2, 84, 73, 12};
            [basis, values, ~, ~, shannon] = glmalphapto(cap{:});
            [values, idxs] = sort(values, 'descend');
            expected = basis(:, idxs(1:3));
            args = [{{'CSR', 'RL06', 60}}, cap, {'Unit', 'GRAV', ...
                'C2030Correction', 'TN11e', 'Truncation', 'N', 'BeQuiet', true}];
            [c, sigma, ~, ~, G, CC, V, N] = grace2slept_new(args{:});
            t.verifyEqual({G, V, N}, {expected, values(1:3), shannon});
            [~, ~, ~, ~, ~, ~, ~, ~, ~, ronm] = addmon(2);
            weights = [expected(ronm == 4, :); expected(ronm == 5, :)];
            t.verifyEqual(c, [1 2; 3 4] * weights, AbsTol = 1e-14);
            t.verifyEqual(sigma, sqrt([2 1; 4 3].^2 * weights.^2), AbsTol = 1e-14);
            t.verifyTrue(isfile(fullfile(folder, 'GLMALPHA', 'GLMALPHA-Cap60-L2.nc')));

            delete(source);
            [cached, cachedSigma, ~, ~, g, cc, v, n] = grace2slept_new(args{:});
            t.verifyEqual({cached, cachedSigma, g, cc, v, n}, {c, sigma, G, CC, V, N});
        end

        function truncatesPolarCapAtShannonNumber(testCase)
            % A 60-degree cap retains six of the 24 modes at degrees 1 to 4.
            [~, source] = prepareStokesField(testCase);
            args = {{'CSR', 'RL06', 60}, 60, [1 4], 'Unit', 'GRAV', ...
                'C2030Correction', 'TN11e', 'BeQuiet', true};
            [fullValues, fullSigma, ~, ~, fullG, fullCC, fullV] = ...
                grace2slept_new(args{:}, SaveData=false);
            [values, sigma, ~, ~, G, CC, V, N] = grace2slept_new(args{:}, Truncation="N");
            modes = 1:6;
            testCase.verifyEqual(N, 6, 'AbsTol', 1e-12);
            testCase.verifyEqual(V, maxk(fullV, 6));
            testCase.verifyEqual(G, fullG(:, modes));
            testCase.verifyEqual(CC, fullCC(modes));
            testCase.verifyEqual(values, fullValues(:, modes), 'AbsTol', 1e-14);
            testCase.verifyEqual(sigma, fullSigma(:, modes), 'AbsTol', 1e-14);

            delete(source);
            [cached, cachedSigma] = grace2slept_new(args{:}, Truncation="N");
            testCase.verifyEqual(cached, values);
            testCase.verifyEqual(cachedSigma, sigma);
        end
    end
end

function [folder, source, dates] = prepareStokesField(testCase)
    import matlab.unittest.fixtures.TemporaryFolderFixture
    import matlab.unittest.fixtures.EnvironmentVariableFixture
    import matlab.unittest.fixtures.PathFixture
    folder = testCase.applyFixture(TemporaryFolderFixture).Folder;
    for name = ["GRACE", "GRACEDATA", "IFILES", "ORIGINALGRACEDATA"]
        testCase.applyFixture(EnvironmentVariableFixture(name, folder));
    end
    testCase.applyFixture(PathFixture(fullfile(fileparts(mfilename('fullpath')), 'fixtures')));
    isolateWorkerIfiles(testCase, folder);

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
end

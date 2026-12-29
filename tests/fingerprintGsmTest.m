%% fingerprintGsmTest - Checks GIA-corrected GSM forcing and GRACE fingerprint caches.
% Uses synthetic readers and an SLE boundary observer; it does not test SLE physics.
%
% Created by
%   2026/10/25, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

classdef fingerprintGsmTest < matlab.unittest.TestCase

    properties
        Folder
    end

    properties (TestParameter)
        redoDegree1 = {false, true}
        regional = {false, true}
        source = {{'CSR', 'RL06', 60}, {'CSR mascon', 'RL06', 720}}
    end

    methods (TestMethodSetup)
        function configure(testCase)
            import matlab.unittest.fixtures.PathFixture
            import matlab.unittest.fixtures.TemporaryFolderFixture
            testFolder = fileparts(mfilename('fullpath'));
            repo = fileparts(testFolder);
            testCase.applyFixture(PathFixture(repo));
            testCase.applyFixture(PathFixture(fullfile(repo, 'aux')));
            testCase.applyFixture(PathFixture(fullfile(repo, 'toolbox')));
            temp = testCase.applyFixture(TemporaryFolderFixture);
            testCase.Folder = temp.Folder;

            testCase.applyFixture(PathFixture(fullfile(testFolder, 'fixtures')));
            installSolverFixtures(testCase, temp.Folder, ["degree1convergence", "fingerprintgsm"]);
            previous = getenv('IFILES');
            setenv('IFILES', temp.Folder);
            testCase.addTeardown(@() setenv('IFILES', previous));
            testCase.addTeardown(@() clearFixture());
            global DEGREE1_CONVERGENCE_FIXTURE
            DEGREE1_CONVERGENCE_FIXTURE = struct( ...
                'x', reshape(sin(1:27), 9, 3), 'sigma', ones(9, 3) * .1);
            % Include nonzero low-degree GIA to catch accidental correction of degree 1.
            [order, degree] = addmon(2);
            DEGREE1_CONVERGENCE_FIXTURE.gia = zeros(3, addmup(2), 4);
            DEGREE1_CONVERGENCE_FIXTURE.gia(:, :, 1:2) = repmat(permute([degree, order], [3, 1, 2]), 3, 1, 1);
            DEGREE1_CONVERGENCE_FIXTURE.gia(:, :, 3:4) = reshape(1:36, 3, 6, 2) / 100;
            testCase.assertEqual(which('grace2fingerprint'), fullfile(repo, 'grace2fingerprint.m'));
        end
    end

    methods (Test)
        function forwardsJointOptions(testCase, redoDegree1)
            global DEGREE1_CONVERGENCE_FIXTURE
            runFingerprint({'CSR', 'RL06', 60}, 'RecomputeDegree1', redoDegree1, ...
                'RecomputeC21S21', true, 'Unit', 'GRAV', 'SaveData', false);
            args = DEGREE1_CONVERGENCE_FIXTURE.degree1Args;
            testCase.assertClass(args, 'cell');
            opts = struct(args{:});
            testCase.verifyTrue(opts.IncludeC21S21);
            testCase.verifyEqual(opts.Lsle, 2);
            testCase.verifyEqual(opts.GiaModel, 'synthetic');
            testCase.verifyEqual(opts.OceanDomain.Id, ulmo.GeoRegion('alloceans').Id);
        end

        function rejectsInvalidProductBeforeCacheLookup(testCase)
            % Reject partial labels and unsupported degrees before creating a cache folder.
            for source = {{'csr m', 'RL06', 720}, {'CSR mascon', 'RL06', 60}, {'CSR', 'RL06', 90}}
                testCase.verifyError(@() runFingerprint(source{1}), 'ULMO:GRACESHProduct:UnsupportedProduct');
            end
            testCase.verifyError(@() runFingerprint({'CSR', 'RL06'}), 'ULMO:GRACESHProduct:InvalidProduct');
            testCase.verifyFalse(isfolder(fullfile(testCase.Folder, 'FINGERPRINT')));
        end

        function separatesAndReusesFingerprintCaches(testCase)
            global DEGREE1_CONVERGENCE_FIXTURE
            % Give each mode distinct forcing, then prove its own cache is reused.
            modes = {{'RecomputeDegree1', false}, {'RecomputeDegree1', true}, ...
                         {'RecomputeC21S21', true}};
            expected = cell(1, 3);
            expectedStd = cell(1, 3);
            pattern = fullfile(testCase.Folder, 'FINGERPRINT', '*.mat');
            source = {"csr"; "rl06"; uint16(60)};

            for k = 1:3
                DEGREE1_CONVERGENCE_FIXTURE.x(:) = k;
                [expected{k}, expectedStd{k}] = runFingerprint(source, modes{k}{:}, 'SaveData', true);
                files = dir(pattern);
                testCase.verifyNumElements(files, k);
                testCase.verifyTrue(all(startsWith(string({files.name}), "CSR0660-synthetic-Ls2-")));
                args = DEGREE1_CONVERGENCE_FIXTURE.degree1Args;
                if k == 1
                    testCase.verifyFalse(args);
                else
                    opts = struct(args{:});
                    testCase.verifyEqual(opts.IncludeC21S21, k == 3);
                end
            end

            reads = DEGREE1_CONVERGENCE_FIXTURE.readCount;
            DEGREE1_CONVERGENCE_FIXTURE.x(:) = 999;
            product = ulmo.grace.GRACESHProduct({'CSR', 'RL06', 60});
            for k = 1:3
                [actual, actualStd] = runFingerprint(product, modes{k}{:});
                testCase.verifyEqual(actual, expected{k});
                testCase.verifyEqual(actualStd, expectedStd{k});
            end
            testCase.verifyEqual(DEGREE1_CONVERGENCE_FIXTURE.readCount, reads);
        end

        function reusesMasconCacheAtLowerSleDegree(testCase)
            % Use the article scripts' named arguments and a precomputed GSU fingerprint.
            ocean = ulmo.GeoRegion('alloceans');
            folder = fullfile(testCase.Folder, 'FINGERPRINT');
            mkdir(folder);
            path = fullfile(folder, "CSRmascon06720-synthetic-Ls2-" + ocean.Id + ".mat");
            rslLoadPlmt = reshape(1:24, 6, 2, 2);
            rslLoadStdPlmt = rslLoadPlmt / 100;
            dates = datetime(2003, [1; 2], 15);
            save(path, 'rslLoadPlmt', 'rslLoadStdPlmt', 'dates');

            [values, sigma, time] = grace2fingerprint({'CSR mascon', 'RL06', 720}, ...
                "L", 2, "OceanDomain", ocean, "GIA", 'synthetic', ...
                "OutputFormat", 'traditional', "TimeFormat", 'datetime', "BeQuiet", true);
            testCase.verifyEqual(values(:, 3:4, :), rslLoadPlmt);
            testCase.verifyEqual(sigma(:, 3:4, :), rslLoadStdPlmt);
            testCase.verifyEqual(time, dates);
        end

        function regeneratesIncompleteFingerprint(testCase)
            % An incomplete cache is replaced at the canonical path only when saving is enabled.
            source = {'CSR', 'RL06', 60};
            [expected, expectedStd] = runFingerprint(source);
            files = dir(fullfile(testCase.Folder, 'FINGERPRINT', '*.mat'));
            testCase.assertNumElements(files, 1);
            path = fullfile(files.folder, files.name);
            partial = load(path, 'rslLoadPlmt', 'dates');
            save(path, '-struct', 'partial');
            runFingerprint(source, 'SaveData', false);
            testCase.verifyEqual(load(path), partial);
            [actual, actualStd] = runFingerprint(source);
            testCase.verifyEqual(actual, expected);
            testCase.verifyEqual(actualStd, expectedStd);
            cache = load(path);
            testCase.verifyTrue(isfield(cache, 'rslLoadStdPlmt'));
            testCase.verifyEqual(cache.creationTime.TimeZone, 'UTC');
        end

        function appliesGiaToHigherDegreeForcing(testCase, source, regional)
            global DEGREE1_CONVERGENCE_FIXTURE
            args = {};

            if regional
                args = {"LandDomain", ulmo.GeoRegion('alloceans')};
            end

            [actual, actualStd] = runFingerprint(source, args{:}, "SaveData", false);
            [p, s, dates] = ulmo.grace.grace2plmt();
            testCase.verifyEqual(DEGREE1_CONVERGENCE_FIXTURE.product, ulmo.grace.GRACESHProduct(source));
            testCase.verifyEqual(DEGREE1_CONVERGENCE_FIXTURE.loutput, 2);
            testCase.verifyEqual(DEGREE1_CONVERGENCE_FIXTURE.giaL, 2);
            testCase.verifyEqual(DEGREE1_CONVERGENCE_FIXTURE.giaModel, 'synthetic');
            testCase.verifyEqual(DEGREE1_CONVERGENCE_FIXTURE.giaDates, dates);
            % Only degrees >= 2 are corrected; formal GRACE errors are unchanged.
            p(:, 4:end, 3:4) = p(:, 4:end, 3:4) - ...
                DEGREE1_CONVERGENCE_FIXTURE.gia(:, 4:end, 3:4);
            K = ulmo.slepian.kernelcp(ulmo.GeoRegion('alloceans'), 2);

            if ~regional
                K = eye(size(K)) - K;
            end

            expected = localise(permute(p, [2, 3, 1]), "L", 2, "K", K);
            expectedStd = localise(permute(s, [2, 3, 1]), "L", 2, "K", K, "IsError", true);
            testCase.verifyEqual(actual(:, 3:4, :), expected(:, 3:4, :), 'AbsTol', 1e-14);
            testCase.verifyEqual(actualStd(:, 3:4, :), expectedStd(:, 3:4, :), 'AbsTol', 1e-14);
        end
    end
end

function varargout = runFingerprint(product, varargin)
    [varargout{1:nargout}] = grace2fingerprint(product, 2, ...
        ulmo.GeoRegion('alloceans'), "GIA", 'synthetic', "RotationFeedback", false, ...
        "OutputFormat", 'traditional', "TimeFormat", 'datetime', ...
        "BeQuiet", true, varargin{:});
end

function clearFixture()
    clear global DEGREE1_CONVERGENCE_FIXTURE
end

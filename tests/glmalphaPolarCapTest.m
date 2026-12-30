%% GLMALPHAPOLARCAPTEST - Checks polar-cap concentration and cache handling.
%
% Created by
%   2026/11/22, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

classdef glmalphaPolarCapTest < matlab.unittest.TestCase
    properties
        Folder
    end

    properties (TestParameter)
        blockOrdering = {false, true}
        cap = struct('singleCap', {{35, 4}}, ...
            'doubleCap', {{45, 4, 'NumberOfCaps', 2}}, ...
            'bandPass', {{60, [2 4]}}, ...
            'fromZero', {{30, [0 4]}}, ...
            'upwardRescaled', {{45, 4, 'NumberOfCaps', 2, 'ContinuationDistance', 0.01, 'Rescale', true}}, ...
            'downward', {{40, 4, 'ContinuationDistance', -0.01}})
    end

    methods (TestMethodSetup)
        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root, IncludingSubfolders = true));
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.Folder = fixture.Folder;
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', testCase.Folder));
        end
    end

    methods (Test)
        function keepsTiedPairOnComputationAndRead(t)
            isolateWorkerIfiles(t, t.Folder);
            args = {50, [2 4], 'CapCentre', [141 38], 'BeQuiet', true};
            [basis, values, shannon] = ulmo.slepian.glmalpha(args{:}, Truncation = "Shannon+ties");
            [G, V, N] = ulmo.slepian.glmalpha(args{:});
            t.assertEqual(round(N), 4);
            t.assertEqual(V(4), V(5));
            t.assertGreaterThan(V(5), V(6));
            t.verifyEqual({basis, values, shannon}, {G(:, 1:5), V(1:5), N});
            t.verifyEqual(ulmo.slepian.glmalpha(args{:}, Truncation = "Shannon+ties"), basis);
            t.verifyEqual(ulmo.slepian.glmalpha(args{:}, Truncation = "Shannon"), G(:, 1:4));
            t.verifyEqual(ulmo.slepian.glmalpha(args{:}, Truncation = 4), G(:, 1:4));
        end

        function lowpassDispatchUsesScalarRadius(testCase)
            [G, V, N] = ulmo.slepian.glmalpha(60, 4, SaveData = false, BeQuiet = true);
            testCase.verifySize(G, [25, 25]);
            testCase.verifyEqual(G.' * G, eye(25), AbsTol = 1e-12);
            testCase.verifyNumElements(V, 25);
            testCase.verifyEqual(N, 25 * (1 - cosd(60)) / 2, AbsTol = 1e-12);
            testCase.verifyFalse(isfolder(fullfile(testCase.Folder, 'GLMALPHA')));
        end

        function centresRetainedModes(t)
            % Compare columns directly, including a cutoff inside an equal pair.
            isolateWorkerIfiles(t, t.Folder);
            for degree = {4, [2 4]}
                args = {60, degree{1}, 'BeQuiet', true, 'SaveData', false};
                [polar, V, N] = ulmo.slepian.glmalpha(args{:});
                if ~isscalar(degree{1})
                    t.assertEqual(V(4), V(5));
                end
                north = ulmo.slepian.glmalpha(args{:}, CapCentre = [0 90]);
                t.verifyEqual(north, polar);
                for request = {4, "Shannon", "all"}
                    [G, values, shannon] = ulmo.slepian.glmalpha(args{:}, ...
                        CapCentre = [-72.5 -46], Truncation = request{1});
                    count = ulmo.slepian.resolveSlepianModeCount(request{1}, numel(V), N);
                    expected = ulmo.slepian.rotateGp(polar(:, 1:count), [0 -136 72.5], SaveData = false);
                    t.verifyEqual(G, expected, AbsTol = 1e-13);
                    t.verifyEqual(values, V(1:count));
                    t.verifyEqual(shannon, N);
                end
            end
            t.verifyFalse(isfolder(fullfile(t.Folder, 'GLMALPHA')));
            t.verifyFalse(isfolder(fullfile(t.Folder, 'DLMB')));
        end

        function reusesCentredBasisAcrossTruncations(t)
            % A cutoff inside a tied pair must still save every rotated mode.
            isolateWorkerIfiles(t, t.Folder);
            args = {60, [2 4], 'BeQuiet', true};
            centred = [args, {'CapCentre', [141 38]}];
            [first, values, shannon] = ulmo.slepian.glmalpha(centred{:}, Truncation = 4);
            folder = fullfile(t.Folder, 'GLMALPHA');
            polarPath = fullfile(folder, 'GLMALPHA-Cap60-L2_4.nc');
            path = fullfile(folder, 'GLMALPHA-Cap60X141Y38-L2_4.nc');
            created = ulmo.nc.readCreationTime(path);
            t.verifyEqual(string(ncreadatt(path, '/', 'region_id')), "Cap60X141Y38");
            t.verifyFalse(isfile(polarPath));
            [polar, V, N] = ulmo.slepian.glmalpha(args{:}, SortByConcentration = false, SaveData = false);
            expected = ulmo.slepian.rotateGp(polar, [0 -52 -141], SaveData = false);
            t.verifyEqual(ncread(path, 'slep_basis'), expected, AbsTol = 1e-13);
            t.verifyEqual(ncread(path, 'slep_eigval'), V.');
            [ranked, idxs] = sort(V, 'descend');
            t.assertEqual(ranked(4), ranked(5));
            t.verifyEqual(first, expected(:, idxs(1:4)), AbsTol = 1e-13);
            t.verifyEqual({values, shannon}, {ranked(1:4), N});

            % A hit needs neither a polar file nor a second rotation.
            delete(fullfile(t.Folder, 'DLMB', 'dlmb-004.mat'));
            t.verifyEqual(ulmo.slepian.glmalpha(centred{:}, Truncation = 4), first);
            t.verifyEqual(ulmo.slepian.glmalpha(centred{:}, Truncation = "Shannon"), ...
                expected(:, idxs(1:round(N))), AbsTol = 1e-13);
            t.verifyEqual(ulmo.slepian.glmalpha(centred{:}, SortByConcentration = false), expected, AbsTol = 1e-13);
            t.verifyEqual(ulmo.nc.readCreationTime(path), created);
            t.verifyFalse(isfile(fullfile(t.Folder, 'DLMB', 'dlmb-004.mat')));
            t.verifyNumElements(dir(fullfile(folder, '*.nc')), 1);
        end

        function centredMissIgnoresPolarCache(t)
            % A miss or refresh must leave an existing polar file untouched.
            isolateWorkerIfiles(t, t.Folder);
            args = {60, [2 4], 'BeQuiet', true, 'Truncation', 4};
            polar = ulmo.slepian.glmalpha(args{:});
            folder = fullfile(t.Folder, 'GLMALPHA');
            polarPath = fullfile(folder, 'GLMALPHA-Cap60-L2_4.nc');
            ncwrite(polarPath, 'slep_basis', zeros(25, 21));
            created = ulmo.nc.readCreationTime(polarPath);

            centred = [args, {'CapCentre', [141 38]}];
            first = ulmo.slepian.glmalpha(centred{:});
            t.verifyEqual(first, ulmo.slepian.rotateGp(polar, [0 -52 -141]), AbsTol = 1e-13);
            second = ulmo.slepian.glmalpha(args{:}, CapCentre = [275 -20]);
            t.verifyEqual(second, ulmo.slepian.rotateGp(polar, [0 -110 -275]), AbsTol = 1e-13);
            t.verifyTrue(isfile(fullfile(folder, 'GLMALPHA-Cap60X275Yn20-L2_4.nc')));

            % Distinguish a direct read from a forced recomputation.
            path = fullfile(folder, 'GLMALPHA-Cap60X141Y38-L2_4.nc');
            ncwrite(path, 'slep_basis', ones(25, 21));
            t.verifyEqual(ulmo.slepian.glmalpha(centred{:}, SaveData = false), ones(25, 4));
            t.verifyEqual(ulmo.slepian.glmalpha(centred{:}, ForceNew = true, SaveData = false), first);
            t.verifyEqual(ncread(path, 'slep_basis'), ones(25, 21));
            t.verifyEqual(ulmo.slepian.glmalpha(centred{:}, ForceNew = true), first);
            t.verifyEqual(ulmo.slepian.glmalpha(centred{:}), first);
            t.verifyEqual(ulmo.slepian.glmalpha(args{:}, CapCentre = [275 -20]), second);
            t.verifyEqual(ncread(polarPath, 'slep_basis'), zeros(25, 21));
            t.verifyEqual(ulmo.nc.readCreationTime(polarPath), created);
        end

        function centresContinuedModes(t)
            % Continuation and rescaling apply before rotation.
            isolateWorkerIfiles(t, t.Folder);
            args = {45, 4, 'ContinuationDistance', 0.01, 'Rescale', true, ...
                'Truncation', 3, 'SaveData', false, 'BeQuiet', true};
            [polar, V, N] = ulmo.slepian.glmalpha(args{:});
            [G, values, shannon] = ulmo.slepian.glmalpha(args{:}, CapCentre = [14 37]);
            t.verifyEqual(G, ulmo.slepian.rotateGp(polar, [0 -53 -14], SaveData = false), AbsTol = 1e-13);
            t.verifyEqual({values, shannon}, {V, N});
            t.verifyFalse(isfolder(fullfile(t.Folder, 'GLMALPHAPTO')));

            % Only the filename rounds the angles to six decimal places.
            centre = [-75.2500001 -12.4999999];
            saved = ulmo.slepian.glmalpha(45, 4, ContinuationDistance = 0.01, Rescale = true, ...
                Truncation = 3, CapCentre = centre, BeQuiet = true);
            t.verifyEqual(saved, ulmo.slepian.rotateGp(polar, [0 centre(2)-90 -centre(1)]), AbsTol = 1e-13);
            path = fullfile(t.Folder, 'GLMALPHAPTO', 'GLMALPHA-Cap45Xn75p25Yn12p5_up0p01_rescaled-L4.nc');
            t.verifySize(ncread(path, 'slep_basis'), [25 25]);
        end

        function continuationUsesItsOwnCache(testCase)
            baseline = ulmo.slepian.glmalpha(60, 4, SaveData = false, BeQuiet = true);
            continued = ulmo.slepian.glmalpha(60, 4, ContinuationDistance = 0.01, BeQuiet = true);
            cached = ulmo.slepian.glmalpha(60, 4, ContinuationDistance = 0.01, SaveData = false, BeQuiet = true);
            testCase.verifyNotEqual(continued, baseline);
            testCase.verifyEqual(cached, continued);
            testCase.verifyNumElements(dir(fullfile(testCase.Folder, 'GLMALPHAPTO', '*.nc')), 1);
        end

        function fractionalRadiiHaveDistinctCaches(testCase)
            [~, ~, first] = ulmo.slepian.glmalpha(20.1, 4, BeQuiet = true);
            [~, ~, second] = ulmo.slepian.glmalpha(20.2, 4, BeQuiet = true);
            testCase.verifyNotEqual(first, second);
            folder = fullfile(testCase.Folder, 'GLMALPHA');
            testCase.verifyTrue(isfile(fullfile(folder, 'GLMALPHA-Cap20p1-L4.nc')));
            testCase.verifyTrue(isfile(fullfile(folder, 'GLMALPHA-Cap20p2-L4.nc')));
        end

        function ignoresLegacyCapEvenWhenBothFormatsExist(testCase)
            folder = fullfile(testCase.Folder, 'GLMALPHA');
            mkdir(folder);
            G = eye(25);
            V = zeros(1, 25);
            [EM, EL] = addmout(4);
            N = 0;
            save(fullfile(folder, 'glmalpha-20-4-1-0.mat'), 'G', 'V', 'EL', 'EM', 'N');
            [cachedG, cachedV] = ulmo.slepian.glmalpha(20, 4, SaveData = false, BeQuiet = true);
            testCase.verifyNotEqual(cachedG, G);
            testCase.verifyNotEqual(cachedV, V);
            testCase.verifyEmpty(dir(fullfile(folder, '*.nc')));
            actual = ulmo.slepian.glmalpha(20, 4, BeQuiet = true);
            testCase.verifyEqual(actual, cachedG);
            testCase.verifyEqual(ulmo.slepian.glmalpha(20, 4, BeQuiet = true), actual);
            legacy = load(fullfile(folder, 'glmalpha-20-4-1-0.mat'));
            testCase.verifyEqual(legacy.G, G);
        end

        function preservesBlockOrderAndCachedOutputs(testCase)
            % Blocked harmonic rows and native cap mode groups survive a cache hit.
            args = {20.5, 4, 'NumberOfCaps', 2, 'BlockOrdering', true, 'ContinuationDistance', 0.01, ...
                'Rescale', true, 'SortByConcentration', false, 'BeQuiet', true};
            [G, V, N] = ulmo.slepian.glmalpha(args{:});
            [orders, degrees, ~, blocks] = addmout(4);
            [~, rows] = max(abs(G), [], 1);
            expected = repelem([0 -1 1 -2 2 -3 3 -4 4], [5 4 4 3 3 2 2 1 1]);
            testCase.verifyEqual(reshape(orders(blocks(rows)), 1, []), expected);
            path = fullfile(testCase.Folder, 'GLMALPHAPTO', ...
                'GLMALPHA-DoubleCap20p5_blocks_up0p01_rescaled-L4.nc');
            testCase.verifyEqual(ncread(path, 'sh_degree'), int32(degrees(blocks)));
            testCase.verifyEqual(ncread(path, 'sh_order'), int32(orders(blocks)));
            testCase.verifyEqual(ncread(path, 'slep_mode'), int32((1:25)'));
            info = ncinfo(path, 'slep_basis');
            testCase.verifyEqual(info.DeflateLevel, 4);
            testCase.verifyFalse(info.Shuffle);
            testCase.verifyEqual(string({info.Dimensions.Name}), ["sh_mode", "slep_mode"]);
            cached = cell(1, 3);
            [cached{:}] = ulmo.slepian.glmalpha(args{:}, SaveData = false);
            testCase.verifyEqual(cached, {G, V, N});
        end

        function selectedCapModes(t, cap, blockOrdering)
            % A partial first call must save all modes in signed-order groups.
            args = [cap, {'BlockOrdering', blockOrdering, 'BeQuiet', true}];
            fresh = cell(1, 3);
            [fresh{:}] = ulmo.slepian.glmalpha(args{:}, Truncation = "Shannon");
            files = dir(fullfile(t.Folder, '**', 'GLMALPHA-*.nc'));
            t.assertNumElements(files, 1);
            path = fullfile(files.folder, files.name);
            created = ulmo.nc.readCreationTime(path);
            [G, V, N] = ulmo.slepian.glmalpha(args{:}, SortByConcentration = false);
            width = 25;
            if ~isscalar(cap{2})
                width = width - cap{2}(1) ^ 2;
            end
            t.assertSize(G, [25 width]);
            t.assertSize(V, [1 width]);
            t.verifyEqual(G, ncread(path, 'slep_basis'));
            t.verifyEqual(V, ncread(path, 'slep_eigval').');
            t.verifyEqual(N, sum(V));
            t.verifyEqual(ulmo.slepian.glmalpha(args{:}, Truncation = width, SortByConcentration = false), G);
            t.verifyEqual(ulmo.slepian.glmalpha(args{:}, Truncation = "Shannon"), fresh{1});

            [orders, degrees, ~, blocks] = addmout(4);
            if blockOrdering
                orders = orders(blocks);
                degrees = degrees(blocks);
            end
            t.verifyEqual(ncread(path, 'sh_order'), int32(orders));
            t.verifyEqual(ncread(path, 'sh_degree'), int32(degrees));
            t.verifyEqual(G(orders ~= 0, 1), zeros(nnz(orders), 1));

            [~, idxs] = sort(V, 'descend');
            J = max(1, round(N));
            cached = cell(1, 3);
            [cached{:}] = ulmo.slepian.glmalpha(args{:}, Truncation = "Shannon");
            t.verifyEqual(cached, fresh);
            for nModes = unique([1, 2, J, width - 1, width])
                ids = idxs(1:nModes);
                expected = {G(:, ids), V(ids), N};
                [cached{:}] = ulmo.slepian.glmalpha(args{:}, Truncation = nModes);
                t.verifyEqual(cached, expected);
                t.verifyEqual(ulmo.slepian.glmalpha(args{:}, Truncation = nModes), expected{1});
                if nModes == J
                    t.verifyEqual(fresh, expected);
                end
            end
            t.verifyEqual(ulmo.nc.readCreationTime(path), created);
            t.verifyNumElements(dir(fullfile(t.Folder, '**', 'GLMALPHA-*.nc')), 1);
        end

        function readsOnlySelectedCapRuns(t)
            % Set a known ranking across several chunks of a compressed cap cache.
            args = {60, 24, 'BeQuiet', true};
            G = ulmo.slepian.glmalpha(args{:}, SortByConcentration = false);
            path = fullfile(t.Folder, 'GLMALPHA', 'GLMALPHA-Cap60-L24.nc');
            V = zeros(625, 1);
            V([313 312 625 2 3 5]) = [0.99 0.97 0.90 0.70 0.70 0.70];
            ncwrite(path, 'slep_eigval', V);
            ncwrite(path, 'shannon_number', sum(V));

            % The rounded Shannon count cuts the tie after columns 2 and 3.
            reads = recordNcReads(t, "netcdf.getVar");
            t.verifyEqual(ulmo.slepian.glmalpha(args{:}, Truncation = 1), G(:, 313));
            ids = [313 312 625 2 3];
            [basis, values, N] = ulmo.slepian.glmalpha(args{:}, Truncation = "Shannon");
            t.verifyEqual({basis, values, N}, {G(:, ids), V(ids).', sum(V)});
            t.verifyEqual(ulmo.slepian.glmalpha(args{:}, SortByConcentration = false), G);

            metadata = ["shannon_number", "slep_eigval"];
            t.verifyEqual(reads.names(), [metadata, "slep_basis", ...
                metadata, "slep_basis", "slep_basis", "slep_basis", ...
                metadata, "slep_basis"]);
            t.verifyEqual(reads.slabs('slep_basis'), {{[1 313], [625 1]}, ...
                {[1 2], [625 2]}, {[1 312], [625 2]}, {[1 625], [625 1]}, ...
                {[1 1], [625 625]}});
        end

        function partialRefreshPreservesFullCapCache(t)
            % A forced partial request must bypass the cache even with writes disabled.
            args = {60, [2 4], 'BeQuiet', true};
            [G, V] = ulmo.slepian.glmalpha(args{:}, SortByConcentration = false);
            [~, idxs] = sort(V, 'descend');
            expected = G(:, idxs(1:3));
            path = fullfile(t.Folder, 'GLMALPHA', 'GLMALPHA-Cap60-L2_4.nc');
            ncwrite(path, 'slep_basis', zeros(size(G)));
            t.verifyEqual(ulmo.slepian.glmalpha(args{:}, Truncation = 3, ForceNew = true, SaveData = false), expected);
            t.verifyEqual(ncread(path, 'slep_basis'), zeros(size(G)));
            t.verifyEqual(ulmo.slepian.glmalpha(args{:}, Truncation = 3, ForceNew = true), expected);
            t.verifyEqual(ncread(path, 'slep_basis'), G);

            % A basis-only request also needs eigenvalues to rank the modes.
            fileId = netcdf.open(path, 'WRITE');
            closeFile = onCleanup(@() netcdf.close(fileId));
            netcdf.renameVar(fileId, netcdf.inqVarID(fileId, 'slep_eigval'), 'hidden_eigval');
            clear closeFile
            t.verifyEqual(ulmo.slepian.glmalpha(args{:}, Truncation = 3, SaveData = false), expected);
            t.verifyFalse(ulmo.nc.hasVariables(path, "slep_eigval"));
            t.verifyEqual(ulmo.slepian.glmalpha(args{:}, Truncation = 3), expected);
            t.verifyEqual(ncread(path, 'slep_eigval'), V.');
            t.verifyEqual(ulmo.slepian.glmalpha(args{:}, SortByConcentration = false), G);
        end

        function unsortedBasisPreservesFileOrder(t)
            % An unsorted request reads the full basis in its stored order.
            t.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(fileparts(mfilename('fullpath')), 'fixtures')));
            G = ulmo.slepian.glmalpha(60, 3, SortByConcentration = false, BeQuiet = true);
            reads = recordNcReads(t, "netcdf.getVar");
            cached = ulmo.slepian.glmalpha(60, 3, SortByConcentration = false, BeQuiet = true);
            t.verifyEqual(cached, G);
            metadata = ["shannon_number", "slep_eigval"];
            t.verifyEqual(reads.names(), [metadata, "slep_basis"]);
            reads.verifySlab('slep_basis', [1 1], [16 16]);
            ranked = ulmo.slepian.glmalpha(60, 3, Truncation = 2, BeQuiet = true);
            t.verifySize(ranked, [16 2]);
            t.verifyEqual(reads.names(), [metadata, "slep_basis", metadata, "slep_basis", "slep_basis"]);
        end

        function rejectsPartialUnsortedCapBeforeReading(t)
            t.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(fileparts(mfilename('fullpath')), 'fixtures')));
            G = ulmo.slepian.glmalpha(60, 3, BeQuiet = true);
            reads = recordNcReads(t, "netcdf.getVar");
            for request = {1, "Shannon", "Shannon+ties"}
                t.verifyError(@() ulmo.slepian.glmalpha(60, 3, Truncation = request{1}, ...
                    SortByConcentration = false), 'ULMO:glmalpha:UnsortedCapTruncation');
            end
            t.verifyEmpty(reads.names());
            t.verifyEqual(ulmo.slepian.glmalpha(60, 3, Truncation = 1, BeQuiet = true), G(:, 1));
            t.verifyEqual(reads.names(), ["shannon_number", "slep_eigval", "slep_basis"]);
            reads.verifySlab('slep_eigval');
            reads.verifySlab('slep_basis', [1 1], [16 1]);
        end

        function distinguishesContinuationAndDegreeRanges(testCase)
            % Only continued bases depend on the rescaling flag.
            original = ulmo.slepian.glmalpha(20, 4, BeQuiet = true);
            testCase.verifyError(@() ulmo.slepian.glmalpha(20, 4, Rescale = true), ...
                'ULMO:glmalpha:RescaleWithoutContinuation');
            testCase.verifyFalse(isfolder(fullfile(testCase.Folder, 'GLMALPHAPTO')));
            downward = ulmo.slepian.glmalpha(20, 4, ContinuationDistance = -0.01, BeQuiet = true);
            testCase.verifyNotEqual(downward, original);
            testCase.verifyTrue(isfile(fullfile(testCase.Folder, 'GLMALPHAPTO', ...
                'GLMALPHA-Cap20_down0p01-L4.nc')));
            fromZero = ulmo.slepian.glmalpha(20, [0 4], BeQuiet = true);
            testCase.verifySize(fromZero, [25 25]);
            files = dir(fullfile(testCase.Folder, 'GLMALPHA', '*.nc'));
            testCase.verifyEqual(sort(string({files.name})), ...
                ["GLMALPHA-Cap20-L0_4.nc", "GLMALPHA-Cap20-L4.nc"]);
        end

        function numbersRoundTripThroughFilenameTokens(testCase)
            testCase.verifyEqual(num2filename(121.48), '121p48');
            testCase.verifyEqual(num2filename(-30.72), 'n30p72');
            testCase.verifyEqual(num2filename(-0), '0');
            values = [pi, -1e-20, eps, realmin, realmax, 1.000000000000001, 20, 180];
            values = [values, 0.1 - eps(0.1), 1 - eps(1), 10 - eps(10)];

            for value = values
                token = num2filename(value);
                testCase.verifyEqual(str2double(strrep(strrep(token, 'p', '.'), 'n', '-')), value);
                testCase.verifyEmpty(regexp(token, '[.+-]', 'once'));
            end

            testCase.verifyNotEqual(num2filename(121.480001), num2filename(121.480002));
        end

        function bandpassWithZeroMinimumMatchesLowpass(testCase)
            [G, V, N] = ulmo.slepian.glmalpha(60, [0, 4], SaveData = false, BeQuiet = true);
            [lowpass, lowpassV, lowpassN] = ulmo.slepian.glmalpha(60, 4, SaveData = false, BeQuiet = true);
            testCase.verifyEqual(G.' * G, eye(25), AbsTol = 1e-12);
            testCase.verifyEqual(sort(V), sort(lowpassV), AbsTol = 1e-12);
            testCase.verifyEqual(N, lowpassN, AbsTol = 1e-12);
            testCase.verifyEqual(G * diag(V) * G.', ...
                lowpass * diag(lowpassV) * lowpass.', AbsTol = 1e-12);
            testCase.verifyEmpty(dir(fullfile(testCase.Folder, '**', '*.nc')));
        end

        function positiveMinimumMatchesIndependentKernel(testCase)
            minDegree = 2;
            maxDegree = 4;
            radius = 60;
            [G, V, N] = ulmo.slepian.glmalpha(radius, [minDegree, maxDegree], BeQuiet = true);
            firstRetainedRow = minDegree ^ 2 + 1;
            nModes = (maxDegree + 1) ^ 2 - minDegree ^ 2;
            testCase.verifySize(G, [25, nModes]);
            testCase.verifyEqual(G(1:firstRetainedRow - 1, :), zeros(minDegree ^ 2, nModes));
            testCase.verifyEqual(G.' * G, eye(nModes), AbsTol = 1e-12);
            testCase.verifyEqual(N, nModes * (1 - cosd(radius)) / 2, AbsTol = 1e-12);

            [weights, nodes] = gausslegendrecof(20);
            z = (1 + cosd(radius)) / 2 + (1 - cosd(radius)) / 2 * nodes(:);
            weights = weights(:) * (1 - cosd(radius)) / 2;
            longitude = (0:19).' * 2 * pi / 20;
            [theta, phi] = ndgrid(acos(z), longitude);
            orders = addmout(maxDegree);
            harmonics = ylm([0, maxDegree], [], theta(:), phi(:), [], [], 0, 1);
            harmonics = harmonics .* ((-1) .^ orders(:));
            harmonics = harmonics(firstRetainedRow:end, :);
            kernel = (harmonics .* repmat(weights, 20, 1).') * harmonics.' * 2 * pi / 20;
            retained = G(firstRetainedRow:end, :);
            testCase.verifyEqual(kernel * retained, retained .* V, AbsTol = 1e-11);

            [cachedG, cachedV] = ulmo.slepian.glmalpha(radius, [minDegree, maxDegree], SaveData = false, BeQuiet = true);
            testCase.verifyEqual(cachedG, G);
            testCase.verifyEqual(cachedV, V);
            testCase.verifyNumElements(dir(fullfile(testCase.Folder, '**', '*.nc')), 1);
            testCase.verifyFalse(isfolder(fullfile(testCase.Folder, 'SDWCAP')));
        end
    end
end

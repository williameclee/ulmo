%% SLEPIANNETCDFTEST - Checks Slepian cache coordinates, diagnostics and replacement.
%
% Created by
%   2026/12/27, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

classdef slepianNetcdfTest < matlab.unittest.TestCase
    properties
        Folder
        Region
    end

    properties (TestParameter)
        reader = {"basisOnly", "prepare", "project"}
        incomplete = {false, true}
    end

    methods (TestMethodSetup)
        function isolate(t)
            import matlab.unittest.fixtures.*
            t.Folder = t.applyFixture(TemporaryFolderFixture).Folder;
            t.applyFixture(EnvironmentVariableFixture('IFILES', t.Folder));
            t.applyFixture(PathFixture(fullfile(fileparts(mfilename('fullpath')), 'fixtures')));
            t.Region = ulmo.GeoRegion('xyzs2slepregionfixture');
            mkdir(fullfile(t.Folder, 'EARTHMODELS', 'CONSTANTS'));
            Earth.Radius = 6371000;
            Earth.DegDis = Earth.Radius * pi / 180;
            save(fullfile(t.Folder, 'EARTHMODELS', 'CONSTANTS', 'Earth.mat'), 'Earth');
        end
    end

    methods (Test)
        function coordinatesAndComplement(t)
            % Match modes by (degree, order) independently of the solver permutation.
            [kernel, XY] = ulmo.slepian.kernelcp(t.Region, 2, BeQuiet = true);
            t.verifySize(XY, [size(t.Region.Lonlat, 1), 2]);
            path = fullfile(t.Folder, 'KERNELC', "KERNELC-" + t.Region.Id + "-L2-G101.nc");
            info = ncinfo(path, 'localisation_kernel');
            t.verifyEmpty(info.ChunkSize);
            t.verifyEqual(string({info.Dimensions.Name}), ["sh_mode_1", "sh_mode_2"]);
            degrees = [0; 1; 1; 1; 2; 2; 2; 2; 2];
            orders = [0; 0; -1; 1; 0; -1; 1; -2; 2];
            for suffix = ["_1", "_2"]
                t.verifyEqual(ncread(path, "sh_mode" + suffix), int32((1:9)'));
                t.verifyEqual(ncread(path, "sh_order" + suffix), int32(orders));
                t.verifyEqual(ncread(path, "sh_degree" + suffix), int32(degrees));
            end
            [cached, outline, K1, K] = ulmo.slepian.kernelcp(t.Region, 2, BeQuiet = true);
            t.verifyEqual({cached, outline, K1, K}, {kernel, XY, 0, 0});
            t.verifyTrue(any(isnan(outline), 'all'));

            args = {t.Region, [0 2], 'Complement', true, 'BeQuiet', true};
            [G, V, EL, EM, N] = ulmo.slepian.glmalpha(args{:});
            [~, indices] = ismember([EL EM], [degrees orders], 'rows');
            complement = eye(9) - kernel(indices, indices);
            t.verifyEqual(G * diag(V) * G', complement, AbsTol = 1e-12);
            t.verifyEqual(V, sort(eig(complement), 'descend').', AbsTol = 1e-12);
            t.verifyEqual(N, trace(complement), AbsTol = 1e-12);
            field = sin((1:9)');
            t.verifyEqual((G .* V) * (G' * field), complement * field, AbsTol = 1e-12);
            basis = fullfile(t.Folder, 'GLMALPHA', "GLMALPHA-" + t.Region.Id + "-L0_2-anti.nc");
            t.verifyEqual(ncread(basis, 'max_slep_mode'), int32(9));
            t.verifyEqual(ncread(basis, 'min_sh_degree'), int32(0));
            t.verifyEqual(ncread(basis, 'max_sh_degree'), int32(2));
            t.verifyEmpty(ncinfo(basis, 'slep_basis').ChunkSize);
            t.verifyEqual(string(ncreadatt(basis, 'slep_basis', 'coordinates')), "sh_degree sh_order");
            cachedBasis = cell(1, 5);
            [cachedBasis{:}] = ulmo.slepian.glmalpha(args{:});
            t.verifyEqual(cachedBasis, {G, V, EL, EM, N});
        end

        function basisOnlySkipsHarmonicCoordinates(t)
            % The basis reader always loads the Shannon number and eigenvalues.
            G = ulmo.slepian.glmalpha(t.Region, 2, BeQuiet = true);
            kernel = ulmo.slepian.kernelcp(t.Region, 2, BeQuiet = true);
            reads = recordNcReads(t, "netcdf.getVar");
            t.verifyEqual(ulmo.slepian.glmalpha(t.Region, 2, BeQuiet = true), G);
            t.verifyEqual(ulmo.slepian.kernelcp(t.Region, 2, BeQuiet = true), kernel);
            t.verifyEqual(reads.names(), ["shannon_number", "slep_eigval", "slep_basis", "localisation_kernel"]);
        end

        function partialOutputsMatchFullCall(t)
            % Every output count must retain the same order and diagnostic shapes.
            for region = {t.Region, 60}
                args = {region{1}, 2, 'Truncation', 2, 'BeQuiet', true};
                expected = cell(1, 8);
                [expected{:}] = ulmo.slepian.glmalpha(args{:});
                t.verifySize(expected{1}, [9 2]);
                t.verifySize(expected{2}, [1 2]);
                t.verifySize(expected{3}, [9 1]);
                t.verifySize(expected{4}, [9 1]);
                t.verifySize(expected{5}, [1 1]);
                if isnumeric(region{1})
                    t.verifySize(expected{6}, [2 3]);
                    t.verifySize(expected{7}, [1 2]);
                    t.verifySize(expected{8}, [1 2]);
                else
                    for iOutput = 6:8
                        t.verifyEmpty(expected{iOutput});
                    end
                end
                for nOutputs = 1:8
                    actual = cell(1, nOutputs);
                    [actual{:}] = ulmo.slepian.glmalpha(args{:});
                    t.verifyEqual(actual, expected(1:nOutputs));
                end
            end
        end

        function readsDegreesWithoutOrders(t)
            % A three-output call reads the degree coordinate but stops before order.
            [G, V, degrees] = ulmo.slepian.glmalpha(t.Region, 2, BeQuiet = true);
            reads = recordNcReads(t, "netcdf.getVar");
            [basis, values, actual] = ulmo.slepian.glmalpha(t.Region, 2, ...
                Truncation = 2, BeQuiet = true);
            t.verifyEqual({basis, values, actual}, {G(:, 1:2), V(1:2), degrees});
            t.verifyEqual(reads.names(), ["shannon_number", "slep_eigval", "slep_basis", "sh_degree"]);
        end

        function readsOnlyLeadingGeographicalModes(t)
            % Verify the actual ranges read for a small selection from a large basis.
            folder = fullfile(t.Folder, 'GLMALPHA');
            mkdir(folder);
            G = reshape(1:625^2, 625, 625);
            V = (625:-1:1) / 625;
            writeBasisFixture(folder, t.Region.Id, G, V, sum(V));
            reads = recordNcReads(t, "netcdf.getVar");
            [basis, values] = ulmo.slepian.glmalpha(t.Region, 24, Truncation = 3, SaveData = false, BeQuiet = true);
            t.verifyEqual(basis, G(:, 1:3));
            t.verifyEqual(values, V(1:3));
            t.verifyEqual(reads.names(), ["shannon_number", "slep_eigval", "slep_basis"]);
            reads.verifySlab('slep_basis', [1 1], [625 3]);
            reads.verifySlab('slep_eigval');
        end

        function shannonReadsOnlyRetainedModes(t, reader)
            % Read the saved scalar once, before any basis columns.
            folder = fullfile(t.Folder, 'GLMALPHA');
            mkdir(folder);
            G = reshape(1:625^2, 625, 625);
            V = [0.98; 0.95; 0.91; zeros(622, 1)];
            N = sum(V);
            writeBasisFixture(folder, t.Region.Id, G, V, N);
            % Add the identifier once before measuring selective reads.
            prepared = ulmo.slepian.glmalpha(t.Region, 24, Truncation = 1, BeQuiet = true);
            t.verifyEqual(prepared, G(:, 1));
            reads = recordNcReads(t, "netcdf.getVar");
            switch reader
                case "basisOnly"
                    basis = ulmo.slepian.glmalpha(t.Region, 24, Truncation = "Shannon", ...
                        SortByConcentration = false, BeQuiet = true);
                case "prepare"
                    GVN = prepareslepianbasis(t.Region, 24);
                    [basis, values, shannon] = GVN{:};
                    t.verifyEqual(values, V(1:3));
                case "project"
                    plm = zeros(addmup(24), 4);
                    [~, values, shannon, ~, basis] = plm2slep_new(plm, t.Region, 24, ...
                        J = "Shannon", NoSort = true, BeQuiet = true);
                    t.verifyEqual(values, V(1:3).');
            end
            t.verifyEqual(basis, G(:, 1:3));
            reads.verifySlab('slep_basis', [1 1], [625 3]);
            expected = ["shannon_number", "slep_eigval", "slep_basis"];
            reads.verifySlab('slep_eigval');
            if reader ~= "basisOnly"
                t.verifyEqual(shannon, N);
                expected = [expected, "sh_degree", "sh_order"];
            end
            t.verifyEqual(reads.names(), expected);
        end

        function shannonMissUsesOneKernelAndSavesFullBasis(t, incomplete)
            % A missing or incomplete complement requires one kernel read.
            kernel = ulmo.slepian.kernelcp(t.Region, 4, BeQuiet = true);
            folder = fullfile(t.Folder, 'GLMALPHA');
            file = fullfile(folder, "GLMALPHA-" + t.Region.Id + "-L1_4-anti.nc");
            if incomplete
                mkdir(folder);
                ulmo.nc.writeVariable(file, 'max_slep_mode', int32(24));
            end

            reads = recordNcReads(t, "netcdf.getVar");
            args = {t.Region, [1 4], 'Complement', true, 'BeQuiet', true};
            [G, V, EL, EM, N] = ulmo.slepian.glmalpha(args{:}, Truncation = "Shannon");
            % Requesting the fifth kernel output includes the boundary coordinates.
            t.verifyEqual(reads.names(), ["localisation_kernel", "lon", "lat"]);
            t.verifyEqual(N, 24 - trace(kernel(2:end, 2:end)), AbsTol = 1e-12);
            t.assertSize(G, [25 round(N)]);
            t.verifyLessThan(round(N), 24);
            created = ulmo.nc.readCreationTime(file);
            [fullG, fullV, degrees, orders, fullN] = ulmo.slepian.glmalpha(args{:}, Truncation = "all");
            t.verifySize(fullG, [25 24]);
            t.verifyEqual({G, V, EL, EM, N}, ...
                {fullG(:, 1:round(N)), fullV(1:round(N)), degrees, orders, fullN});
            t.verifyEqual(ulmo.nc.readCreationTime(file), created);
            t.verifyEqual(nnz(reads.names() == "localisation_kernel"), 1);
        end

        function refreshWithOneModeStoresFullComplement(t)
            % A forced calculation returns one mode but replaces all stored modes.
            args = {t.Region, 2, 'Complement', true, 'BeQuiet', true};
            [G, V, EL, EM, N] = ulmo.slepian.glmalpha(args{:});
            path = fullfile(t.Folder, 'GLMALPHA', "GLMALPHA-" + t.Region.Id + "-L2-anti.nc");
            ncwrite(path, 'slep_basis', zeros(9));
            one = cell(1, 5);
            [one{:}] = ulmo.slepian.glmalpha(args{:}, Truncation = 1, ForceNew = true, SaveData = false);
            t.verifyEqual(one, {G(:, 1), V(1), EL, EM, N});
            t.verifyEqual(ncread(path, 'slep_basis'), zeros(9));
            [one{:}] = ulmo.slepian.glmalpha(args{:}, Truncation = 1, ForceNew = true);
            t.verifyEqual(one, {G(:, 1), V(1), EL, EM, N});
            t.verifyEqual(ncread(path, 'slep_basis'), G);
            t.verifyEqual(ncread(path, 'slep_eigval'), V.');
            t.verifyEqual(ncread(path, 'max_slep_mode'), int32(9));
            t.verifyEqual(ulmo.slepian.glmalpha(args{:}, Truncation = 3), G(:, 1:3));
        end

        function rejectsInvalidModeCountsBeforeWriting(t)
            % Count the modes in the degree range, excluding the zero-padded rows.
            for count = {[], 0, 1.5, Inf, [1 2]}
                t.verifyError(@() ulmo.slepian.glmalpha(t.Region, [1 2], Truncation = count{1}), ...
                    'ULMO:resolveSlepianModeCount:InvalidTruncation');
            end
            t.verifyError(@() ulmo.slepian.glmalpha(t.Region, [1 2], Truncation = 9), ...
                'ULMO:resolveSlepianModeCount:TooManyModes');
            t.verifyFalse(isfolder(fullfile(t.Folder, 'GLMALPHA')));
            t.verifyFalse(isfolder(fullfile(t.Folder, 'KERNELC')));
        end

        function quadratureUsesEffectiveNodeCount(t)
            % Degrees 4 and 5 use the same three nodes at Lmax = 2.
            folder = fullfile(t.Folder, 'KERNELC');
            path = fullfile(folder, "KERNELC-" + t.Region.Id + "-L2-G3.nc");
            kernel = ulmo.slepian.kernelcp(t.Region, 2, QuadratureDegree = 1, ...
                RotateBack = true, BeQuiet = true);
            t.verifyEqual(ncreadatt(path, '/', 'quadrature_degree'), int32(4));
            t.verifyEqual(ncreadatt(path, '/', 'quadrature_node_count'), int32(3));
            t.verifyEqual(ncreadatt(path, '/', 'rotated_back'), uint8(0));
            created = ulmo.nc.readCreationTime(path);
            ncwrite(path, 'localisation_kernel', 2 * kernel);
            hit = ulmo.slepian.kernelcp(t.Region, 2, QuadratureDegree = 5, BeQuiet = true);
            t.verifyEqual(hit, 2 * kernel);
            t.verifyEqual(ulmo.nc.readCreationTime(path), created);
            other = ulmo.slepian.kernelcp(t.Region, 2, QuadratureDegree = 6, BeQuiet = true);
            t.verifyNotEqual(other, hit);
            t.verifyTrue(isfile(fullfile(folder, "KERNELC-" + t.Region.Id + "-L2-G4.nc")));
        end

        function patchNamesAndDegreeZero(t)
            % Circular angles use degrees. Rectangular angles retain the input radians.
            folder = fullfile(t.Folder, 'KERNELC');
            for angles = {[90 75 30], [102.5 -75.25 30.125]}
                args = {'patch', 0, 'PatchParameters', deg2rad(angles{1}), 'BeQuiet', true};
                [kernel, XY] = ulmo.slepian.kernelcp(args{:});
                [cached, outline] = ulmo.slepian.kernelcp(args{:});
                t.verifyEqual({cached, outline}, {kernel, XY});
            end
            t.verifyTrue(isfile(fullfile(folder, 'KERNELC-Cap30X75Y0-L0-G101.nc')));
            t.verifyTrue(isfile(fullfile(folder, 'KERNELC-Cap30p125Xn75p25Yn12p5-L0-G101.nc')));
            kernel = ulmo.slepian.kernelcp('sqpatch', 0, PatchParameters = [0.5 1.5 -0.25 1], BeQuiet = true);
            path = fullfile(folder, 'KERNELC-SqPatch0p5_1p5_n0p25_1-L0-G101.nc');
            t.verifyEqual(ncread(path, 'localisation_kernel'), kernel);
            [G, V, EL, EM, N] = ulmo.slepian.glmalpha(t.Region, 0, BeQuiet = true);
            cached = cell(1, 5);
            [cached{:}] = ulmo.slepian.glmalpha(t.Region, 0, BeQuiet = true);
            t.verifyEqual(cached, {G, V, EL, EM, N});
        end

        function ignoresMatAndReplacesIncompleteKernel(t)
            % A MAT kernel must survive both a miss and a netCDF replacement.
            folder = fullfile(t.Folder, 'KERNELC');
            mkdir(folder);
            legacy = fullfile(folder, "WREG-" + t.Region.Id + "-1.mat");
            Klmlmp = 42 * eye(4);
            XY = t.Region.Lonlat;
            K1 = 0;
            K = 0;
            save(legacy, 'Klmlmp', 'XY', 'K1', 'K');
            args = {t.Region, 1, 'BeQuiet', true};
            kernel = ulmo.slepian.kernelcp(args{:});
            t.verifyNotEqual(kernel, Klmlmp);
            path = fullfile(folder, "KERNELC-" + t.Region.Id + "-L1-G101.nc");
            created = ulmo.nc.readCreationTime(path);
            ncwrite(path, 'localisation_kernel', 2 * kernel);
            t.verifyEqual(ulmo.slepian.kernelcp(args{:}), 2 * kernel);
            id = netcdf.open(path, 'WRITE');
            netcdf.renameVar(id, netcdf.inqVarID(id, 'lat'), 'bad');
            netcdf.close(id);
            t.verifyEqual(ulmo.slepian.kernelcp(args{:}, SaveData = false), kernel);
            t.verifyFalse(ulmo.nc.hasVariables(path, "lat"));
            t.verifyEqual(ulmo.slepian.kernelcp(args{:}), kernel);
            t.verifyTrue(ulmo.nc.hasVariables(path, "lat"));
            t.verifyGreaterThan(ulmo.nc.readCreationTime(path), created);
            t.verifyEqual(load(legacy, 'Klmlmp').Klmlmp, Klmlmp);
        end

        function repairsBasisFromUnchangedKernel(t)
            % Missing scalar metadata requires a new basis but no new kernel.
            folder = fullfile(t.Folder, 'GLMALPHA');
            mkdir(folder);
            path = writeBasisFixture(folder, t.Region.Id, eye(9), ones(9, 1));
            kernel = ulmo.slepian.kernelcp(t.Region, 2, BeQuiet = true);
            kernelPath = fullfile(t.Folder, 'KERNELC', "KERNELC-" + t.Region.Id + "-L2-G101.nc");
            created = ulmo.nc.readCreationTime(kernelPath);
            ncwrite(kernelPath, 'localisation_kernel', 0.5 * kernel);
            [G, V, ~, ~, N] = ulmo.slepian.glmalpha(t.Region, 2, BeQuiet = true);
            t.verifyEqual(N, trace(kernel) / 2, AbsTol = 1e-12);
            t.verifyEqual(ncread(path, 'shannon_number'), N);
            t.verifyEqual(ulmo.nc.readCreationTime(kernelPath), created);
            saved = ulmo.nc.readCreationTime(path);
            delete(kernelPath);
            [cached, values] = ulmo.slepian.glmalpha(t.Region, 2, BeQuiet = true);
            t.verifyEqual({cached, values}, {G, V});
            t.verifyEqual(ulmo.nc.readCreationTime(path), saved);
            t.verifyFalse(isfile(kernelPath));
        end

        function failedReplacementCleansTemporaryFiles(t)
            % A directory at the destination must never absorb the temporary file.
            folder = fullfile(t.Folder, 'KERNELC');
            mkdir(fullfile(folder, "KERNELC-" + t.Region.Id + "-L1-G101.nc"));
            t.verifyError(@() ulmo.slepian.kernelcp(t.Region, 1, BeQuiet = true), ...
                'ULMO:kernelcp:InvalidDestination');
            files = dir(fullfile(folder, '**', '*'));
            t.verifyTrue(all([files.isdir]));
            folder = fullfile(t.Folder, 'GLMALPHA');
            mkdir(fullfile(folder, 'GLMALPHA-Cap20-L2.nc'));
            t.verifyError(@() ulmo.slepian.glmalpha(20, 2, BeQuiet = true), ...
                'ULMO:glmalpha:InvalidDestination');
            files = dir(fullfile(folder, '**', '*'));
            t.verifyTrue(all([files.isdir]));
        end
    end
end

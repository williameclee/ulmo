%% SLEPIANHASHTEST - Checks basis identity, source kernels and metadata reads.
%
% Created by
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

classdef slepianHashTest < matlab.unittest.TestCase
    properties
        Folder
        Region
        BasisFolder
        KernelFolder
    end

    methods (TestMethodSetup)
        function isolate(t)
            import matlab.unittest.fixtures.*
            t.Folder = t.applyFixture(TemporaryFolderFixture).Folder;
            t.applyFixture(EnvironmentVariableFixture('IFILES', t.Folder));
            t.applyFixture(PathFixture(fullfile(fileparts(mfilename('fullpath')), 'fixtures')));
            t.Region = ulmo.GeoRegion('xyzs2slepregionfixture');
            t.BasisFolder = fullfile(t.Folder, 'GLMALPHA');
            t.KernelFolder = fullfile(t.Folder, 'KERNELC');
            mkdir(t.BasisFolder);
            mkdir(t.KernelFolder);
            mkdir(fullfile(t.Folder, 'EARTHMODELS', 'CONSTANTS'));
            Earth.Radius = 6371000;
            Earth.DegDis = Earth.Radius * pi / 180;
            save(fullfile(t.Folder, 'EARTHMODELS', 'CONSTANTS', 'Earth.mat'), 'Earth');
        end
    end

    methods (Test)
        function metadataMissDoesNoWork(t)
            % A hash alone cannot make an incomplete cache usable.
            reads = recordNcReads(t, "netcdf.getVar");
            for incomplete = [false true]
                if incomplete
                    basis = writeBasisFixture(t.BasisFolder, t.Region.Id, eye(4), ones(4, 1));
                    ncwriteatt(basis, '/', 'slep_basis_hash', char(ulmo.util.hashArray(1)));
                    kernel = fullfile(t.KernelFolder, "KERNELC-" + t.Region.Id + "-L1-G101.nc");
                    ulmo.nc.writeVariable(kernel, 'localisation_kernel', eye(4), Dimensions={'row', 'col'});
                    ncwriteatt(kernel, '/', 'kernel_hash', char(ulmo.util.hashArray(eye(4))));
                end
                outputs = cell(1, 5);
                [outputs{:}] = ulmo.slepian.glmalpha(t.Region, 1, ReadMetadataOnly=true);
                t.verifyTrue(all(cellfun(@isempty, outputs)));
                [outputs{1:2}] = ulmo.slepian.kernelcp(t.Region, 1, ReadMetadataOnly=true);
                t.verifyTrue(all(cellfun(@isempty, outputs)));
                [basis, count, digest] = prepareslepianbasis(t.Region, 1, ReadMetadataOnly=true);
                t.verifyTrue(isempty(basis) && isempty(digest) && isempty(count));
                t.verifyNumElements(dir(fullfile(t.Folder, '**', '*.nc')), 2 * incomplete);
            end
            t.verifyEmpty(reads.names());
            t.verifyFalse(isfile(fullfile(t.Folder, 'gausslegendrecof.mat')));
        end

        function sourcePrecedesComplementAndBandSelection(t)
            % The source hash uses every degree, even for a truncated complement.
            args = {t.Region, [1 2], 'Complement', true, 'BeQuiet', true};
            [G, V, N, ~, digest] = ulmo.slepian.glmalpha(args{:}, Truncation=2);
            basis = fullfile(t.BasisFolder, "GLMALPHA-" + t.Region.Id + "-L1_2-anti.nc");
            kernel = fullfile(t.KernelFolder, "KERNELC-" + t.Region.Id + "-L2-G101.nc");
            source = ulmo.util.hashArray(ncread(kernel, 'localisation_kernel'));
            t.verifyEqual(string(ncreadatt(kernel, '/', 'kernel_hash')), source);
            t.verifyEqual(string(ncreadatt(basis, '/', 'kernel_hash')), source);
            fullG = ncread(basis, 'slep_basis');
            fullV = ncread(basis, 'slep_eigval');
            t.verifyEqual(G, fullG(:, 1:2));
            t.verifyEqual(V, fullV(1:2).');
            t.verifyEqual(digest, expectedHash(fullG, fullV));
            t.verifyEqual(string(ncreadatt(basis, '/', 'slep_basis_hash')), digest);

            reads = recordNcReads(t, "netcdf.getVar");
            outputs = cell(1, 5);
            [outputs{:}] = ulmo.slepian.glmalpha(args{:}, ReadMetadataOnly=true);
            t.verifyEmpty(outputs{1});
            t.verifyEmpty(outputs{2});
            t.verifyEqual(outputs{3}, N);
            t.verifyEqual(outputs{4}, size(fullG, 2));
            t.verifyEqual(outputs{5}, digest);
            [K, actual] = ulmo.slepian.kernelcp(t.Region, 2, ReadMetadataOnly=true);
            t.verifyEmpty(K);
            t.verifyEqual(actual, source);
            t.verifyEqual(reads.names(), "shannon_number");
        end

        function missingAndReplacedKernel(t)
            % Neither a missing kernel nor a different saved hash replaces the basis.
            args = {t.Region, 1, 'BeQuiet', true};
            [G, ~, ~, ~, digest] = ulmo.slepian.glmalpha(args{:});
            basis = fullfile(t.BasisFolder, "GLMALPHA-" + t.Region.Id + "-L1.nc");
            kernel = fullfile(t.KernelFolder, "KERNELC-" + t.Region.Id + "-L1-G101.nc");
            before = readBytes(basis);
            delete(kernel);
            delete(fullfile(t.Folder, 'gausslegendrecof.mat'));
            t.verifyEqual(ulmo.slepian.glmalpha(args{:}), G);
            [~, count, actual] = prepareslepianbasis(t.Region, 1, "all", ReadMetadataOnly=true);
            t.verifyEqual({actual, count}, {digest, 4});
            t.verifyFalse(isfile(kernel));
            t.verifyFalse(isfile(fullfile(t.Folder, 'gausslegendrecof.mat')));

            replacement = eye(4);
            writeKernelFixture(t.KernelFolder, t.Region.Id, replacement, t.Region.Lonlat);
            % Unknown kernel identity must not trigger a matrix read or backfill.
            reads = recordNcReads(t, "netcdf.getVar");
            t.verifyWarningFree(@() prepareslepianbasis(t.Region, 1, ReadMetadataOnly=true));
            t.verifyEqual(reads.names(), "shannon_number");
            t.verifyFalse(hasAttribute(kernel, "kernel_hash"));
            ncwriteatt(kernel, '/', 'kernel_hash', char(ulmo.util.hashArray(replacement)));
            saved = readBytes(kernel);
            warningId = 'ULMO:glmalpha:KernelHashMismatch';
            t.verifyWarning(@() prepareslepianbasis(t.Region, 1, ReadMetadataOnly=true), warningId);
            cached = t.verifyWarning(@() ulmo.slepian.glmalpha(args{:}), warningId);
            t.verifyEqual(cached, G);
            t.verifyFalse(any(reads.names() == "localisation_kernel"));
            t.verifyEqual(readBytes(basis), before);
            t.verifyEqual(readBytes(kernel), saved);
        end

        function convertedFilesRetainPrecisionAndCreationTime(t)
            % Convert single-precision MAT data to the netCDF layout without hashes.
            G = single(diag([-1 1 -1 1]));
            V = single([0.9 0.7 0.5 0.4]);
            Klmlmp = single(eye(4) / 2);
            matFile = fullfile(t.Folder, 'original.mat');
            save(matFile, 'G', 'V', 'Klmlmp');
            original = load(matFile);
            basis = writeBasisFixture(t.BasisFolder, t.Region.Id, original.G, original.V, 2.5);
            kernel = writeKernelFixture(t.KernelFolder, t.Region.Id, original.Klmlmp, t.Region.Lonlat);
            ulmo.nc.writeCreationTime(basis);
            ulmo.nc.writeCreationTime(kernel);
            created = [ulmo.nc.readCreationTime(basis), ulmo.nc.readCreationTime(kernel)];
            before = {readBytes(basis), readBytes(kernel)};
            [empty, count, digest] = prepareslepianbasis(t.Region, 1, ReadMetadataOnly=true);
            t.verifyTrue(isempty(empty) && isempty(digest) && isempty(count));
            [~, source] = ulmo.slepian.kernelcp(t.Region, 1, ReadMetadataOnly=true);
            t.verifyEmpty(source);
            [K, source] = ulmo.slepian.kernelcp(t.Region, 1, SaveData=false, BeQuiet=true);
            t.verifyEqual({K, source}, {Klmlmp, ulmo.util.hashArray(Klmlmp)});
            missingKernelWarning = 'ULMO:glmalpha:MissingKernelHash';
            [selected, count, digest] = t.verifyWarning( ...
                @() prepareslepianbasis(t.Region, 1, 1, SaveData=false), missingKernelWarning);
            t.verifyEqual(digest, expectedHash(G, V(:)));
            t.verifyEqual(count, 1);
            t.verifyEqual(selected, {double(G(:, 1)), V(1), 2.5});
            t.verifyEqual({readBytes(basis), readBytes(kernel)}, before);

            % Ordinary reads without hash outputs add just the missing attributes.
            t.verifyEqual(ulmo.slepian.kernelcp(t.Region, 1, BeQuiet=true), Klmlmp);
            reads = recordNcReads(t, "netcdf.getVar");
            t.verifyEqual(t.verifyWarning( ...
                @() ulmo.slepian.glmalpha(t.Region, 1, Truncation=2, BeQuiet=true), ...
                missingKernelWarning), G(:, 1:2));
            reads.verifySlab('slep_basis');
            t.verifyEqual(string(ncreadatt(kernel, '/', 'kernel_hash')), source);
            t.verifyEqual(string(ncreadatt(basis, '/', 'slep_basis_hash')), digest);
            t.verifyFalse(hasAttribute(basis, "kernel_hash"));
            t.verifyEqual([ulmo.nc.readCreationTime(basis), ulmo.nc.readCreationTime(kernel)], created);
            [empty, count, savedHash] = t.verifyWarning( ...
                @() prepareslepianbasis(t.Region, 1, ReadMetadataOnly=true), missingKernelWarning);
            t.verifyEqual({empty, savedHash, count}, {{}, digest, 3});
            [~, count, savedHash] = t.verifyWarning( ...
                @() prepareslepianbasis(t.Region, 1, 2, ReadMetadataOnly=true), missingKernelWarning);
            t.verifyEqual({savedHash, count}, {digest, 2});
        end

        function countWithoutHashKeepsSelectiveReads(t)
            % A request for the count alone should not require the full basis.
            file = writeBasisFixture(t.BasisFolder, "Cap30", eye(4), [0.9; 0.5; 0.5; 0.1], 2);
            reads = recordNcReads(t, "netcdf.getVar");
            [basis, count] = prepareslepianbasis(30, 1, "Shannon", SaveData=false);
            t.verifyEqual(count, 2);
            t.verifySize(basis{1}, [4 2]);
            reads.verifySlab('slep_basis', [1 1], [4 2]);
            t.verifyFalse(hasAttribute(file, "slep_basis_hash"));
        end

        function hashIncludesUnselectedModes(t)
            % Changing an unselected sign or eigenvalue changes the full identifier.
            G = eye(4);
            V = [1; 0.75; 0.5; 0.25];
            file = writeBasisFixture(t.BasisFolder, t.Region.Id, G, V, 2.5);
            args = {t.Region, 1, 1, {}, 'SaveData', false};
            missingKernelWarning = 'ULMO:glmalpha:MissingKernelHash';
            [initial, ~, original] = t.verifyWarning( ...
                @() prepareslepianbasis(args{:}), missingKernelWarning);
            G(:, 4) = -G(:, 4);
            ncwrite(file, 'slep_basis', G);
            [selected, ~, changedG] = t.verifyWarning( ...
                @() prepareslepianbasis(args{:}), missingKernelWarning);
            t.verifyEqual(selected, initial);
            t.verifyNotEqual(changedG, original);
            V(4) = 0.1;
            ncwrite(file, 'slep_eigval', V);
            [selected, ~, changedV] = t.verifyWarning( ...
                @() prepareslepianbasis(args{:}), missingKernelWarning);
            t.verifyEqual(selected, initial);
            t.verifyNotEqual(changedV, changedG);
            t.verifyEqual(changedV, expectedHash(G, V));
            t.verifyFalse(hasAttribute(file, "slep_basis_hash"));
        end

        function freshHashesWithoutSaving(t)
            % Unsaved results have the same identifiers as the full arrays in memory.
            args = {t.Region, 1, 'SaveData', false, 'BeQuiet', true};
            [K, source] = ulmo.slepian.kernelcp(args{:});
            t.verifyEqual(source, ulmo.util.hashArray(K));
            [G, V, ~, ~, digest] = ulmo.slepian.glmalpha(args{:});
            t.verifyEqual(digest, expectedHash(G, V(:)));
            t.verifyEmpty(dir(fullfile(t.Folder, '**', '*.nc')));
            t.verifyFalse(isfile(fullfile(t.Folder, 'gausslegendrecof.mat')));
        end

        function capHashUsesStoredOrder(t)
            % The stored signed-order groups precede concentration sorting.
            [G, V, N, ~, digest] = ulmo.slepian.glmalpha(60, 3, ...
                SortByConcentration=false, BeQuiet=true);
            file = fullfile(t.BasisFolder, 'GLMALPHA-Cap60-L3.nc');
            t.verifyEqual(digest, expectedHash(G, V(:)));
            t.verifyFalse(hasAttribute(file, "kernel_hash"));
            [prepared, count, actual] = prepareslepianbasis(60, 3, 2);
            [~, order] = sort(V, 'descend');
            t.verifyEqual({actual, count}, {digest, 2});
            t.verifyEqual(prepared, {G(:, order(1:2)), V(order(1:2)).', N});
            [~, count, actual] = prepareslepianbasis(60, 3, "all", ReadMetadataOnly=true);
            t.verifyEqual({actual, count}, {digest, 16});
            t.verifyEmpty(dir(fullfile(t.KernelFolder, '*.nc')));
        end

        function centredCapHashPrecedesTiedSelection(t)
            % The hash must identify all rotated columns, including omitted modes.
            isolateWorkerIfiles(t, t.Folder);
            args = {50, [2 4], 'CapCentre', [141 38], 'BeQuiet', true};
            [G, ~, N, count, digest] = ulmo.slepian.glmalpha(args{:}, Truncation="Shannon+ties");
            file = fullfile(t.BasisFolder, 'GLMALPHA-Cap50X141Y38-L2_4.nc');
            t.verifyEqual(digest, expectedHash(ncread(file, 'slep_basis'), ncread(file, 'slep_eigval')));
            t.verifyFalse(hasAttribute(file, "kernel_hash"));
            t.verifyEqual([round(N), count, size(G, 2)], [4 5 5]);

            reads = recordNcReads(t, "netcdf.getVar");
            [~, ~, ~, count, actual] = ulmo.slepian.glmalpha(args{:}, ...
                Truncation="Shannon+ties", ReadMetadataOnly=true);
            t.verifyEqual({actual, count}, {digest, 5});
            t.verifyEqual(reads.names(), ["shannon_number", "slep_eigval"]);
        end

        function metadataCountsIncludeTiesOnlyWhenRequested(t)
            % Resolve a tie without reading any coefficient columns.
            writeBasisFixture(t.BasisFolder, "Cap30", eye(4), [0.9; 0.5; 0.5; 0.1], 2);
            [selected, count, digest] = prepareslepianbasis(30, 1, "Shannon+ties");
            t.verifyEqual([count, size(selected{1}, 2)], [3 3]);
            [~, ~, ~, tiedCount] = ulmo.slepian.glmalpha(30, 1, ...
                Truncation="Shannon+ties", ReadMetadataOnly=true);
            t.verifyEqual(tiedCount, count);
            reads = recordNcReads(t, "netcdf.getVar");
            [~, plainCount, plainHash] = prepareslepianbasis(30, 1, "Shannon", ReadMetadataOnly=true);
            t.verifyEqual({plainHash, plainCount}, {digest, 2});
            t.verifyEqual(reads.names(), "shannon_number");
            [empty, tiedCount, tiedHash] = prepareslepianbasis(30, 1, "Shannon+ties", ReadMetadataOnly=true);
            t.verifyEqual({empty, tiedHash, tiedCount}, {{}, digest, count});
            t.verifyEqual(reads.names(), ["shannon_number", "shannon_number", "slep_eigval"]);
        end

        function suppliedBasisBypassesFiles(t)
            % No standard basis identity can be inferred from a supplied subset.
            G = eye(4);
            supplied = {[-G(:, 2) G(:, 1)], [0.3; 0.8], 1.4};
            [selected, count, digest] = prepareslepianbasis(t.Region, 1, "all", supplied);
            t.verifyEqual(selected, supplied);
            t.verifyEmpty(digest);
            t.verifyEqual(count, 2);
            [selected, count, digest] = prepareslepianbasis(t.Region, 1, 1, supplied, ReadMetadataOnly=true);
            t.verifyTrue(isempty(selected) && isempty(digest) && isempty(count));
            t.verifyEmpty(dir(fullfile(t.Folder, '**', '*.nc')));
        end
    end
end

function digest = expectedHash(G, V)
    identifiers = ulmo.util.hashArray(G) + ulmo.util.hashArray(V);
    digest = ulmo.util.hashArray(uint8(char(identifiers)));
end

function present = hasAttribute(file, name)
    info = ncinfo(file);
    present = ~isempty(info.Attributes) && any(string({info.Attributes.Name}) == name);
end

function bytes = readBytes(file)
    fileId = fopen(file, 'r');
    cleanup = onCleanup(@() fclose(fileId));
    bytes = fread(fileId, Inf, '*uint8');
end

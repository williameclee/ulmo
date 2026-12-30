%% SLEPIANCACHEWRITESTEST - Verifies geographic basis and kernel cache controls.
% Isolated data roots cover fresh calculations, cached reads and forced
% calculations without creating or replacing basis, kernel or quadrature files.
%
% Created by
%   2026/11/05, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

classdef slepianCacheWritesTest < matlab.unittest.TestCase

    properties
        Folder
        Polygon = [0 -60; 120 -60; 120 60; 0 60; 0 -60]
    end

    properties (TestParameter)
        target = {'basis', 'kernel'}
        saveData = {false, true}
    end

    methods (TestMethodSetup)
        function prepare(t)
            tmp = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            t.Folder = tmp.Folder;
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', t.Folder));

            for folder = ["GLMALPHA", "KERNELC", "LEGENDRE", "EARTHMODELS/CONSTANTS"]
                mkdir(fullfile(t.Folder, folder));
            end

            Earth.Radius = 6371000;
            save(fullfile(t.Folder, 'EARTHMODELS', 'CONSTANTS', 'Earth.mat'), 'Earth');
        end
    end

    methods (Test)
        function namedRegionRefreshesBothCaches(t, saveData)
            % Distinct spectra identify a basis hit, a kernel hit and a fresh calculation.
            t.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(fileparts(mfilename('fullpath')), 'fixtures')));
            name = "xyzs2slepregionfixture";
            region = ulmo.GeoRegion(name);
            XY = region.Lonlat;
            expected = ulmo.slepian.kernelcp(XY, 1, SaveData = false, BeQuiet = true);

            % An incomplete basis must use the existing kernel, even without saving.
            Klmlmp = eye(4) / 2;
            kernelFile = writeKernelFixture(fullfile(t.Folder, 'KERNELC'), region.Id, Klmlmp, XY);
            V = ones(1, 4) / 4;
            [EM, EL] = addmout(1);
            basisFile = writeBasisFixture(fullfile(t.Folder, 'GLMALPHA'), region.Id, eye(4), V);
            before = snapshot(t.Folder);
            [~, values] = ulmo.slepian.glmalpha(name, 1, SaveData = false, BeQuiet = true);
            t.verifyEqual(values, diag(Klmlmp).');
            t.verifyEqual(snapshot(t.Folder), before);

            % A complete basis takes precedence over the kernel.
            ulmo.nc.writeVariable(basisFile, 'shannon_number', sum(V));
            % Add the missing hash before checking that subsequent hits leave the files intact.
            t.verifyEqual(ulmo.slepian.glmalpha(name, 1, BeQuiet = true), eye(4));
            before = snapshot(t.Folder);
            [~, values] = ulmo.slepian.glmalpha(name, 1, BeQuiet = true);
            t.verifyEqual(values, V);
            t.verifyEqual(snapshot(t.Folder), before);

            % A forced calculation bypasses both files. Mode signs are arbitrary.
            [basis, values, shannonNumber] = ulmo.slepian.glmalpha( ...
                name, 1, ForceNew = true, SaveData = saveData, BeQuiet = true);
            [~, ~, ~, ~, ~, ~, ~, ~, toBasis] = addmon(1);
            t.verifyEqual(basis * diag(values) * basis', expected(toBasis, toBasis), AbsTol = 1e-12);
            t.verifyEqual(shannonNumber, trace(expected), AbsTol = 1e-12);

            if saveData
                t.verifyEqual(ncread(kernelFile, 'localisation_kernel'), expected, AbsTol = 1e-12);
                t.verifyEqual(string(ncreadatt(kernelFile, '/', 'region_id')), string(region.Id));
                t.verifyEqual([ncread(kernelFile, 'lon'), ncread(kernelFile, 'lat')], XY);
                t.verifyEqual(ncread(basisFile, 'sh_degree'), int32(EL));
                t.verifyEqual(ncread(basisFile, 'sh_order'), int32(EM));
                t.verifyEqual(ncread(basisFile, 'slep_basis'), basis);
                t.verifyEqual(ncread(basisFile, 'slep_eigval'), values.');
                t.verifyEqual(ncread(basisFile, 'shannon_number'), shannonNumber);
            else
                t.verifyEqual(snapshot(t.Folder), before);
            end
        end

        function freshCalculationDoesNotWrite(t, target)
            before = snapshot(t.Folder);
            unsaved = t.calculate(target, SaveData = false);
            t.verifyEqual(snapshot(t.Folder), before);
            saved = t.calculate(target);
            t.verifyEqual(unsaved, saved, AbsTol = 1e-12);
            t.verifyGreaterThan(size(snapshot(t.Folder), 1), size(before, 1));
            t.verifyTrue(isfile(fullfile(t.Folder, 'gausslegendrecof.mat')));
        end

        function outlineUsesOnlyVertices(t)
            % The same outline identifies the kernel and basis without a text label.
            id = "Outline" + hash(t.Polygon, 'sha1');
            t.calculate('basis');
            path = fullfile(t.Folder, 'KERNELC', "KERNELC-" + id + "-L1-G101.nc");
            t.verifyEqual(string(ncreadatt(path, '/', 'region_id')), id);
            t.verifyEqual([ncread(path, 'lon'), ncread(path, 'lat')], t.Polygon);
            t.verifyTrue(isfile(fullfile(t.Folder, 'GLMALPHA', "GLMALPHA-" + id + "-L1.nc")));
            t.verifyError(@() ulmo.slepian.kernelcp(t.Polygon, 1, "test-outline"), ...
                'MATLAB:TooManyInputs');
        end

        function ignoresRetiredKernelFolder(t)
            expected = t.calculate('kernel');
            files = dir(fullfile(t.Folder, 'KERNELC', '*.nc'));
            t.assertNumElements(files, 1);
            currentFile = fullfile(files.folder, files.name);
            retiredFolder = fullfile(t.Folder, 'KERNELCP');
            mkdir(retiredFolder);
            retiredFile = fullfile(retiredFolder, files.name);
            movefile(currentFile, retiredFile);
            ncwrite(retiredFile, 'localisation_kernel', 42 * eye(4));

            actual = t.calculate('kernel', SaveData=false);
            t.verifyEqual(actual, expected, AbsTol=1e-12);
            t.verifyFalse(isfile(currentFile));
        end

        function cachedAndForcedRequestsPreserveFiles(t, target)
            saved = t.calculate(target);
            before = snapshot(t.Folder);
            cached = t.calculate(target, SaveData = false);
            t.verifyEqual(cached, saved);
            t.verifyEqual(snapshot(t.Folder), before);
            rebuilt = t.calculate(target, ForceNew = true, SaveData = false);
            t.verifyEqual(rebuilt, saved, AbsTol = 1e-12);
            t.verifyEqual(snapshot(t.Folder), before);
        end
    end

    methods (Access = private)
        function result = calculate(t, target, varargin)
            if strcmp(target, 'basis')
                [g, v] = ulmo.slepian.glmalpha(t.Polygon, 1, 'BeQuiet', 2, varargin{:});
                result = [g; v(:).'];
            else
                result = ulmo.slepian.kernelcp(t.Polygon, 1, "BeQuiet", 2, varargin{:});
            end
        end
    end
end

function files = snapshot(folder)
    entries = dir(fullfile(folder, '**', '*'));
    entries = entries(~[entries.isdir]);
    files = cell(numel(entries), 2);

    for iFile = 1:numel(entries)
        path = fullfile(entries(iFile).folder, entries(iFile).name);
        files{iFile, 1} = erase(path, folder);
        files{iFile, 2} = readbinary(path);
    end
end

function bytes = readbinary(path)
    fid = fopen(path, 'rb');
    cleanup = onCleanup(@() fclose(fid));
    bytes = fread(fid, Inf, '*uint8');
end

%% SLEPIANCACHEWRITESTEST - Verifies geographic basis and kernel cache controls.
% Isolated data roots cover fresh calculations, cached reads and forced
% calculations without creating or replacing basis, kernel or quadrature files.
%
% Created by
%   2026/11/05, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/26, En-Chi Lee (williameclee@gmail.com)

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
            basisFile = fullfile(t.Folder, 'GLMALPHA', "glmalpha-" + region.Id + "-1-4.mat");
            kernelFile = fullfile(t.Folder, 'KERNELC', "WREG-" + region.Id + "-1.mat");
            XY = region.Lonlat;
            expected = ulmo.slepian.kernelcp(1, XY, SaveData = false, BeQuiet = true);

            % An incomplete basis must use the existing kernel, even without saving.
            Klmlmp = eye(4) / 2;
            K1 = [];
            K = [];
            save(kernelFile, 'Klmlmp', 'XY', 'K1', 'K');
            G = eye(4);
            V = ones(4, 1) / 4;
            [EM, EL] = addmout(1);
            save(basisFile, 'G', 'V', 'EL', 'EM');
            before = snapshot(t.Folder);
            [~, values] = ulmo.slepian.glmalpha(name, 1, SaveData = false, BeQuiet = true);
            t.verifyEqual(values, diag(Klmlmp));
            t.verifyEqual(snapshot(t.Folder), before);

            % A complete basis takes precedence over the kernel.
            N = sum(V);
            save(basisFile, 'N', '-append');
            before = snapshot(t.Folder);
            [~, values] = ulmo.slepian.glmalpha(name, 1, BeQuiet = true);
            t.verifyEqual(values, V);
            t.verifyEqual(snapshot(t.Folder), before);

            % A forced calculation bypasses both files. Mode signs are arbitrary.
            [basis, values, degrees, orders, shannonNumber] = ulmo.slepian.glmalpha( ...
                name, 1, ForceNew = true, SaveData = saveData, BeQuiet = true);
            [~, ~, ~, ~, ~, ~, ~, ~, toBasis] = addmon(1);
            t.verifyEqual(basis * diag(values) * basis', expected(toBasis, toBasis), AbsTol = 1e-12);
            t.verifyEqual(degrees, EL);
            t.verifyEqual(orders, EM);
            t.verifyEqual(shannonNumber, trace(expected), AbsTol = 1e-12);

            if saveData
                kernel = load(kernelFile);
                t.verifyEqual(kernel.Klmlmp, expected, AbsTol = 1e-12);
                t.verifyEqual(kernel.region.Id, region.Id);
                t.verifyEqual(kernel.XY, XY);
                saved = load(basisFile);
                t.verifyEqual(saved.G, basis);
                t.verifyEqual(saved.V, values);
                t.verifyEqual(saved.N, shannonNumber);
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

        function kernelStoresRegion(t)
            t.calculate('kernel');
            files = dir(fullfile(t.Folder, 'KERNELC', '*.mat'));
            t.assertNumElements(files, 1);
            cache = load(fullfile(files.folder, files.name));
            t.verifyEqual(cache.region, t.Polygon);
            t.verifyFalse(isfield(cache, 'domain'));
        end

        function labelledOutlineUsesSameFileForReadAndWrite(t)
            ulmo.slepian.kernelcp(1, t.Polygon, "test-outline", BeQuiet=true);
            file = fullfile(t.Folder, 'KERNELC', 'WREG-test-outline-1.mat');
            cache = load(file, 'region');
            t.verifyEqual(cache.region, t.Polygon);
            Klmlmp = 42;
            save(file, 'Klmlmp', '-append');
            cached = ulmo.slepian.kernelcp(1, t.Polygon, "test-outline", SaveData=false, BeQuiet=true);
            t.verifyEqual(cached, Klmlmp);
        end

        function ignoresRetiredKernelFolder(t)
            expected = t.calculate('kernel');
            files = dir(fullfile(t.Folder, 'KERNELC', '*.mat'));
            t.assertNumElements(files, 1);
            currentFile = fullfile(files.folder, files.name);
            retiredFolder = fullfile(t.Folder, 'KERNELCP');
            mkdir(retiredFolder);
            retiredFile = fullfile(retiredFolder, files.name);
            movefile(currentFile, retiredFile);
            Klmlmp = 42;
            save(retiredFile, 'Klmlmp', '-append');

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
                result = ulmo.slepian.kernelcp(1, t.Polygon, 10, "BeQuiet", 2, varargin{:});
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

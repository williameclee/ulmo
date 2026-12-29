%% SLEPIANREGIONTEST - Checks region dispatch in the three core Slepian routines.
%
% Created by
%   2026/12/11, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

classdef slepianRegionTest < matlab.unittest.TestCase
    properties
        Folder
    end

    properties (TestParameter)
        arcticBuffer = {0, 1}
    end

    methods (TestMethodSetup)
        function isolateCaches(t)
            tmp = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            t.Folder = tmp.Folder;
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', tmp.Folder));
            t.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(fileparts(mfilename('fullpath')), 'fixtures')));
            mkdir(fullfile(tmp.Folder, 'KERNELC'));
            mkdir(fullfile(tmp.Folder, 'EARTHMODELS', 'CONSTANTS'));
            Earth.Radius = 6371000;
            Earth.DegDis = Earth.Radius * pi / 180;
            save(fullfile(tmp.Folder, 'EARTHMODELS', 'CONSTANTS', 'Earth.mat'), 'Earth');
        end
    end

    methods (Test)
        function resolvesPublicFunctionsOutsideCheckout(t)
            % The package and upstream functions must coexist on the MATLAB path.
            root = fileparts(fileparts(mfilename('fullpath')));
            t.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(t.Folder));
            package = fullfile(root, 'toolbox', '+ulmo', '+slepian');
            upstream = fileparts(which('kernelc'));
            t.assertNotEmpty(upstream);

            for name = ["glmalpha", "kernelcp"]
                t.verifyEqual(string(which("ulmo.slepian." + name)), fullfile(package, name + ".m"));
                t.verifyEqual(string(which(name)), fullfile(upstream, name + ".m"));
                t.verifyEmpty(which(name + "_new"));
            end

            for name = ["computeGeographicBasis", "computeAxisymmetricBasis"]
                t.verifyEmpty(which(name));
                t.verifyEmpty(which("ulmo.slepian." + name));
            end

            t.verifyEmpty(which('glmalpha_geographic'));
            t.verifyEmpty(which('glmalpha_axisymmetric'));
        end

        function namedForms(t)
            % The fixture supplies identical vertices for each constructor form.
            name = "xyzs2slepregionfixture";
            region = ulmo.GeoRegion(name);
            basis = eye(4);
            expectedK = ulmo.slepian.kernelcp(region, 1, SaveData = false, BeQuiet = true);
            expectedI = integratebasis_new(basis, region.Lonlat, SaveData = false);

            for spec = {name, {name, 0}, region}
                K = ulmo.slepian.kernelcp(spec{1}, 1, SaveData = false, BeQuiet = true);
                [~, values] = ulmo.slepian.glmalpha(spec{1}, 1, Truncation = 2, SaveData = false, BeQuiet = true);
                I = integratebasis_new(basis, spec{1}, SaveData = false);
                t.verifyEqual(K, expectedK, AbsTol = 1e-12);
                sorted = sort(eig(expectedK), 'descend');
                t.verifyEqual(values, sorted(1:2), AbsTol = 1e-12);
                t.verifyEqual(I, expectedI, AbsTol = 1e-12);
            end
        end

        function namedBandPassRoundTrip(t)
            % A region object must reuse the basis saved under its name.
            name = "xyzs2slepregionfixture";
            region = ulmo.GeoRegion(name);
            [G, V, EL, EM, N, GM2AL, MTAP, IMTAP] = ulmo.slepian.glmalpha( ...
                name, [1, 2], Truncation = 2, BeQuiet = true);
            t.assertSize(G, [9, 2]);
            t.verifyEqual(G(1, :), zeros(1, 2));
            t.verifySize(V, [2, 1]);
            t.verifyEqual({GM2AL, MTAP, IMTAP}, {[], [], []});

            % Truncation selects modes from the full band-pass eigensystem.
            kernelFile = fullfile(t.Folder, 'KERNELC', "KERNELC-" + region.Id + "-L2-G101.nc");
            basisFile = fullfile(t.Folder, 'GLMALPHA', "GLMALPHA-" + region.Id + "-L1_2.nc");
            t.assertTrue(isfile(basisFile));
            t.verifyEqual(ncread(basisFile, 'max_slep_mode'), int32(8));
            t.verifyEqual(ncread(basisFile, 'slep_mode'), int32((1:8)'));
            fullG = ncread(basisFile, 'slep_basis');
            fullV = ncread(basisFile, 'slep_eigval');
            t.verifySize(fullG, [9 8]);
            t.verifyEqual(G, fullG(:, 1:2));
            t.verifyEqual(V, fullV(1:2));
            t.verifyEqual(N, sum(fullV));
            kernel = ncread(kernelFile, 'localisation_kernel');
            band = kernel(2:end, 2:end);
            values = sort(eig(band), 'descend');
            t.verifyEqual(V, values(1:2), AbsTol = 1e-12);
            t.verifyEqual(N, trace(band), AbsTol = 1e-12);

            % A sign change preserves the mode and distinguishes a cache hit from recomputation.
            fullG(:, 1) = -fullG(:, 1);
            ncwrite(basisFile, 'slep_basis', fullG);
            created = ulmo.nc.readCreationTime(basisFile);
            delete(kernelFile);
            cached = cell(1, 8);
            for count = [5, 1, 2, 8]
                [cached{:}] = ulmo.slepian.glmalpha(region, [1, 2], Truncation = count, BeQuiet = true);
                t.verifyEqual(cached, {fullG(:, 1:count), fullV(1:count), EL, EM, N, GM2AL, MTAP, IMTAP});
            end
            t.verifyEqual(ulmo.slepian.glmalpha(region, [1 2], BeQuiet = true), fullG);
            t.verifyEqual(ulmo.slepian.glmalpha(region, [1 2], Truncation = "all", BeQuiet = true), fullG);
            t.verifyEqual(ulmo.nc.readCreationTime(basisFile), created);
            t.verifyFalse(isfile(kernelFile));
            t.verifyNumElements(dir(fullfile(t.Folder, 'GLMALPHA', '*.nc')), 1);
        end

        function geographicBandPass(t)
            % Compare returned modes with the kernel in the same harmonic order.
            outline = [10 0; 20 0; 20 10; 10 10; 10 0];
            named = ulmo.GeoRegion("xyzs2slepregionfixture", Buffer = 1);
            [~, ~, ~, ~, ~, ~, ~, ~, toBasis] = addmon(4);

            for region = {outline, named}
                K = ulmo.slepian.kernelcp(region{1}, 4, SaveData = false, BeQuiet = true);
                K = K(toBasis, toBasis);
                [G, V, degrees, ~, N] = ulmo.slepian.glmalpha(region{1}, [1 4], SaveData = false, BeQuiet = true);
                inBand = degrees >= 1;
                bandK = K(inBand, inBand);
                t.assertSize(G, [25, 24]);
                t.verifyEqual(G(~inBand, :), zeros(1, 24));
                t.verifyEqual(G' * G, eye(24), AbsTol = 1e-12);
                t.verifyEqual(V, sort(eig(bandK), 'descend'), AbsTol = 1e-12);
                t.verifyEqual(bandK * G(inBand, :), G(inBand, :) * diag(V), AbsTol = 1e-12);
                t.verifyEqual(N, trace(bandK), AbsTol = 1e-12);

                [~, lowPass] = ulmo.slepian.glmalpha(region{1}, 4, SaveData = false, BeQuiet = true);
                [~, fromZero] = ulmo.slepian.glmalpha(region{1}, [0 4], SaveData = false, BeQuiet = true);
                t.verifyEqual(fromZero, lowPass, AbsTol = 1e-12);
            end
        end

        function rotatesSquareAndTruncatedBases(t)
            % At degree one, a 90-degree y rotation sends [x,z,y] to [-z,x,y].
            useRotationFixture(t);
            rotation = [1 0 0 0; 0 0 -1 0; 0 1 0 0; 0 0 0 1];
            G = reshape(1:16, 4, 4);

            for nModes = [4 3 1]
                basis = G(:, 1:nModes);
                actual = ulmo.slepian.rotateGp(basis, [0, 90, 0]);
                t.verifyEqual(actual, rotation * basis, AbsTol = 1e-12);
            end

            % The upstream square rotation gives a reference for degrees 1 to 4.
            fullBasis = eye(25);
            angles = [-37, -28, 0];
            unsaved = ulmo.slepian.rotateGp(fullBasis(:, 2:end), angles, SaveData = false);
            t.verifyFalse(isfile(fullfile(t.Folder, 'DLMB', 'dlmb-004.mat')));
            expected = rotateGp(fullBasis, 37, -28);
            actual = ulmo.slepian.rotateGp(fullBasis(:, 2:end), angles);
            t.verifyEqual(unsaved, expected(:, 2:end), AbsTol = 1e-12);
            t.verifyEqual(actual, expected(:, 2:end), AbsTol = 1e-12);
        end

        function explicitEulerAngles(t)
            % Compare both cache paths with one direct rotation per retained mode.
            useRotationFixture(t);
            angles = [37, -28, 61];
            G = reshape(sin(1:100), 25, 4);
            unsaved = ulmo.slepian.rotateGp(G, angles, SaveData = false);
            t.verifyFalse(isfolder(fullfile(t.Folder, 'DLMB')));
            saved = ulmo.slepian.rotateGp(G, angles);
            t.verifyTrue(isfile(fullfile(t.Folder, 'DLMB', 'dlmb-004.mat')));

            [~, ~, ~, field, ~, ~, ~, ~, ~, mapping] = addmon(4);
            coeffs = field(:, 3:4);
            expected = zeros(size(G));

            for iMode = 1:size(G, 2)
                coeffs(mapping) = G(:, iMode);
                rotated = plm2rot([field(:, 1:2), coeffs], 37, -28, 61);
                values = rotated(:, 3:4);
                expected(:, iMode) = values(mapping);
            end

            t.verifyEqual(unsaved, expected, AbsTol = 1e-12);
            t.verifyEqual(saved, expected, AbsTol = 1e-12);
        end

        function polarAxisAndFinalRotation(t)
            % Degree-one coefficients represent the cap axis in [x, z, y] order.
            north = [0; 0; 1; 0];
            lon = 121.48;
            lat = -30.72;
            axis = ulmo.slepian.rotateGp(north, [0, lat - 90, -lon]);
            t.verifyEqual(axis, [0; cosd(lat) * cosd(lon); sind(lat); cosd(lat) * sind(lon)], ...
                AbsTol = 1e-12);
            x = [0; 1; 0; 0];
            t.verifyEqual(ulmo.slepian.rotateGp(x, [0, 0, -90]), [0; 0; 0; 1], AbsTol = 1e-12);
        end

        function angleValidationAndIdentity(t)
            % The identity needs no cache. Supply exactly three angles.
            G = eye(4);
            t.verifyEqual(ulmo.slepian.rotateGp(G, [0, 0, 0]), G);
            t.verifyFalse(isfolder(fullfile(t.Folder, 'DLMB')));
            id = 'ULMO:rotateGp:InvalidAngles';
            t.verifyError(@() ulmo.slepian.rotateGp(G, 30), id);
            t.verifyError(@() ulmo.slepian.rotateGp(G, [10, 20]), id);
            t.verifyError(@() ulmo.slepian.rotateGp(G, [10, 20, 30, 40]), id);
            t.verifyError(@() ulmo.slepian.rotateGp(G, [0, 0, NaN]), ...
            'MATLAB:validators:mustBeFinite');
        end

        function rotatesGeographicBandPass(t, arcticBuffer)
            % Rotate the modes when only the requested Arctic outline is available.
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('COASTS', t.Folder));
            writeArcticCoastlineFixture(t.Folder, [10 60; 20 60; 20 65; 10 65; 10 60]);
            useRotationFixture(t);
            region = ulmo.GeoRegion('arctic', Buffer = arcticBuffer);

            if arcticBuffer > 0
                movefile(fullfile(t.Folder, 'Arctic.mat'), oceanfilename(region));
            end

            K = ulmo.slepian.kernelcp(region.Lonlat, 1, SaveData = false, BeQuiet = true);
            [~, ~, ~, ~, ~, ~, ~, ~, toBasis] = addmon(1);
            K = K(toBasis, toBasis);
            % In degree-one basis order [C11, C10, S11], the Arctic's
            % 90-degree y rotation maps [x,z,y] to [-z,x,y].
            rotation = [0 -1 0; 1 0 0; 0 0 1];
            geographicK = rotation * K(2:4, 2:4) * rotation';
            cacheFolder = fullfile(t.Folder, 'DLMB');

            for saveData = [false, true]
                [G, V] = ulmo.slepian.glmalpha(region, [1 1], SaveData = saveData, BeQuiet = true);
                t.assertSize(G, [4, 3]);
                t.verifyEqual(geographicK * G(2:4, :), G(2:4, :) * diag(V), AbsTol = 1e-12);
                t.verifyEqual(isfolder(cacheFolder), saveData);
                t.verifyEqual(isfile(fullfile(cacheFolder, 'dlmb-001.mat')), saveData);
            end
        end

        function kernelRotationDiagnostics(t)
            % Supply an asymmetric boundary and known angles to the real rotation.
            writelines(["function [XY, lonc, latc] = antarctica(varargin)"
                        "XY = [10 0; 20 0; 18 10; 10 10; 10 0];"
                        "lonc = -37;"
                        "latc = 28;"
                        "end"], fullfile(t.Folder, 'antarctica.m'));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(t.Folder));
            useRotationFixture(t);
            mkdir(fullfile(t.Folder, 'DLMB'));
            dlmb(2);
            args = {'antarctica', 2, 'QuadratureDegree', 200, 'RotateBack', true, 'BeQuiet', true};
            [kernel, XY, K1, K] = ulmo.slepian.kernelcp(args{:});
            path = fullfile(t.Folder, 'KERNELC', 'KERNELC-Antarctica-L2-G101-rotb.nc');
            t.verifyEqual(ncreadatt(path, '/', 'rotated_back'), uint8(1));
            t.verifyEqual(ncread(path, 'rotation_z'), 37);
            t.verifyEqual(ncread(path, 'rotation_y'), 28);
            t.verifyEqual(XY, [10 0; 20 0; 18 10; 10 10; 10 0]);
            t.verifySize(K1, [9 9]);
            t.verifySize(K, [9 9]);
            t.verifyNotEqual(kernel, K1);
            cached = cell(1, 4);
            [cached{:}] = ulmo.slepian.kernelcp(args{:}, SaveData = false);
            t.verifyEqual(cached, {kernel, XY, K1, K});

            % Requesting the boundary alone must skip both rotation matrices.
            reads = recordNcReads(t);
            [hit, vertices] = ulmo.slepian.kernelcp(args{:});
            t.verifyEqual({hit, vertices}, {kernel, XY});
            t.verifyEqual(reads.names(), ["localisation_kernel", "lon", "lat"]);

            % Three outputs compute K1 alone. A later hit must not run the check.
            [~, ~, first] = ulmo.slepian.kernelcp(args{:}, ForceNew = true);
            t.verifyEqual(first, K1);
            t.verifyFalse(ulmo.nc.hasVariables(path, "localisation_kernel_rotation_check"));
            ncwrite(path, 'localisation_kernel_rows_rotated_back', zeros(9));
            [~, ~, first, last] = ulmo.slepian.kernelcp(args{:});
            t.verifyEqual(first, zeros(9));
            t.verifyEqual(last, 0);
        end

        function constructorPrecedenceAndCacheLookup(t)
            % The stored values distinguish a cache hit from a fresh calculation.
            name = 'xyzs2slepregionfixture';
            region = ulmo.GeoRegion(name, Upscale = 4, Buffer = 2);
            Klmlmp = 42 * eye(4);
            XY = [7 8];
            writeKernelFixture(fullfile(t.Folder, 'KERNELC'), region.Id, Klmlmp, XY);
            spec = {name, 'Buffer', 2, 'Upscale', 4};
            [actual, outline, first, last] = ulmo.slepian.kernelcp(spec, 1, Upscale = 3, ...
                RotateBack = false, SaveData = false, BeQuiet = true);
            t.verifyEqual({actual, outline, first, last}, {Klmlmp, XY, 0, 0});
            actual = ulmo.slepian.kernelcp(region, 1, SaveData = false, BeQuiet = true);
            t.verifyEqual(actual, Klmlmp);
            mkdir(fullfile(t.Folder, 'GLMALPHA'));
            G = -eye(4);
            writeBasisFixture(fullfile(t.Folder, 'GLMALPHA'), region.Id, G, ones(4, 1), 4);
            % A constructor option overrides the default. A missing one inherits it.
            t.verifyEqual(ulmo.slepian.glmalpha(spec, 1, Upscale = 3, BeQuiet = true), G);
            t.verifyEqual(ulmo.slepian.glmalpha({name, 2}, 1, Upscale = 4, BeQuiet = true), G);
            mkdir(fullfile(t.Folder, 'EIGFUNINT'));
            eigfunINT = [7 9];
            save(fullfile(t.Folder, 'EIGFUNINT', ['EIGFUNINT-', region.Id, '-1.mat']), 'eigfunINT');
            actual = integratebasis_new(eye(4), {name, 1}, 2, [], [], ...
                {'Buffer', 2, 'Upscale', 4}, SaveData = false);
            t.verifyEqual(actual, eigfunINT);
        end

        function rejectsDomainOption(t)
            % The retired Domain option must fail for each interface.
            region = ulmo.GeoRegion("xyzs2slepregionfixture");
            t.verifyError(@() ulmo.slepian.glmalpha(region, 1, SaveData = false, Domain = region), ...
                'MATLAB:TooManyInputs');
            t.verifyError(@() ulmo.slepian.kernelcp(region, 1, SaveData = false, Domain = region), ...
                'MATLAB:TooManyInputs');
            t.verifyError(@() integratebasis_new(eye(4), region, SaveData = false, Domain = region), ...
                'MATLAB:InputParser:UnmatchedParameter');
        end

        function kernelRequiresRegion(t)
            % Require the region so MATLAB cannot interpret "patch" as PatchParameters.
            t.verifyError(@() ulmo.slepian.kernelcp(), 'MATLAB:minrhs');
            t.verifyEmpty(dir(fullfile(t.Folder, 'KERNELC', '*.nc')));
        end

        function patches(t)
            % The degree-zero kernel is the fractional area on the sphere.
            K = ulmo.slepian.kernelcp('patch', 0, PatchParameters = deg2rad([90, 75, 30]), ...
                SaveData = false, BeQuiet = true);
            t.verifyEqual(K, (1 - cosd(30)) / 2, AbsTol = 1e-6);
            t.verifyEqual(ulmo.slepian.kernelcp("patch", 0, SaveData = false, BeQuiet = true), K);
            K = ulmo.slepian.kernelcp("sqpatch", 0, SaveData = false, BeQuiet = true);
            t.verifyEqual(K, (cosd(30) - cosd(90)) * deg2rad(80) / (4 * pi), AbsTol = 1e-12);
        end

        function plotsTruncatedBasesWithoutOutputs(t)
            % A row or column of eigenvalues weights the retained modes in both cases.
            t.assumeEmpty(findall(groot, 'Type', 'figure', 'Number', 999), ...
                'The plot would overwrite an existing figure.');
            visible = get(groot, 'DefaultFigureVisible');
            t.addTeardown(@() set(groot, 'DefaultFigureVisible', visible));
            set(groot, 'DefaultFigureVisible', 'off');
            fig = figure(999);
            t.addTeardown(@() delete(fig));
            mkdir(fullfile(t.Folder, 'LEGENDRE'));
            useRotationFixture(t);

            for region = {30, [0 -60; 120 -60; 120 60; 0 60; 0 -60]}
                ulmo.slepian.glmalpha(region{1}, 3, Truncation = 2, BeQuiet = true);
                fresh = findall(fig, 'Type', 'contour');
                t.assertNumElements(fresh, 1);
                power = fresh.ZData;
                t.verifyTrue(all(isfinite(power), 'all'));
                t.verifyEqual(max(power, [], 'all'), 1);
                clf(fig);
                ulmo.slepian.glmalpha(region{1}, 3, Truncation = 2, BeQuiet = true);
                cached = findall(fig, 'Type', 'contour');
                t.assertNumElements(cached, 1);
                t.verifyEqual(cached.ZData, power, AbsTol = 1e-12);
                clf(fig);
            end
        end

        function emptyMoreRegionSpecs(t)
            % An explicit empty sixth argument is equivalent to omitting it.
            region = ulmo.GeoRegion("xyzs2slepregionfixture");
            basis = eye(4);
            expected = integratebasis_new(basis, region.Lonlat, 2, SaveData = false);

            for spec = {region.Lonlat, region}
                actual = integratebasis_new(basis, spec{1}, 2, [], [], [], SaveData = false);
                t.verifyEqual(actual, expected, AbsTol = 1e-12);
            end
        end

        function threeRowOutlineDispatch(t)
            % The omitted horizontal edge contributes no latitude crossings.
            % This input checks how the routine interprets a 3-by-2 matrix.
            triangle = [15 -10; 35 22; 45 -10];
            field = [0 0 1 0; 1 0 0.3 0; 1 1 0.1 -0.2];
            reference = plm2avg(field, triangle);
            actual = integratebasis_new({field}, triangle, SaveData = false);
            t.verifyEqual(actual, reference, AbsTol = 1e-12);
        end

        function closedTriangleIntegral(t)
            % Repeating the first vertex includes the closing edge from any start.
            triangle = [15 -10; 35 22; 45 -10];
            field = [0 0 1 0; 1 0 0.3 0; 1 1 0.1 -0.2];
            expected = plm2avg(field, triangle([1 2 3 1], :));
            outline = triangle([2 3 1 2], :);
            actual = integratebasis_new({field}, outline, SaveData = false);
            t.verifyEqual(actual, expected, AbsTol = 1e-12);
        end

        function capInputFormsMatchUpstream(t)
            modes = {[0 0 1 0; 1 0 0.3 0; 1 1 0.1 -0.2]};
            radius = 20;
            longitude = 84;
            colatitude = 73;
            expected = integratebasis(modes, radius, 1, longitude, colatitude);
            params = [radius, longitude, colatitude];

            for cap = {params, params.'}
                actual = integratebasis_new(modes, cap{1}, SaveData = false);
                t.verifyEqual(actual, expected, AbsTol = 1e-12);
            end

            actual = integratebasis_new(modes, radius, 1, longitude, colatitude, SaveData = false);
            t.verifyEqual(actual, expected, AbsTol = 1e-12);
        end
    end
end

function useRotationFixture(t)
    folder = t.Folder;

    if license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel'))
        % Existing workers retain their own IFILES between test methods.
        spmd
            previousFolder = getenv('IFILES');
            setenv('IFILES', folder);
        end

        t.addTeardown(@restoreWorkerFolders, previousFolder);
    end
end

function restoreWorkerFolders(previousFolder)
    spmd
        setenv('IFILES', previousFolder);
    end
end

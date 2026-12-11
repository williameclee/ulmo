%% SLEPIANREGIONTEST - Checks region dispatch in the three core Slepian routines.
%
% Created by
%   2026/12/11, En-Chi Lee (williameclee@gmail.com)

classdef slepianRegionTest < matlab.unittest.TestCase
    properties
        Folder
    end

    methods (TestMethodSetup)
        function isolateCaches(t)
            tmp = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            t.Folder = tmp.Folder;
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', tmp.Folder));
            t.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(fileparts(mfilename('fullpath')), 'fixtures')));
            mkdir(fullfile(tmp.Folder, 'KERNELC'));
            mkdir(fullfile(tmp.Folder, 'KERNELCP'));
            mkdir(fullfile(tmp.Folder, 'EARTHMODELS', 'CONSTANTS'));
            Earth.Radius = 6371000;
            Earth.DegDis = Earth.Radius * pi / 180;
            save(fullfile(tmp.Folder, 'EARTHMODELS', 'CONSTANTS', 'Earth.mat'), 'Earth');
        end
    end

    methods (Test)
        function namedForms(t)
            % The fixture supplies identical vertices for each constructor form.
            name = "xyzs2slepregionfixture";
            region = ulmo.GeoRegion(name);
            basis = eye(4);
            expectedK = kernelcp_new(1, region, SaveData = false, BeQuiet = true);
            expectedI = integratebasis_new(basis, region.Lonlat, SaveData = false);
            for spec = {name, {name, 0}, region}
                K = kernelcp_new(1, spec{1}, SaveData = false, BeQuiet = true);
                [~, values] = glmalpha_new(spec{1}, 1, "J", 2, SaveData = false, BeQuiet = true);
                I = integratebasis_new(basis, spec{1}, SaveData = false);
                t.verifyEqual(K, expectedK, AbsTol = 1e-12);
                sorted = sort(eig(expectedK), 'descend');
                t.verifyEqual(values, sorted(1:2), AbsTol = 1e-12);
                t.verifyEqual(I, expectedI, AbsTol = 1e-12);
            end
        end

        function constructorPrecedenceAndLegacyCache(t)
            % The stored values distinguish a cache hit from a fresh calculation.
            name = 'xyzs2slepregionfixture';
            region = ulmo.GeoRegion(name, Upscale = 4, Buffer = 2);
            Klmlmp = 42;
            XY = [7 8];
            K1 = 11;
            K = 12;
            file = fullfile(t.Folder, 'KERNELCP', ['WREG-', region.Id, '-1.mat']);
            save(file, 'Klmlmp', 'XY', 'K1', 'K');
            spec = {name, 'Buffer', 2, 'Upscale', 4};
            [actual, outline, first, last] = kernelcp_new(1, spec, 3, ...
                'rotb', false, SaveData = false, BeQuiet = true);
            t.verifyEqual({actual, outline, first, last}, {Klmlmp, XY, K1, K});
            actual = kernelcp_new(1, 'region', region, SaveData = false, BeQuiet = true);
            t.verifyEqual(actual, Klmlmp);
            mkdir(fullfile(t.Folder, 'EIGFUNINT'));
            eigfunINT = [7 9];
            save(fullfile(t.Folder, 'EIGFUNINT', ['EIGFUNINT-', region.Id, '-1.mat']), 'eigfunINT');
            actual = integratebasis_new(eye(4), {name, 1}, 2, [], [], ...
                {'Buffer', 2, 'Upscale', 4}, SaveData = false);
            t.verifyEqual(actual, eigfunINT);
        end

        function rejectsDomainOption(t)
            % Once name-value arguments start, only region can name the region input.
            region = ulmo.GeoRegion("xyzs2slepregionfixture");
            expected = 'MATLAB:InputParser:UnmatchedParameter';
            t.verifyError(@() glmalpha_new(region, 1, SaveData=false, Domain=region), expected);
            t.verifyError(@() kernelcp_new(1, region, SaveData=false, Domain=region), expected);
            t.verifyError(@() integratebasis_new(eye(4), region, SaveData=false, Domain=region), expected);
        end

        function patches(t)
            % The degree-zero kernel is the fractional area on the sphere.
            K = kernelcp_new(0, 'patch', deg2rad([90, 75, 30]), SaveData = false, BeQuiet = true);
            t.verifyEqual(K, (1 - cosd(30)) / 2, AbsTol = 1e-6);
            K = kernelcp_new(0, "sqpatch", [], SaveData = false, BeQuiet = true);
            t.verifyEqual(K, (cosd(30) - cosd(90)) * deg2rad(80) / (4 * pi), AbsTol = 1e-12);
        end

        function threeVertexOutline(t)
            % Use a triangle whose closing edge spans a range of latitudes.
            triangle = [15 -10; 35 4; 18 22];
            field = [0 0 1 0; 1 0 0.3 0; 1 1 0.1 -0.2];
            reference = plm2avg(field, triangle([1:3, 1], :));
            actual = integratebasis_new({field}, triangle, SaveData = false);
            t.verifyEqual(actual, reference, AbsTol = 1e-12);
        end

        function offPoleCapMatchesKernel(t)
            % Integrating Y00 times a field uses the first row of the kernel.
            [~, ~, ~, field, ~, order] = addmon(3);
            field(:, 3:4) = reshape(sin(1:2 * size(field, 1)), [], 2);
            centre = [84, 73];
            radius = 20;
            patch = deg2rad([centre(2), centre(1), radius]);
            kernel = kernelcp_new(3, 'patch', patch, 400, SaveData = false, BeQuiet = true);
            coefficients = field(:, 3:4);
            expected = kernel(1, :) * coefficients(order);
            actual = integratebasis_new({field}, [radius, centre].', SaveData = false);
            t.verifyEqual(actual, expected, AbsTol = 1e-7);
        end

        function capCentreAndRadius(t)
            % Integrate a constant and the three degree-one harmonics.
            constant = [0 0 1 0; 1 0 0 0; 1 1 0 0];
            zonal = [0 0 0 0; 1 0 1 0; 1 1 0 0];
            cosine = [0 0 0 0; 1 0 0 0; 1 1 1 0];
            sine = [0 0 0 0; 1 0 0 0; 1 1 0 1];
            modes = {constant, zonal, cosine, sine};
            radius = 25;
            longitude = -36;
            for colatitude = [0, 10, 75, 180]
                expected = [(1 - cosd(radius)) / 2, sqrt(3) * sind(radius)^2 / 4 * ...
                    [cosd(colatitude), sind(colatitude) * cosd(longitude), ...
                    sind(colatitude) * sind(longitude)]];
                vector = [radius, longitude, colatitude];
                fromVector = integratebasis_new(modes, vector, SaveData = false);
                separate = integratebasis_new(modes, radius, [], longitude, colatitude, SaveData = false);
                t.verifyEqual(fromVector, expected, AbsTol = 1e-12);
                t.verifyEqual(separate, expected, AbsTol = 1e-12);
            end
        end
    end
end

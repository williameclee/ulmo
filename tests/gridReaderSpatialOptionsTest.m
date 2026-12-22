%% GRIDREADERSPATIALOPTIONSTEST - Checks SSH and steric grid options and cache filenames.
%
% Created by
%   2026/12/18, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/22, En-Chi Lee (williameclee@gmail.com)

classdef gridReaderSpatialOptionsTest < matlab.unittest.TestCase

    properties (TestParameter)
        Reader = struct('SSH', @ssh2lonlatt, 'Steric', @ulmo.steric.steric2lonlatt)
    end

    methods (TestMethodSetup)

        function createNativeGrids(testCase)
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', folder.Folder));
            mkdir(fullfile(folder.Folder, 'SSH'));
            mkdir(fullfile(folder.Folder, 'STERIC', 'EN4c14'));

            dates = datetime(2020, 1, 15);
            lon = (0:90:270).';
            lat = [-90; 0; 90];
            sshs = cosd(lon) + sind(lat.');
            save(fullfile(folder.Folder, 'SSH', 'MEaSUREs.mat'), 'sshs', 'dates', 'lon', 'lat');
            stericSl = sshs.';
            save(ulmo.steric.buildFilePath('EN4c14'), 'stericSl', 'dates', 'lon', 'lat');
        end

    end

    methods (Test)

        function usesReaderSpacingWithCentreOnly(testCase, Reader)
            [prefix, spacing] = gridInfo(Reader);
            [grid, ~, ~, lon, lat] = Reader(LonOrigin = 0, BeQuiet = true);
            testCase.verifyEqual(lon, -180:spacing:180);
            testCase.verifyEqual(lat, (-90:spacing:90).');
            testCase.assertTrue(isfile([prefix, '-O0-linear.mat']));

            % An explicitly empty spacing reuses the centre-only cache.
            movefile([prefix, '.mat'], [prefix, '.offline']);
            cached = Reader(MeshSize = [], LonOrigin = 0, BeQuiet = true);
            testCase.verifyEqual(cached, grid);
        end

        function resamplesSSHAndUncertaintyOnTheSameGrid(testCase)
            path = fullfile(getenv('IFILES'), 'SSH', 'MEaSUREs.mat');
            data = load(path);
            data.sshErrors = 10 + 2 * data.sshs;
            save(path, '-struct', 'data');

            [ssh, sigma, ~, lon, lat] = ssh2lonlatt(MeshSize = 45, BeQuiet = true);
            testCase.verifyEqual(lon, 0:45:360);
            testCase.verifyEqual(lat, (-90:45:90).');
            % Linear interpolation halfway between adjacent native samples.
            expected = single([1, 0.5, 0, -0.5, -1, -0.5, 0, 0.5, 1] + (-1:0.5:1).');
            testCase.verifyEqual(ssh, expected);
            testCase.verifyEqual(sigma, 10 + 2 * expected);

            cached = load(fullfile(getenv('IFILES'), 'SSH', 'MEaSUREs-H45-linear.mat'));
            testCase.verifyEqual(cached.lon, lon);
            testCase.verifyEqual(cached.lat, lat.');
            testCase.verifyEqual(cached.sshs, ssh.');
            testCase.verifyEqual(cached.sshErrors, sigma.');
        end

        function keepsPrecisionWhenSSHCoordinatesMatch(testCase)
            path = fullfile(getenv('IFILES'), 'SSH', 'MEaSUREs.mat');
            data = load(path);
            data.lon = (0:90:360).';
            data.sshs = data.lon + data.lat.' + 1e-9;
            data.sshErrors = data.sshs + 100;
            save(path, '-struct', 'data');

            [ssh, sigma] = ssh2lonlatt(MeshSize = 90, OutputFormat = "ndgrid", ...
                SaveData = false, BeQuiet = true);
            testCase.verifyEqual(ssh, data.sshs);
            testCase.verifyEqual(sigma, data.sshErrors);
        end

        function usesLinearSpatialInterpolationForSSHMeans(testCase)
            path = fullfile(getenv('IFILES'), 'SSH', 'MEaSUREs.mat');
            data = load(path);
            data.dates = datetime(2020, 1, [1; 2]);
            data.sshs = cat(3, data.sshs, data.sshs + 2);
            save(path, '-struct', 'data');

            [ssh, sigma] = ssh2lonlatt(TimeStep = 2, Interpolation = "mean", ...
                MeshSize = 45, SaveData = false, BeQuiet = true);
            testCase.verifyEqual(ssh(3, 2), single(1.5));
            testCase.verifyEmpty(sigma);
        end

        function centreOnlyResamplesMonthlySSH(testCase)
            % Only native monthly grids carry partial-month flags.
            folder = fullfile(getenv('IFILES'), 'SSH');
            data = load(fullfile(folder, 'MEaSUREs.mat'));
            data.partialMonths = true;
            save(fullfile(folder, 'NASASSHMonthly.mat'), '-struct', 'data');
            [~, ~, ~, lon, ~, partial] = ssh2lonlatt('NASASSHMonthly', ...
                LonOrigin = 0, SaveData = false, BeQuiet = true);
            testCase.verifyEqual(lon, -180:1/6:180);
            testCase.verifyEmpty(partial);
        end

        function keepsSpacingAndCentreSuffixesDistinct(testCase, Reader)
            prefix = gridInfo(Reader);
            [grid, ~, ~, lon] = Reader(MeshSize = 90, BeQuiet = true);
            testCase.verifyEqual(lon, 0:90:360);
            testCase.assertTrue(isfile([prefix, '-H90-linear.mat']));

            [shifted, ~, ~, lon] = Reader(MeshSize = [90, -90], BeQuiet = true);
            testCase.verifyEqual(lon, -270:90:90);
            testCase.assertTrue(isfile([prefix, '-H90O-90-linear.mat']));

            movefile([prefix, '.mat'], [prefix, '.offline']);
            testCase.verifyEqual(Reader(MeshSize = 90, BeQuiet = true), grid);
            testCase.verifyEqual(Reader(MeshSize = 90, LonOrigin = -90, BeQuiet = true), shifted);
        end

        function keepsNativeGridWithEmptySpacing(testCase, Reader)
            % Without a longitude centre, empty spacing preserves the native grid.
            grid = Reader(MeshSize = [], SaveData = false, BeQuiet = true);
            testCase.verifyEqual(grid, cosd(0:90:270) + sind((-90:90:90).'));
        end

        function rejectsNaNSpacing(testCase, Reader)
            % Both readers reject NaN even when the longitude centre is valid.
            testCase.verifyError(@() Reader(MeshSize = NaN), 'MATLAB:validators:mustBeFinite');
            testCase.verifyError(@() Reader(MeshSize = [NaN, 0]), 'MATLAB:validators:mustBeFinite');
        end

        function rejectsDuplicateCentre(testCase, Reader)
            testCase.verifyError(@() Reader(MeshSize = [90, 0], LonOrigin = 180), ...
                'ULMO:resolveGridSpecs:InvalidGridSize');
        end

    end

end

function [prefix, spacing] = gridInfo(reader)
if isequal(reader, @ssh2lonlatt)
    prefix = fullfile(getenv('IFILES'), 'SSH', 'MEaSUREs');
    spacing = 1/6;
else
    prefix = fullfile(getenv('IFILES'), 'STERIC', 'EN4c14', 'EN4c14-StericSeaLevel');
    spacing = 0.5;
end
end

%% RESOLVEGRIDSPATIALCONFIGTEST - Checks GLDAS grid spacing and longitude centre.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

classdef resolveGridSpatialConfigTest < matlab.unittest.TestCase

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root, IncludingSubfolders = true));
            folder = fullfile(root, 'toolbox', '+ulmo', '+hydrology', 'private');
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(folder));
        end

    end

    methods (Test)

        function keepsNativeGridWhenBothOptionsAreEmpty(testCase)
            [meshSize, lonOrigin] = resolveGridSpatialConfig([], []);
            testCase.verifyEqual(meshSize, []);
            testCase.verifyEqual(lonOrigin, []);
        end

        function usesOneDegreeWithLongitudeCentreOnly(testCase)
            [meshSize, lonOrigin] = resolveGridSpatialConfig([], 0);
            testCase.verifyEqual(meshSize, 1);
            testCase.verifyEqual(lonOrigin, 0);
        end

        function centresOn180DegreesWithSpacingOnly(testCase)
            [meshSize, lonOrigin] = resolveGridSpatialConfig(0.5, []);
            testCase.verifyEqual(meshSize, 0.5);
            testCase.verifyEqual(lonOrigin, 180);
        end

        function resolvesPairedAndSeparateOptionsIdentically(testCase)
            [meshSize, lonOrigin] = resolveGridSpatialConfig([5, -90], []);
            testCase.verifyEqual(meshSize, 5);
            testCase.verifyEqual(lonOrigin, -90);
            [spacing, centre] = resolveGridSpatialConfig(5, -90);
            testCase.verifyEqual(spacing, meshSize);
            testCase.verifyEqual(centre, lonOrigin);
        end

        function rejectsInvalidSpacingAndDuplicateCentre(testCase)
            id = 'ULMO:resolveGridSpatialConfig:InvalidMeshSize';
            testCase.verifyError(@() resolveGridSpatialConfig(0, []), id);
            testCase.verifyError(@() resolveGridSpatialConfig([-1, 0], []), id);
            testCase.verifyError(@() resolveGridSpatialConfig([1, 0], 180), id);
        end

    end

end

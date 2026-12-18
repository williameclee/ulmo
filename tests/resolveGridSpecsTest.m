%% RESOLVEGRIDSPECSTEST - Checks grid spacing and longitude centre.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/18, En-Chi Lee (williameclee@gmail.com)

classdef resolveGridSpecsTest < matlab.unittest.TestCase

    properties (TestParameter)
        DefaultMeshSize = struct('SSH', 1/6, 'Steric', 0.5, 'GLDAS', 1)
    end

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
        end

    end

    methods (Test)

        function keepsNativeGridWhenBothOptionsAreEmpty(testCase, DefaultMeshSize)
            [meshSize, lonOrigin] = ulmo.grid.resolveGridSpecs([], [], DefaultMeshSize);
            testCase.verifyEqual(meshSize, []);
            testCase.verifyEqual(lonOrigin, []);
        end

        function usesReaderSpacingWithLongitudeCentreOnly(testCase, DefaultMeshSize)
            [meshSize, lonOrigin] = ulmo.grid.resolveGridSpecs([], 0, DefaultMeshSize);
            testCase.verifyEqual(meshSize, DefaultMeshSize);
            testCase.verifyEqual(lonOrigin, 0);
        end

        function centresOn180DegreesWithSpacingOnly(testCase, DefaultMeshSize)
            [meshSize, lonOrigin] = ulmo.grid.resolveGridSpecs(0.5, [], DefaultMeshSize);
            testCase.verifyEqual(meshSize, 0.5);
            testCase.verifyEqual(lonOrigin, 180);
        end

        function resolvesPairedAndSeparateOptionsIdentically(testCase, DefaultMeshSize)
            [meshSize, lonOrigin] = ulmo.grid.resolveGridSpecs([5, -90], [], DefaultMeshSize);
            testCase.verifyEqual(meshSize, 5);
            testCase.verifyEqual(lonOrigin, -90);
            [spacing, centre] = ulmo.grid.resolveGridSpecs(5, -90, DefaultMeshSize);
            testCase.verifyEqual(spacing, meshSize);
            testCase.verifyEqual(centre, lonOrigin);
        end

        function rejectsInvalidSpacingAndDuplicateCentre(testCase)
            id = 'ULMO:resolveGridSpecs:InvalidMeshSize';
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs(0, [], 1), id);
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs([-1, 0], [], 1), id);
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs([1, 0, 2], [], 1), id);
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs([1, 0], 180, 1), id);
        end

        function rejectsInvalidGridInputs(testCase)
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs(NaN, [], 1), ...
                'MATLAB:validators:mustBeFinite');
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs(1, [0, 180], 1), ...
                'MATLAB:validators:mustBeScalarOrEmpty');
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs([], 0, 0), ...
                'MATLAB:validators:mustBePositive');
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs([], 0, Inf), ...
                'MATLAB:validators:mustBeFinite');
        end

    end

end

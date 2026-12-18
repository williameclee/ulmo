%% RESOLVEGRIDSPECSTEST - Checks grid spacing and longitude centre.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/18, En-Chi Lee (williameclee@gmail.com)

classdef resolveGridSpecsTest < matlab.unittest.TestCase

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
        end

    end

    methods (Test)

        function keepsNativeGridWhenBothOptionsAreEmpty(testCase)
            [meshSize, lonOrigin] = ulmo.grid.resolveGridSpecs([], []);
            testCase.verifyEqual(meshSize, []);
            testCase.verifyEqual(lonOrigin, []);
        end

        function centresOn180DegreesWithSpacingOnly(testCase)
            [meshSize, lonOrigin] = ulmo.grid.resolveGridSpecs(0.5, []);
            testCase.verifyEqual(meshSize, 0.5);
            testCase.verifyEqual(lonOrigin, 180);
        end

        function resolvesPairedAndSeparateOptionsIdentically(testCase)
            [meshSize, lonOrigin] = ulmo.grid.resolveGridSpecs([5, -90], []);
            testCase.verifyEqual(meshSize, 5);
            testCase.verifyEqual(lonOrigin, -90);
            [spacing, centre] = ulmo.grid.resolveGridSpecs(5, -90);
            testCase.verifyEqual(spacing, meshSize);
            testCase.verifyEqual(centre, lonOrigin);
        end

        function rejectsInvalidSpacingAndDuplicateCentre(testCase)
            id = 'ULMO:resolveGridSpecs:InvalidGridSize';
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs([], 0), id);
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs(0, []), id);
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs([-1, 0], []), id);
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs([1, 0, 2], []), id);
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs([1, 0], 180), id);
        end

        function rejectsInvalidGridInputs(testCase)
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs(NaN, []), ...
                'MATLAB:validators:mustBeFinite');
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs(1, [0, 180]), ...
                'MATLAB:validators:mustBeScalarOrEmpty');
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs(1, Inf), ...
                'MATLAB:validators:mustBeFinite');
        end

    end

end

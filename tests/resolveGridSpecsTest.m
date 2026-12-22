%% RESOLVEGRIDSPECSTEST - Checks grid spacing and longitude centre.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/21, En-Chi Lee (williameclee@gmail.com)

classdef resolveGridSpecsTest < matlab.unittest.TestCase

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
        end

    end

    methods (Test)

        function keepsNativeGridWhenBothOptionsAreEmpty(testCase)
            [gridSize, lonOrigin] = ulmo.grid.resolveGridSpecs([], []);
            testCase.verifyEqual(gridSize, []);
            testCase.verifyEqual(lonOrigin, []);
        end

        function preservesOmittedCentre(testCase)
            [gridSize, lonOrigin] = ulmo.grid.resolveGridSpecs(0.5, []);
            testCase.verifyEqual(gridSize, 0.5);
            testCase.verifyEqual(lonOrigin, []);
        end

        function preservesOmittedSpacing(testCase)
            [gridSize, lonOrigin] = ulmo.grid.resolveGridSpecs([], 0);
            testCase.verifyEqual(gridSize, []);
            testCase.verifyEqual(lonOrigin, 0);
        end

        function rejectsNaNSpacing(testCase)
            % Both scalar spacing and the spacing in a pair must be finite.
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs(NaN, []), ...
                'MATLAB:validators:mustBeFinite');
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs([NaN, -90], []), ...
                'MATLAB:validators:mustBeFinite');
        end

        function resolvesPairedAndSeparateOptionsIdentically(testCase)
            [gridSize, lonOrigin] = ulmo.grid.resolveGridSpecs([5, -90], []);
            testCase.verifyEqual(gridSize, 5);
            testCase.verifyEqual(lonOrigin, -90);
            [spacing, centre] = ulmo.grid.resolveGridSpecs(5, -90);
            testCase.verifyEqual(spacing, gridSize);
            testCase.verifyEqual(centre, lonOrigin);
        end

        function rejectsInvalidSpacingAndDuplicateCentre(testCase)
            id = 'ULMO:resolveGridSpecs:InvalidGridSize';
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs(0, []), id);
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs([-1, 0], []), id);
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs([1, 0, 2], []), id);
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs([1, 0], 180), id);
        end

        function rejectsInvalidGridInputs(testCase)
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs(Inf, []), ...
                'MATLAB:validators:mustBeFinite');
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs([1, NaN], []), ...
                'MATLAB:validators:mustBeFinite');
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs(1, [0, 180]), ...
                'MATLAB:validators:mustBeScalarOrEmpty');
            testCase.verifyError(@() ulmo.grid.resolveGridSpecs(1, Inf), ...
                'MATLAB:validators:mustBeFinite');
        end

    end

end

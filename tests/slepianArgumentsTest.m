%% SLEPIANARGUMENTSTEST - Checks kernel and basis arguments before cache access.
%
% Created by
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

classdef slepianArgumentsTest < matlab.unittest.TestCase
    properties
        Folder
        Region
    end

    methods (TestMethodSetup)
        function isolate(t)
            import matlab.unittest.fixtures.*
            t.Folder = t.applyFixture(TemporaryFolderFixture).Folder;
            t.applyFixture(EnvironmentVariableFixture('IFILES', t.Folder));
            t.applyFixture(PathFixture(fullfile(fileparts(mfilename('fullpath')), 'fixtures')));
            t.Region = ulmo.GeoRegion('xyzs2slepregionfixture');
        end
    end

    methods (Test)
        function omittedDegreesUseDefaultCaches(t)
            % Distinctive values identify the degree-12 kernel and the 30° degree-18 cap.
            kernelFolder = fullfile(t.Folder, 'KERNELC');
            basisFolder = fullfile(t.Folder, 'GLMALPHA');
            mkdir(kernelFolder);
            mkdir(basisFolder);
            kernel = 0.25 * eye(13^2);
            writeKernelFixture(kernelFolder, t.Region.Id, kernel, [0 0; 1 1]);
            G = -eye(19^2);
            V = linspace(1, 0, size(G, 2));
            writeBasisFixture(basisFolder, "Cap30", G, V, sum(V));

            t.verifyEqual(ulmo.slepian.kernelcp(t.Region), kernel);
            [basis, values] = ulmo.slepian.glmalpha();
            t.verifyEqual(basis, G);
            t.verifyEqual(values, V);
        end

        function rejectsRetiredSyntax(t)
            % The previous degree-first, positional, named and demo forms must fail.
            t.verifyError(@() ulmo.slepian.kernelcp(2, t.Region), 'MATLAB:validators:mustBeNumeric');
            t.verifyError(@() ulmo.slepian.kernelcp('patch', 2, [1 2 3]), 'MATLAB:TooManyInputs');
            t.verifyError(@() ulmo.slepian.kernelcp(t.Region, 2, 'rotb', true), 'MATLAB:TooManyInputs');
            t.verifyError(@() ulmo.slepian.glmalpha(30, 2, 1), 'MATLAB:TooManyInputs');
            t.verifyError(@() ulmo.slepian.glmalpha(t.Region, 2, 'J', 1), 'MATLAB:TooManyInputs');
            t.verifyError(@() ulmo.slepian.glmalpha(t.Region, 2, 'anti', true), 'MATLAB:TooManyInputs');
            t.verifyError(@() ulmo.slepian.kernelcp('demo1'), 'ULMO:mustBeRegionSpec:UnknownRegion');
            t.verifyError(@() ulmo.slepian.glmalpha('demo1'), 'ULMO:mustBeRegionSpec:UnknownRegion');
            t.verifyNoCaches();
        end

        function rejectsEmptyPlaceholders(t)
            % Explicit empty inputs cannot select the omitted argument defaults.
            t.verifyError(@() ulmo.slepian.kernelcp([], 2), 'MATLAB:validators:mustBeNonempty');
            t.verifyError(@() ulmo.slepian.glmalpha([], 2), 'MATLAB:validators:mustBeNonempty');
            t.verifyError(@() ulmo.slepian.kernelcp(t.Region, []), 'MATLAB:validation:IncompatibleSize');
            t.verifyError(@() ulmo.slepian.glmalpha(t.Region, []), 'ULMO:glmalpha:InvalidDegreeRange');
            t.verifyError(@() ulmo.slepian.kernelcp("patch", 2, PatchParameters = []), ...
                'MATLAB:validators:mustBeNonempty');
            t.verifyError(@() ulmo.slepian.kernelcp(t.Region, 2, QuadratureDegree = []), ...
                'MATLAB:validation:IncompatibleSize');
            t.verifyError(@() ulmo.slepian.glmalpha(t.Region, 2, CallChain = []), ...
                'MATLAB:validators:mustBeA');
            t.verifyNoCaches();
        end

        function rejectsInvalidPatches(t)
            % Each parameterised patch requires its own set of angles.
            t.verifyError(@() ulmo.slepian.kernelcp('patch', 1, PatchParameters = [1 2 3 4]), ...
                'ULMO:kernelcp:InvalidPatchParameters');
            t.verifyError(@() ulmo.slepian.kernelcp('sqpatch', 1, PatchParameters = [1 2 3]), ...
                'ULMO:kernelcp:InvalidPatchParameters');
            t.verifyError(@() ulmo.slepian.kernelcp('patch', 1, PatchParameters = [0 0 1]), ...
                'ULMO:kernelcp:PolarPatch');
            t.verifyError(@() ulmo.slepian.kernelcp('patch', 1, Upscale = 1), ...
                'ULMO:kernelcp:PatchUpscale');
            t.verifyError(@() ulmo.slepian.kernelcp(t.Region, 1, PatchParameters = [1 2 3]), ...
                'ULMO:kernelcp:UnexpectedPatchParameters');
            t.verifyNoCaches();
        end

        function rejectsInvalidDegreeRangesAndMethods(t)
            % These errors must also be reported when EfficientSlepian is absent.
            for degrees = {[3 2], [1 2 3]}
                t.verifyError(@() ulmo.slepian.glmalpha(t.Region, degrees{1}), ...
                    'ULMO:glmalpha:InvalidDegreeRange');
            end
            t.verifyError(@() ulmo.slepian.glmalpha(30, [1 2], NumberOfCaps = 2), ...
                'ULMO:glmalpha:InvalidCapDegreeRange');
            t.verifyError(@() ulmo.slepian.glmalpha(30, [0 2], ContinuationDistance = -0.01), ...
                'ULMO:glmalpha:InvalidCapDegreeRange');
            t.verifyError(@() ulmo.slepian.glmalpha(30, 2, Upscale = 1), 'ULMO:glmalpha:CapUpscale');
            t.verifyError(@() ulmo.slepian.glmalpha(t.Region, [0 2], Method = "efficient"), ...
                'ULMO:glmalpha:UnsupportedComputationMethod');
            t.verifyError(@() ulmo.slepian.glmalpha(t.Region, 2, Method = "efficient", Complement = true), ...
                'ULMO:glmalpha:UnsupportedComputationMethod');
            t.verifyNoCaches();
        end

        function validatesCapCentre(t)
            % Reject malformed centres and incompatible bases before cache access.
            for centre = {0, [], [1 2 3], [0 -91], [0 91]}
                t.verifyError(@() ulmo.slepian.glmalpha(30, 2, CapCentre = centre{1}), ...
                    'ULMO:glmalpha:InvalidCapCentre');
            end
            for option = {{'NumberOfCaps', 2}, {'BlockOrdering', true}, {'Method', "efficient"}}
                args = option{1};
                t.verifyError(@() ulmo.slepian.glmalpha(30, 2, args{:}, CapCentre = [20 30]), ...
                    'ULMO:glmalpha:UnsupportedCapCentre');
            end
            t.verifyNoCaches();
        end

        function rejectsOptionsBeforeReadingCompleteCaches(t)
            % Even explicit defaults are invalid when they belong to another method or region.
            kernelFolder = fullfile(t.Folder, 'KERNELC');
            basisFolder = fullfile(t.Folder, 'GLMALPHA');
            mkdir(kernelFolder);
            mkdir(basisFolder);
            writeKernelFixture(kernelFolder, t.Region.Id, eye(4), [0 0; 1 1]);
            writeBasisFixture(basisFolder, t.Region.Id, eye(4), ones(4, 1), 4);
            reads = recordNcReads(t);

            t.verifyError(@() ulmo.slepian.kernelcp(t.Region, 1, ...
                IntegrationMethod = "Grid", QuadratureDegree = 200), 'ULMO:kernelcp:GridQuadratureDegree');
            t.verifyError(@() ulmo.slepian.glmalpha(t.Region, 1, RotateBack = true), ...
                'ULMO:glmalpha:UnexpectedRotateBack');
            for option = {{'CapCentre', [0 90]}, {'NumberOfCaps', 1}, {'BlockOrdering', false}, ...
                    {'ContinuationDistance', 0}, {'Rescale', false}}
                args = option{1};
                t.verifyError(@() ulmo.slepian.glmalpha(t.Region, 1, args{:}), ...
                    'ULMO:glmalpha:UnexpectedCapOptions');
            end
            t.verifyEmpty(reads.names());
        end

        function gridBypassesQuadratureCache(t)
            % Stop at the external mask calculation to isolate grid dispatch.
            folder = fullfile(t.Folder, 'KERNELC');
            mkdir(folder);
            writeKernelFixture(folder, t.Region.Id, eye(4), [0 0; 1 1]);
            writelines(["function varargout = geoboxcap(varargin)"
                        "error('ULMO:test:GridRequested', 'Grid mask requested.');"
                        "end"], fullfile(t.Folder, 'geoboxcap.m'));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(t.Folder));
            reads = recordNcReads(t);
            t.verifyError(@() ulmo.slepian.kernelcp(t.Region, 1, IntegrationMethod = "Grid"), ...
                'ULMO:test:GridRequested');
            t.verifyEmpty(reads.names());
        end
    end

    methods (Access = private)
        function verifyNoCaches(t)
            t.verifyEmpty(dir(fullfile(t.Folder, '**', '*.nc')));
            t.verifyFalse(isfile(fullfile(t.Folder, 'gausslegendrecof.mat')));
        end
    end
end

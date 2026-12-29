%% EIGWMESHTEST - Checks eigenvalue weighting for a truncated basis.
%
% Created by
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

classdef eigwmeshTest < matlab.unittest.TestCase
    methods (Test)
        function weightsEachMode(t)
            % The two zonal harmonics are 1 and sqrt(3) * sin(latitude).
            import matlab.unittest.fixtures.*
            tmp = t.applyFixture(TemporaryFolderFixture);
            t.applyFixture(EnvironmentVariableFixture('IFILES', tmp.Folder));
            t.applyFixture(PathFixture(fullfile(fileparts(mfilename('fullpath')), 'fixtures')));
            isolateWorkerIfiles(t, tmp.Folder);
            mkdir(tmp.Folder, 'LEGENDRE');
            G = eye(4);
            G = G(:, [1 3]);
            V = [0.75 0.25];
            [power, lon, lat] = eigwmesh(G, V, 30);
            expected = V(1) + 3 * V(2) * sind(lat(:)) .^ 2;
            t.verifyEqual(power, repmat(expected, 1, numel(lon)), AbsTol = 1e-12);
            t.verifyEqual(eigwmesh(G, V.', 30), power, AbsTol = 1e-12);
        end

        function rejectsOneEigenvaluePerHarmonicRow(t)
            t.verifyError(@() eigwmesh(eye(4, 2), ones(4, 1)), ...
                'ULMO:eigwmesh:ModeCountMismatch');
        end
    end
end

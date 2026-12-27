%% GEOREGIONIDENTITYTEST - Checks NearBy identifiers and derived cache selection.
%
% Created by
%   2026/11/04, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/27, En-Chi Lee (williameclee@gmail.com)

classdef GeoRegionIdentityTest < matlab.unittest.TestCase

    properties (TestParameter)
        nearby = {false, true}
    end

    methods (Test)

        function greenlandIdentifiers(t)
            % The default keeps its existing ID, while NearBy adds a suffix.
            dom = ulmo.GeoRegion('greenland', 'Buffer', 2);
            t.verifyEqual(dom.Id, 'Greenland0-2');
            dom.NearBy = true;
            t.verifyEqual(dom.Id, 'Greenland0-2-nearby');
            dom = ulmo.GeoRegion('greenland', 'NearBy', true);
            t.verifyEqual(dom.Id, 'Greenland-nearby');
        end

        function otherDomainIdentifiers(t)
            % Preserve the identifiers used by existing non-Greenland caches.
            dom = ulmo.GeoRegion('arctic');
            t.verifyEqual(dom.Id, 'Arctic');
            dom = ulmo.GeoRegion('oceans', 'Buffer', 1);
            t.verifyEqual(dom.Id, 'Oceans0-1');
        end

        function readsMatchingCaches(t, nearby)
            % Distinct cached values expose collisions through each public reader.
            folder = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            root = folder.Folder;
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', root));

            for name = ["REGIONMASK", "KERNELC", "GLMALPHA"]
                mkdir(fullfile(root, name));
            end

            t.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(fileparts(mfilename('fullpath')), 'fixtures')));
            identifiers = {'Greenland0-2', 'Greenland0-2-nearby'};
            lon = [0 1];
            lat = [0; 1];

            for iDomain = 1:2
                id = identifiers{iDomain};
                mask = false(2);
                mask(:, iDomain) = true;
                save(fullfile(root, 'REGIONMASK', ...
                    sprintf('REGIONMASK-%s-H1-Box0_1_0_1.mat', id)), 'mask', 'lon', 'lat');

                value = iDomain / 10;
                writeKernelFixture(fullfile(root, 'KERNELC'), id, value, [0 0]);
                writeBasisFixture(fullfile(root, 'GLMALPHA'), id, 1, value, value);
            end

            dom = ulmo.GeoRegion('greenland', 'Buffer', 2, 'NearBy', nearby);
            expectedIdx = 1 + double(nearby);
            expectedMask = false(2);
            expectedMask(:, expectedIdx) = true;
            t.verifyEqual(ulmo.region.regionmask(dom, lon, lat, BeQuiet = true), expectedMask);
            t.verifyEqual(ulmo.slepian.kernelcp(0, dom, BeQuiet = true), expectedIdx / 10);
            [~, eigenvalue] = ulmo.slepian.glmalpha(dom, 0, BeQuiet = true);
            t.verifyEqual(eigenvalue, expectedIdx / 10);
        end

    end

end

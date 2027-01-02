%% REGIONFUNCNAMETEST - Checks named boundary lookup through public region operations.
%
% Created by
%   2026/12/10, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

classdef regionFuncNameTest < matlab.unittest.TestCase

    properties
        Fixtures
        Root
    end

    properties (TestParameter)
        packagedName = {"xyzs2slepregionfixture", "onlypackagedregion"}
    end

    methods (TestMethodSetup)
        function temporaryPaths(t)
            t.Fixtures = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
            t.applyFixture(matlab.unittest.fixtures.PathFixture(t.Fixtures));
            folder = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            t.Root = folder.Folder;
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', t.Root));
        end
    end

    methods (Test)
        function packagedBoundary(t, packagedName)
            % Exercise both a shadowed bare function and a package-only name.
            package = fullfile(t.Root, '+ulmo', '+region');
            mkdir(package);
            writelines(["function xy = " + packagedName + "(varargin)"
                        "xy = [5 5; 15 5; 15 15; 5 15; 5 5];"
                        "end"], fullfile(package, packagedName + ".m"));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(t.Root));
            region = t.verifyWarningFree(@() ulmo.GeoRegion(packagedName));
            expected = [5 5; 15 5; 15 15; 5 15; 5 5];
            t.verifyEqual(region.Lonlat, expected);
            t.verifyEqual(region.Name, packagedName);
            actual = ulmo.region.regionmask(packagedName, [10 30], [10 20], ...
                SaveData = false, BeQuiet = true);
            t.verifyEqual(actual, logical([1 0; 0 0]));
        end

        function lookupHelpersDoNotShadowBoundaryFunctions(t)
            % A user-defined boundary may share a short name with a package member.
            utilityNames = ["formatCallChain", "formatFileLink", "deleteFileIfPresent", "hashArray"];
            helperNames = ["regionFuncName", "isRegion", "GeoRegion", "mustBeRegionSpec", "resolveRegionSpec", ...
                "regionmask", "regionname", "region2geopoly", "regionspecs", ...
                "gshhscoastline", "icesheetPoly", "closecoastline", "addanchors", "poly2xy", utilityNames];
            for name = helperNames
                writelines(["function xy = " + name + "()"
                            "xy = [5 5; 15 5; 15 15; 5 15; 5 5];"
                            "end"], fullfile(t.Root, name + ".m"));
            end
            t.applyFixture(matlab.unittest.fixtures.PathFixture(t.Root));
            for name = utilityNames
                qualified = "ulmo.util." + name;
                t.assertNotEmpty(which(qualified));
                t.verifyFalse(ulmo.region.isRegion(qualified));
            end
            for name = helperNames
                t.verifyFalse(ulmo.region.isRegion("ulmo.region." + name));
                t.assertEqual(ulmo.region.regionFuncName(name), name);
                t.verifyTrue(ulmo.region.isRegion(name));
                mask = ulmo.region.regionmask(name, [10 30], [10 20], SaveData = false, BeQuiet = true);
                t.verifyEqual(mask, logical([1 0; 0 0]));
            end
        end

        function geometryUtilityVisibility(t)
            % Check lookup outside the checkout with only the toolbox on the path.
            root = fileparts(fileparts(mfilename('fullpath')));
            toolbox = fullfile(root, 'toolbox');
            t.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(t.Root));
            t.addTeardown(@path, path);
            restoredefaultpath
            addpath(toolbox)
            for name = ["gshhscoastline", "icesheetPoly"]
                file = fullfile(toolbox, '+ulmo', '+region', name + ".m");
                t.verifyEqual(string(which("ulmo.region." + name)), file);
                t.verifyEmpty(which(name));
            end
            for name = ["splitxy", "joinxy", "bezier", "removeduplicatevertices", ...
                    "closecoastline", "addanchors", "poly2xy"]
                qualified = "ulmo.region.geometry." + name;
                file = fullfile(toolbox, '+ulmo', '+region', '+geometry', name + ".m");
                t.verifyEqual(string(which(qualified)), file);
                t.verifyFalse(ulmo.region.isRegion(qualified));
                t.verifyEmpty(which("ulmo.region." + name));
                t.verifyEmpty(which(name));
            end
            for name = ["gshhsstruct", "gshhsfilename", "buffercoast"]
                t.verifyEmpty(which(name));
                t.verifyEmpty(which("ulmo.region." + name));
            end
        end

        function savedRegionArray(t)
            regions = ulmo.GeoRegion(["gulf", "greenland"], Buffer = [1, 2]);
            regions(1).Name = "indian";
            regions(2).NearBy = true;
            file = fullfile(t.Root, 'regions.mat');
            save(file, 'regions');
            loaded = load(file, 'regions');
            t.verifyEqual(loaded.regions, regions);
            t.verifyEqual(loaded.regions(1).Id, 'Indian0-1');
            t.verifyEqual(loaded.regions(2).Id, 'Greenland0-2-nearby');
        end

        function namedBoundaries(t)
            names = ["alloceans", "oceans", "arctic", "atlantic", "natlantic", ...
                "satlantic", "pacific", "npacific", "spacific", "indian", ...
                "earthquakes", "nonicesheetland"];
            for name = names
                t.verifyEqual(ulmo.region.regionFuncName(name), "ulmo.region." + name);
            end
        end

        function checksRegionFile(t)
            t.verifyEqual(ulmo.region.regionFuncName('xyzs2slepregionfixture'), "xyzs2slepregionfixture");
            t.verifyTrue(ulmo.region.isRegion("xyzs2slepregionfixture"));
            t.verifyFalse(ulmo.region.isRegion("missingregionfixture"));
            for name = ["ulmo.region.GeoRegion", "ulmo.GeoRegion", "GeoDomain"]
                t.verifyFalse(ulmo.region.isRegion(name));
            end
        end

        function readsPreRenameGulfMask(t)
            reference = load(fullfile(t.Fixtures, 'regionLookupReference.mat'));
            folder = fullfile(t.Root, 'REGIONMASK');
            mkdir(folder);
            % Only the original mask is available in this temporary data root.
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('COASTS', t.Root));
            file = fullfile(folder, 'REGIONMASK-Gulf-H2-Box250_284_15_33.mat');
            save(file, '-struct', 'reference', 'mask', 'lon', 'lat');
            [mask, lon, lat] = ulmo.region.regionmask(reference.savedRegion, ...
                reference.lon, reference.lat, BeQuiet = true);
            [expectedLon, expectedLat] = meshgrid(reference.lon, reference.lat);
            t.verifyEqual(mask, reference.mask);
            t.verifyEqual(lon, expectedLon);
            t.verifyEqual(lat, expectedLat);
        end

        function pathBoundaryAndSavedRegion(t)
            % The object originated in a pre-migration Gulf kernel cache.
            reference = load(fullfile(t.Fixtures, 'regionLookupReference.mat'));
            t.verifyClass(reference.savedRegion, 'ulmo.region.GeoRegion');
            region = reference.savedRegion;
            t.verifyEqual(region, ulmo.GeoRegion("gulf"));
            t.verifyEqual(region.Name, "gulf");
            t.verifyFalse(isprop(region, "Domain"));
            t.verifyEqual(region.Id, 'Gulf');
            [cachePath, folder] = oceanfilename(region);
            t.verifyEqual(cachePath, fullfile(folder, 'Gulf.mat'));
            t.verifyEqual(ulmo.region.regionFuncName("gulf"), "ulmo.region.gulf");

            region = ulmo.GeoRegion("xyzs2slepregionfixture");
            t.verifyEqual(region.Lonlat, xyzs2slepregionfixture());
            [~, eigenvalues, shannonNumber] = ulmo.slepian.glmalpha(region, 2, ...
                ForceNew = true, SaveData = false, BeQuiet = true);
            t.verifyEqual(eigenvalues, reference.V.', 'AbsTol', 1e-12);
            t.verifyEqual(shannonNumber, reference.N, 'AbsTol', 1e-12);
        end
    end
end

%% REGIONFUNCNAMETEST - Checks named boundary lookup through public region operations.
%
% Created by
%   2026/12/10, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/10, En-Chi Lee (williameclee@gmail.com)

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
            region = t.verifyWarningFree(@() GeoDomain(packagedName));
            expected = [5 5; 15 5; 15 15; 5 15; 5 5];
            t.verifyEqual(region.Lonlat, expected);
            t.verifyEqual(region.Domain, packagedName);
            actual = domainmask(packagedName, [10 30], [10 20], ...
                SaveData = false, BeQuiet = true);
            t.verifyEqual(actual, logical([1 0; 0 0]));
        end

        function lookupHelpersDoNotShadowBoundaryFunctions(t)
            % A user-defined boundary may share a short name with a lookup helper.
            for name = ["regionFuncName", "isRegion"]
                writelines(["function xy = " + name + "()"
                            "xy = [5 5; 15 5; 15 15; 5 15; 5 5];"
                            "end"], fullfile(t.Root, name + ".m"));
            end
            t.applyFixture(matlab.unittest.fixtures.PathFixture(t.Root));
            for name = ["regionFuncName", "isRegion"]
                mask = domainmask(name, [10 30], [10 20], SaveData = false, BeQuiet = true);
                t.verifyEqual(mask, logical([1 0; 0 0]));
            end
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
        end

        function pathBoundaryAndSavedRegion(t)
            % The object originated in a pre-migration Gulf kernel cache.
            reference = load(fullfile(t.Fixtures, 'regionLookupReference.mat'));
            t.verifyClass(reference.savedRegion, 'GeoDomain');
            t.verifyEqual(reference.savedRegion.Id, 'Gulf');
            t.verifyEqual(ulmo.region.regionFuncName("gulf"), "ulmo.region.gulf");

            region = GeoDomain("xyzs2slepregionfixture");
            t.verifyEqual(region.Lonlat, xyzs2slepregionfixture());
            [~, eigenvalues, ~, ~, shannonNumber] = glmalpha_new(region, 2, ...
                ForceNew = true, SaveData = false, BeQuiet = true);
            t.verifyEqual(eigenvalues, reference.V, 'AbsTol', 1e-12);
            t.verifyEqual(shannonNumber, reference.N, 'AbsTol', 1e-12);
        end
    end
end

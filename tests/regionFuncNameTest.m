%% REGIONFUNCNAMETEST - Checks named boundary lookup through public region operations.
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

        function validatesLookupArguments(t)
            for lookup = {@ulmo.region.isRegion, @ulmo.region.regionFuncName}
                t.verifyError(@() lookup{1}(["gulf", "africa"]), 'MATLAB:validators:mustBeTextScalar');
                t.verifyError(@() lookup{1}(12), 'MATLAB:validators:mustBeTextScalar');
            end
            t.verifyClass(ulmo.region.isRegion("xyzs2slepregionfixture"), 'logical');
        end

        function rejectsNoncallableNames(t)
            % Finding a file is insufficient, and lookup must not execute it.
            writelines("error('fixture:executed', 'Script ran')", fullfile(t.Root, 'regionscript.m'));
            writelines("data", fullfile(t.Root, 'regiondata.txt'));
            mkdir(fullfile(t.Root, 'regionfolder'));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(t.Root));
            for name = ["regionscript", "regiondata.txt", "regionfolder", "missingregionfixture"]
                t.verifyFalse(ulmo.region.isRegion(name));
            end
            t.verifyFalse(ulmo.region.isRegion('xyzs2slepregionfixture.m'));
        end

        function recognisesCallableFunctions(t)
            % A P-coded function is callable even when it has no .m source.
            source = fullfile(t.Root, 'pregionfixture.m');
            writelines(["function xy = pregionfixture(varargin)"
                        "error('fixture:executed', 'Function ran')"
                        "end"], source);
            pcode(source, '-inplace');
            delete(source);
            t.applyFixture(matlab.unittest.fixtures.PathFixture(t.Root));
            t.verifyTrue(ulmo.region.isRegion('pregionfixture'));
            t.verifyTrue(ulmo.region.isRegion("sin"));
            t.verifyFalse(ulmo.region.isRegion("pregionfixture.p"));
            boundary = @() [0 0; 1 0; 1 1; 0 0];
            t.verifyEqual(ulmo.region.regionFuncName(boundary), boundary);
        end

        function skipsPackagedScript(t)
            % A script in the namespace must not hide a callable bare region.
            package = fullfile(t.Root, '+ulmo', '+region');
            mkdir(package);
            name = "xyzs2slepregionfixture";
            writelines("error('fixture:executed', 'Script ran')", fullfile(package, name + ".m"));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(t.Root));
            t.verifyFalse(ulmo.region.isRegion("ulmo.region." + name));
            t.verifyTrue(ulmo.region.isRegion(name));
            t.verifyEqual(ulmo.region.regionFuncName(name), name);
        end

        function pathBoundaryAndSavedRegion(t)
            % The object originated in a pre-migration Gulf kernel cache.
            reference = load(fullfile(t.Fixtures, 'regionLookupReference.mat'));
            t.verifyClass(reference.savedRegion, 'GeoDomain');
            t.verifyEqual(reference.savedRegion.Id, 'Gulf');
            t.verifyEqual(which(ulmo.region.regionFuncName(reference.savedRegion.Domain)), which('gulf'));

            region = GeoDomain("xyzs2slepregionfixture");
            t.verifyEqual(region.Lonlat, xyzs2slepregionfixture());
            [~, eigenvalues, ~, ~, shannonNumber] = glmalpha_new(region, 2, ...
                ForceNew = true, SaveData = false, BeQuiet = true);
            t.verifyEqual(eigenvalues, reference.V, 'AbsTol', 1e-12);
            t.verifyEqual(shannonNumber, reference.N, 'AbsTol', 1e-12);
        end
    end
end

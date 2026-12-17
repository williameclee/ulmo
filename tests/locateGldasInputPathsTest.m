%% LOCATEGLDASINPUTPATHSTEST - Checks GLDAS file discovery without opening files.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

classdef locateGldasInputPathsTest < matlab.unittest.TestCase

    properties
        ProductFolder
        FallbackFolder
    end

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            toolbox = fullfile(root, 'toolbox');
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(toolbox));
            folder = fullfile(toolbox, '+ulmo', '+hydrology', 'private');
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(folder));
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            source = fullfile(fixture.Folder, 'source');
            testCase.ProductFolder = fullfile(source, 'NOAH21');
            testCase.FallbackFolder = fullfile(fixture.Folder, 'GLDAS', 'GLDAS2.1', 'NOAH21');
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'IFILES', fixture.Folder));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'GLDASDATA', source));
        end

    end

    methods (Test)

        function prefersProductFolderOverFallback(testCase)
            source = testCase.ProductFolder;
            feb = monthfile(source, '200402');
            jan = monthfile(source, '200401');
            dec = monthfile(source, '200312');
            monthfile(testCase.FallbackFolder, '200401');

            paths = locateGldasInputPaths("NOAH21");
            testCase.verifyEqual(sort(paths), sort([dec; jan; feb]));
        end

        function usesFallbackForOneMonth(testCase)
            setenv('GLDASDATA', '');
            path = monthfile(testCase.FallbackFolder, '200302');
            testCase.verifyEqual(locateGldasInputPaths(), path);
        end

        function reportsMissingFilesInExplicitProductFolder(testCase)
            monthfile(testCase.FallbackFolder, '200401');
            testCase.verifyError(@() locateGldasInputPaths(), 'ULMO:locateGldasInputPaths:MissingData');
        end

        function ignoresOtherProductsAndDirectories(testCase)
            source = testCase.ProductFolder;
            mkdir(fullfile(source, 'GLDAS_NOAH10_M.A200401.021.nc4'));
            path = monthfile(source, '200402');
            movefile(path, replace(path, 'NOAH10', 'NOAH025'));
            testCase.verifyError(@() locateGldasInputPaths(), 'ULMO:locateGldasInputPaths:MissingData');
        end

        function rejectsInvalidMonth(testCase)
            monthfile(testCase.ProductFolder, '200413');
            testCase.verifyError(@() locateGldasInputPaths(), 'ULMO:locateGldasInputPaths:InvalidFilename');
        end

        function readsOnlyDirectChildrenOfProductFolder(testCase)
            monthfile(getenv('GLDASDATA'), '200312');
            path = monthfile(testCase.ProductFolder, '200401');
            archive = fullfile(testCase.ProductFolder, 'archive');
            monthfile(archive, '200401');
            monthfile(archive, '200402');
            testCase.verifyEqual(locateGldasInputPaths(ulmo.hydrology.GLDASProduct.NOAH21), path);
        end

    end

end

function path = monthfile(folder, stamp)
if ~isfolder(folder)
    mkdir(folder);
end
path = fullfile(folder, "GLDAS_NOAH10_M.A" + stamp + ".021.nc4");
% Empty files suffice because discovery only reads filenames.
fclose(fopen(path, 'w'));
end

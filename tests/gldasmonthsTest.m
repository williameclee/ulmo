%% GLDASMONTHSTEST - Checks file discovery and calendar intervals without reading grids.

classdef gldasmonthsTest < matlab.unittest.TestCase

    properties
        Folder
    end

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root, IncludingSubfolders = true));
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.Folder = fixture.Folder;
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'IFILES', testCase.Folder));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'GLDASDATA', fullfile(testCase.Folder, 'source')));
        end

    end

    methods (Test)

        function sortsNestedFilesAndUsesLeapMonthMidpoint(testCase)
            source = getenv('GLDASDATA');
            feb = monthfile(fullfile(source, 'a'), '200402');
            jan = monthfile(fullfile(source, 'b'), '200401');
            dec = monthfile(fullfile(source, 'c'), '200312');
            monthfile(fullfile(testCase.Folder, 'GLDAS', 'GLDAS2.1'), '200401');

            [paths, intervals, dates] = gldasmonths("NOAH21");
            edges = datetime(2003, 12, 1) + calmonths((0:3).');
            testCase.verifyEqual(paths, [dec; jan; feb]);
            testCase.verifyEqual(intervals, [edges(1:3), edges(2:4)]);
            testCase.verifyEqual(dates, [datetime(2003, 12, 16, 12, 0, 0); ...
                datetime(2004, 1, 16, 12, 0, 0); datetime(2004, 2, 15, 12, 0, 0)]);
        end

        function usesFallbackForOneMonth(testCase)
            setenv('GLDASDATA', '');
            path = monthfile(fullfile(testCase.Folder, 'GLDAS', 'GLDAS2.1'), '200302');
            [paths, intervals, dates] = gldasmonths();
            testCase.verifyEqual(paths, path);
            testCase.verifyEqual(intervals, [datetime(2003, 2, 1), datetime(2003, 3, 1)]);
            testCase.verifyEqual(dates, datetime(2003, 2, 15));
        end

        function rejectsMissingRoots(testCase)
            setenv('GLDASDATA', '');
            setenv('IFILES', '');
            testCase.verifyError(@() gldasmonths(), 'ULMO:gldasmonths:MissingRoot');
        end

        function ignoresOtherProductsAndDirectories(testCase)
            source = getenv('GLDASDATA');
            mkdir(fullfile(source, 'GLDAS_NOAH10_M.A200401.021.nc4'));
            path = monthfile(source, '200402');
            movefile(path, replace(path, 'NOAH10', 'NOAH025'));
            testCase.verifyError(@() gldasmonths(), 'ULMO:gldasmonths:MissingData');
        end

        function rejectsInvalidMonth(testCase)
            monthfile(getenv('GLDASDATA'), '200413');
            testCase.verifyError(@() gldasmonths(), 'ULMO:gldasmonths:InvalidFilename');
        end

        function detectsDuplicatesAcrossFolders(testCase)
            source = getenv('GLDASDATA');
            monthfile(source, '200401');
            monthfile(fullfile(source, 'copy'), '200401');
            testCase.verifyError(@() gldasmonths(), 'ULMO:gldasmonths:DuplicateMonth');
        end

        function rejectsGapBeforeInterpolation(testCase)
            source = getenv('GLDASDATA');
            monthfile(source, '200401');
            monthfile(source, '200403');
            testCase.verifyError(@() gldasmonths(), 'ULMO:gldasmonths:MissingMonth');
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

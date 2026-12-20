%% GSHHSCOASTLINECACHETEST - Verifies cache writes using a temporary copy of gshhs_c.b.
classdef gshhscoastlineCacheTest < matlab.unittest.TestCase

    properties
        StructFile
        CoastlineFile
    end

    methods (TestMethodSetup)

        function isolateCaches(t)
            folder = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            copyfile(fullfile(getenv('GSHHS'), 'gshhs_c.b'), folder.Folder);
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'GSHHS', folder.Folder));
            t.addTeardown(@warning, warning);
            t.StructFile = fullfile(folder.Folder, 'gshhs_c-0-0-8100.mat');
            t.CoastlineFile = fullfile(folder.Folder, 'gshhs_c-0-0-30-0.2.mat');
        end

    end

    methods (Test)

        function unsavedCoastlineCreatesNoCaches(t)
            % Raw input alone must give the same coordinates with or without saving.
            xy = gshhscoastline('c', 'SaveData', false, 'BeQuiet', true);
            t.verifyEmpty(dir(fullfile(getenv('GSHHS'), '*.mat')));
            savedXY = gshhscoastline('c', 'SaveData', true, 'BeQuiet', true);
            t.verifyNotEmpty(xy);
            t.verifyEqual(xy, savedXY);
        end

        function forcedUnsavedRebuildPreservesBothCaches(t)
            % Mark both cached structures so a skipped rebuild or a rewrite is visible.
            [~, ~, coasts] = gshhscoastline('c', 'BeQuiet', true);
            GshhsCoasts = coasts;
            GshhsCoasts(1).Area = 0;
            save(t.StructFile, 'GshhsCoasts', '-append');
            save(t.CoastlineFile, 'GshhsCoasts', '-append');
            structBytes = readBytes(t.StructFile);
            coastlineBytes = readBytes(t.CoastlineFile);

            [~, ~, rebuilt] = gshhscoastline('c', 'ForceNew', true, ...
                'SaveData', false, 'BeQuiet', true);
            t.verifyEqual([rebuilt.Area], [coasts.Area]);
            t.verifyEqual(readBytes(t.StructFile), structBytes);
            t.verifyEqual(readBytes(t.CoastlineFile), coastlineBytes);
        end

        function savedCoastlineLoadsWithoutSourceFiles(t)
            % Saving creates both caches and the final cache supplies all outputs.
            [xy, polygon, coasts] = gshhscoastline('c', 'SaveData', true, 'BeQuiet', true);
            t.assertTrue(isfile(t.StructFile));
            t.assertTrue(isfile(t.CoastlineFile));
            t.verifyTrue(ismember('GshhsCoasts', who('-file', t.StructFile)));
            delete(fullfile(getenv('GSHHS'), 'gshhs_c.b'), t.StructFile);

            [cachedXY, cachedPolygon, cachedCoasts] = gshhscoastline('c', 'BeQuiet', true);
            t.verifyEqual(cachedXY, xy);
            t.verifyEqual(cachedPolygon, polygon);
            t.verifyEqual(cachedCoasts, coasts);
        end

    end

end

function bytes = readBytes(fileName)
    file = fopen(fileName, 'rb');
    cleanup = onCleanup(@() fclose(file));
    bytes = fread(file, Inf, '*uint8');
end

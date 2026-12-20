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
            xy = ulmo.region.gshhscoastline('c', 'SaveData', false, 'BeQuiet', true);
            t.verifyEmpty(dir(fullfile(getenv('GSHHS'), '*.mat')));
            savedXY = ulmo.region.gshhscoastline('c', 'SaveData', true, 'BeQuiet', true);
            t.verifyNotEmpty(xy);
            t.verifyEqual(xy, savedXY);
        end

        function forcedUnsavedRebuildPreservesBothCaches(t)
            % Mark both cached structures so a skipped rebuild or a rewrite is visible.
            [~, ~, coasts] = ulmo.region.gshhscoastline('c', 'BeQuiet', true);
            GshhsCoasts = coasts;
            GshhsCoasts(1).Area = 0;
            save(t.StructFile, 'GshhsCoasts', '-append');
            save(t.CoastlineFile, 'GshhsCoasts', '-append');
            structBytes = readBytes(t.StructFile);
            coastlineBytes = readBytes(t.CoastlineFile);

            [~, ~, rebuilt] = ulmo.region.gshhscoastline('c', 'ForceNew', true, ...
                'SaveData', false, 'BeQuiet', true);
            t.verifyEqual([rebuilt.Area], [coasts.Area]);
            t.verifyEqual(readBytes(t.StructFile), structBytes);
            t.verifyEqual(readBytes(t.CoastlineFile), coastlineBytes);
        end

        function bufferedAntarctica(t)
            % An outward buffer must contain the original Antarctic shoreline.
            [~, ~, raw] = ulmo.region.gshhscoastline('c', 'SaveData', false, 'BeQuiet', true);
            args = {'Buffer', 0.5, 'LonOrigin', 0, 'LonLim', [-150 145], ...
                'LatLim', [-85 60], 'BeQuiet', true};
            [xy, polygon, coasts] = ulmo.region.gshhscoastline('c', args{:});
            original = raw([raw.Level] == 5);
            buffered = coasts([coasts.Level] == 5);
            t.assertNumElements(original, 1);
            t.assertNumElements(buffered, 1);
            shore = original.Lat ~= -90;
            t.verifyTrue(all(isinterior(buffered.Polygon, original.Lon(shore), original.Lat(shore))));

            % Reload the clipped result from the global buffered coastline cache.
            delete(fullfile(getenv('GSHHS'), 'gshhs_c.b'));
            [cachedXY, cachedPolygon, cachedCoasts] = ulmo.region.gshhscoastline('c', args{:});
            t.verifyEqual(cachedXY, xy);
            t.verifyEqual(cachedPolygon, polygon);
            t.verifyEqual(cachedCoasts, coasts);
        end

        function coastlineAliases(t)
            % Each alias must use the same outline as a direct coastline call.
            xy = ulmo.region.gshhscoastline('c', 'BeQuiet', true);
            [~, lon, lat] = ulmo.region.region2geopoly(xy);
            for name = ["coast", "coasts", "coastline", "coastlines"]
                [~, x, y] = ulmo.region.region2geopoly(name);
                t.verifyEqual(x, lon);
                t.verifyEqual(y, lat);
            end
        end

        function savedCoastlineLoadsWithoutSourceFiles(t)
            % Saving creates both caches and the final cache supplies all outputs.
            [xy, polygon, coasts] = ulmo.region.gshhscoastline('c', 'SaveData', true, 'BeQuiet', true);
            t.assertTrue(isfile(t.StructFile));
            t.assertTrue(isfile(t.CoastlineFile));
            t.verifyTrue(ismember('GshhsCoasts', who('-file', t.StructFile)));
            delete(fullfile(getenv('GSHHS'), 'gshhs_c.b'), t.StructFile);

            [cachedXY, cachedPolygon, cachedCoasts] = ulmo.region.gshhscoastline('c', 'BeQuiet', true);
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

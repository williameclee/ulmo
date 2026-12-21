%% REGIONMASKPOLARTEST - Checks geographic polar masks and cache reuse.
%
% Created by
%   2026/11/04, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/21, En-Chi Lee (williameclee@gmail.com)

classdef regionmaskPolarTest < matlab.unittest.TestCase

    properties
        Root
        Polygon = [10 60; 20 60; 20 65; 10 65; 10 60]
    end

    properties (TestParameter)
        buf = {0, 1.5}
        arcticCell = {{'arctic'}, {'arctic', 2}, {"ulmo.region.arctic", 2, 1.5}}
    end

    methods (TestMethodSetup)

        function arcticCoastlines(t)
            % Exercise the real Arctic reader with isolated geographic and rotated caches.
            folder = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            t.Root = folder.Folder;
            coasts = fullfile(t.Root, 'COASTS');
            mkdir(coasts);
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', t.Root));
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('COASTS', coasts));
            fixtures = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fixtures));
            writeArcticCoastlineFixture(coasts, t.Polygon);
        end

    end

    methods (Test)

        function geographicMaskAndCache(t, buf)
            % A ulmo.GeoRegion and its geographic polygon must select the same cells.
            lon = 0.25:0.5:359.75;
            lat = -34.75:0.5:74.75;
            expected = ulmo.region.regionmask(t.Polygon, lon, lat, exteriorBuffer = buf, ...
                SaveData = false, BeQuiet = true);
            actual = ulmo.region.regionmask(ulmo.GeoRegion('arctic'), lon, lat, ...
                exteriorBuffer = buf, BeQuiet = true);
            t.verifyEqual(actual, expected);
            [cached, x, y] = ulmo.region.regionmask(ulmo.GeoRegion('arctic'), lon, lat, ...
                exteriorBuffer = buf, Format = 'ndgrid', BeQuiet = true);
            [expectedX, expectedY] = ndgrid(lon, lat);
            t.verifyEqual(cached, expected.');
            t.verifyEqual(x, expectedX);
            t.verifyEqual(y, expectedY);
            t.verifyEqual(ulmo.region.regionmask('arctic', lon, lat, exteriorBuffer = buf, ...
                BeQuiet = true), expected);
        end

        function polarBoundaryCell(t, arcticCell)
            % Each positional argument selects a distinct geographic coastline.
            args = arcticCell(2:end);
            polygon = t.Polygon + [20 * numel(args), 0];
            coastFile = oceanfilename('arctic', args{:}, "RotateBack", true);
            p = polyshape(polygon);
            XY = ulmo.region.geometry.poly2xy(p);
            save(coastFile, 'XY', 'p');

            % Sample grid centres away from the edges of the rectangle.
            lon = 0.5:89.5;
            lat = 55.5:69.5;
            expected = ulmo.region.regionmask(polygon, lon, lat, SaveData = false, BeQuiet = true);

            % A rotated mask with the old cell filename must be ignored.
            folder = fullfile(t.Root, 'REGIONMASK');
            mkdir(folder);
            name = strjoin(string(arcticCell), '_');
            gridSuffix = "-H1-Box0.5_89.5_55.5_69.5.mat";
            mask = ~expected;
            save(fullfile(folder, "REGIONMASK-" + name + gridSuffix), 'mask');
            actual = ulmo.region.regionmask(arcticCell, lon, lat, BeQuiet = true);
            t.verifyEqual(actual, expected);

            file = fullfile(folder, "REGIONMASK-" + name + "-rotb" + gridSuffix);
            t.assertTrue(isfile(file));
            % A pre-rename geographic cache holds a distinguishable mask.
            saved = load(file, 'mask');
            t.verifyEqual(saved.mask, expected);
            save(file, 'mask', 'lon', 'lat');
            [cached, x, y] = ulmo.region.regionmask(arcticCell, lon, lat, BeQuiet = true);
            [expectedX, expectedY] = meshgrid(lon, lat);
            t.verifyEqual(cached, mask);
            t.verifyEqual(x, expectedX);
            t.verifyEqual(y, expectedY);
            refreshed = ulmo.region.regionmask(arcticCell, lon, lat, ...
                Forcenew = true, SaveData = false, BeQuiet = true);
            t.verifyEqual(refreshed, expected);
            saved = load(file, 'mask');
            t.verifyEqual(saved.mask, mask);
        end

        function ignoresRotatedMaskCache(t, buf)
            % Legacy mask files contain the old equatorial selection.
            lon = 0:2:358;
            lat = -40:2:80;
            mask = false(numel(lat), numel(lon));
            mask(lat == 0, lon == 180) = true;
            extBuf = buf;
            folder = fullfile(t.Root, 'REGIONMASK');
            mkdir(folder);
            name = 'Arctic';

            if buf > 0
                name = sprintf('%s-E%s', name, num2str(buf));
            end

            path = fullfile(folder, sprintf('REGIONMASK-%s-H2-Box0_358_-40_80.mat', name));
            save(path, 'mask', 'lon', 'lat', 'extBuf');
            expected = ulmo.region.regionmask(t.Polygon, lon, lat, exteriorBuffer = buf, ...
                SaveData = false, BeQuiet = true);
            actual = ulmo.region.regionmask(ulmo.GeoRegion('arctic'), lon, lat, ...
                exteriorBuffer = buf, BeQuiet = true);
            t.verifyEqual(actual, expected);
        end

    end

end

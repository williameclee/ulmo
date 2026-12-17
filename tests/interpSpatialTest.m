%% INTERPSPATIALTEST - Checks spatial interpolation on global longitude grids.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

classdef interpSpatialTest < matlab.unittest.TestCase

    properties (Constant)
        Lon = (-179.5:179.5).'
        Lat = -59.5:89.5
    end

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root, IncludingSubfolders = true));
        end

    end

    methods (Test)

        function wrapsLongitudeWithoutExtrapolatingLatitude(testCase)
            data = abs(testCase.Lon) + 2 * testCase.Lat;
            [grid, lon, lat] = interpSpatial(testCase.Lon, testCase.Lat, data, 1, 0);
            testCase.verifyEqual(lon, (-180:180).');
            testCase.verifyEqual(lat, -90:90);
            expected = min(max(abs(lon), 0.5), 179.5) + 2 * lat;
            expected(:, lat < -59.5 | lat > 89.5) = NaN;
            testCase.verifyEqual(grid, expected);
        end

        function usesPeriodicNeighboursForCubicInterpolation(testCase)
            % This field repeats every 180 degrees. Cubic interpolation near
            % Greenwich must give the same values as near the antimeridian.
            inLon = (1:360).';
            inLat = -89:89;
            data = cosd(2 * inLon) + sind(inLat);
            [grid, lon, lat] = interpSpatial(inLon, inLat, data, 2, 180.5, "cubic");

            testCase.verifyEqual(grid(lon == 0.5, lat == 0), grid(lon == 180.5, lat == 0), AbsTol = 1e-12);
            testCase.verifyEqual(grid(lon == 358.5, lat == 0), grid(lon == 178.5, lat == 0), AbsTol = 1e-12);
        end

        function preservesMissingCellsAndEpochs(testCase)
            data = abs(testCase.Lon) + 2 * testCase.Lat;
            grids = cat(3, data, data + 1, nan(size(data)));
            grids(180, 60, 1) = NaN;
            [grid, lon, lat] = interpSpatial(testCase.Lon, testCase.Lat, grids, 2, 180);
            testCase.verifyEqual(lon, (0:2:360).');
            testCase.verifyEqual(lat, -90:2:90);
            testCase.verifyEqual(grid(1, :, :), grid(end, :, :));
            testCase.verifyTrue(isnan(grid(1, lat == 0, 1)));
            testCase.verifyEqual(grid(1, lat == 0, 2), 1.5);
            testCase.verifyEqual(grid(lon == 358, lat == 0, 1), 2);
            testCase.verifyTrue(all(isnan(grid(:, :, 3)), 'all'));
        end

        function wrapsLongitudesWestOf180Degrees(testCase)
            data = abs(testCase.Lon) + 2 * testCase.Lat;
            [grid, lon, lat] = interpSpatial(testCase.Lon, testCase.Lat, data, 5, -90);
            testCase.verifyEqual(lon, (-270:5:90).');
            testCase.verifyEqual(lat, -90:5:90);
            testCase.verifyEqual(grid(lon == -200, lat == 5), 170);
        end

    end

end

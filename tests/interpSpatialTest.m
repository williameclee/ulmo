%% INTERPSPATIALTEST - Checks spatial interpolation on global longitude grids.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

classdef interpSpatialTest < matlab.unittest.TestCase

    properties (Constant)
        Lon = (-179.5:179.5).'
        Lat = -59.5:89.5
    end

    properties (TestParameter)
        Precision = {'single', 'double'}
        Method = {'cubic', 'spline', 'makima'}
    end

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root, IncludingSubfolders = true));
        end

    end

    methods (Test)

        function rejectsIntegerGrids(testCase)
            data = zeros(numel(testCase.Lon), numel(testCase.Lat), 'int16');
            testCase.verifyError(@() ulmo.grid.interpSpatial(testCase.Lon, testCase.Lat, data, 1, 0), ...
                'MATLAB:validators:mustBeA');
        end

        function roundsOnlyAfterResampling(testCase)
            % Converting the input to single first would give a zero midpoint.
            lon = (0:90:270).';
            lat = -90:90:90;
            data = repmat([1 + 2^-25; -1; 0; 0], 1, 3);
            grid = ulmo.grid.interpSpatial(lon, lat, data, 45, 180, "linear", ...
                OutputPrecision = "single");
            testCase.verifyEqual(grid(2, 3), single(2^-26));
        end

        function wrapsLongitudeWithoutExtrapolatingLatitude(testCase, Precision)
            data = cast(abs(testCase.Lon) + 2 * testCase.Lat, Precision);
            [grid, lon, lat] = ulmo.grid.interpSpatial(testCase.Lon, testCase.Lat, data, 1, 0);
            testCase.verifyEqual(lon, (-180:180).');
            testCase.verifyEqual(lat, -90:90);
            expected = min(max(abs(lon), 0.5), 179.5) + 2 * lat;
            expected(:, lat < -59.5 | lat > 89.5) = NaN;
            testCase.verifyEqual(grid, cast(expected, Precision));
        end

        function usesPeriodicNeighboursForCubicInterpolation(testCase, Precision)
            % This field repeats every 180 degrees. Cubic interpolation near
            % Greenwich must give the same values as near the antimeridian.
            inLon = (1:360).';
            inLat = -89:89;
            data = cast(cosd(2 * inLon) + sind(inLat), Precision);
            [grid, lon, lat] = ulmo.grid.interpSpatial(inLon, inLat, data, 2, 180.5, "cubic");

            testCase.verifyClass(grid, Precision);
            tolerance = max(1e-12, eps(Precision));
            testCase.verifyEqual(grid(lon == 0.5, lat == 0), grid(lon == 180.5, lat == 0), AbsTol = tolerance);
            testCase.verifyEqual(grid(lon == 358.5, lat == 0), grid(lon == 178.5, lat == 0), AbsTol = tolerance);
        end

        function matchesSinglePrecisionSSHAtGreenwich(testCase, Method)
            % Rounding 1/6-degree cell centres to single precision matters for
            % cubic interpolation. Promotion to double can trigger a spline fit.
            inLon = single((0.5:2159.5).' / 6);
            inLat = single((-29.5:29.5) / 6);
            data = cosd(5 * inLon) + sind(19 * inLon + 3 * inLat);
            [grid, lon, lat] = ulmo.grid.interpSpatial(inLon, inLat, data, 1, 180.37, Method);

            % Use the SSH reader's full coordinate matrices on both sides of 0 degrees.
            [x, y] = meshgrid([inLon(end) - 360; inLon; inLon(1) + 360], inLat);
            field = [data(end, :); data; data(1, :)].';
            idx = lon < 1 | (lon > 359 & lon < 360);
            expected = interp2(x, y, field, lon(idx), [0; 0], Method);
            testCase.verifyNumElements(expected, 2);
            testCase.verifyEqual(grid(idx, lat == 0), expected);
            if strcmp(Method, 'cubic')
                testCase.verifyTrue(all(isnan(grid(:, abs(lat) > 5)), 'all'));
            end
        end

        function dropsRepeatedLongitudeBeforeInterpolation(testCase, Precision)
            % Keep the first copy of the antimeridian and discard the last.
            inLon = (-180:90:180).';
            inLat = -90:90:90;
            data = cast(abs(inLon) + inLat, Precision);
            data(end, :) = NaN;
            [grid, lon, lat] = ulmo.grid.interpSpatial(inLon, inLat, data, 45, 0);
            testCase.verifyEqual(grid, cast(abs(lon) + lat, Precision));
        end

        function returnsMatchingGridUnchanged(testCase, Precision)
            % Resampling would replace the distinct final row at 360 degrees.
            lon = (0:90:360).';
            lat = -90:90:90;
            data = cast(lon + lat + reshape([0, 1], 1, 1, []), Precision);
            data(2, 2, 1) = NaN;
            [grid, x, y] = ulmo.grid.interpSpatial(lon, lat, data, 90, 180);
            testCase.verifyEqual(grid, data);
            testCase.verifyEqual(x, lon);
            testCase.verifyEqual(y, lat);
        end

        function preservesMissingCellsAndEpochs(testCase, Precision)
            data = cast(abs(testCase.Lon) + 2 * testCase.Lat, Precision);
            grids = cat(3, data, data + 1, nan(size(data), 'like', data));
            grids(180, 60, 1) = NaN;
            [grid, lon, lat] = ulmo.grid.interpSpatial(testCase.Lon, testCase.Lat, grids, 2, 180);
            testCase.verifyEqual(lon, (0:2:360).');
            testCase.verifyEqual(lat, -90:2:90);
            testCase.verifyEqual(grid(1, :, :), grid(end, :, :));
            testCase.verifyTrue(isnan(grid(1, lat == 0, 1)));
            testCase.verifyEqual(grid(1, lat == 0, 2), cast(1.5, Precision));
            testCase.verifyEqual(grid(lon == 358, lat == 0, 1), cast(2, Precision));
            testCase.verifyTrue(all(isnan(grid(:, :, 3)), 'all'));
        end

        function wrapsLongitudesWestOf180Degrees(testCase, Precision)
            data = cast(abs(testCase.Lon) + 2 * testCase.Lat, Precision);
            [grid, lon, lat] = ulmo.grid.interpSpatial(testCase.Lon, testCase.Lat, data, 5, -90);
            testCase.verifyEqual(lon, (-270:5:90).');
            testCase.verifyEqual(lat, -90:5:90);
            testCase.verifyEqual(grid(lon == -200, lat == 5), cast(170, Precision));
        end

    end

end

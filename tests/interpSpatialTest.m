%% INTERPSPATIALTEST - Checks spatial interpolation on global longitude grids.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/24, En-Chi Lee (williameclee@gmail.com)

classdef interpSpatialTest < matlab.unittest.TestCase

    properties (Constant)
        Lon = (-179.5:179.5).'
        Lat = -59.5:89.5
    end

    properties (TestParameter)
        Precision = {'single', 'double'}
        Method = {'nearest', 'linear', 'cubic', 'spline', 'makima'}
        MissingSliceMethod = {'spline', 'makima'}
        DimOrder = {'lonlat', 'latlon'}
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

        function rejectsIncompatibleDimensions(testCase)
            % Neither coordinate alone is sufficient to identify a valid grid.
            lon = (0:90:270).';
            lat = -90:90:90;
            for gridSize = {[4, 2], [3, 2], [2, 4], [2, 3]}
                data = zeros(gridSize{1});
                testCase.verifyError(@() ulmo.grid.interpSpatial(lon, lat, data, 90, 180), ...
                    'ULMO:Interpolation:DimensionMismatch');
            end
        end

        function treatsSquareGridAsLatitudeFirst(testCase)
            % The equator lies halfway between the two middle rows.
            lon = (0:90:270).';
            lat = -90:60:90;
            data = [1, 2, 3, 4; 10, 20, 30, 40; 12, 24, 36, 48; 5, 6, 7, 8];
            [grid, x, y] = ulmo.grid.interpSpatial(lon, lat, data, 90, 180);
            testCase.verifyEqual(x, (0:90:360).');
            testCase.verifyEqual(y, -90:90:90);
            testCase.verifyEqual(grid, [1, 2, 3, 4, 1; 11, 22, 33, 44, 11; 5, 6, 7, 8, 5]);
        end

        function preservesEmptySchedule(testCase, DimOrder)
            % Resampling an empty schedule still changes the spatial dimensions.
            data = zeros(3, 4, 0, 'single');
            expected = zeros(5, 9, 0, 'double');
            if strcmp(DimOrder, 'lonlat')
                data = permute(data, [2, 1, 3]);
                expected = permute(expected, [2, 1, 3]);
            end
            [grid, lon, lat] = ulmo.grid.interpSpatial((0:90:270).', -90:90:90, data, 45, 0, ...
                OutputPrecision = "double");
            testCase.verifyEqual(grid, expected);
            testCase.verifyEqual(lon, (-180:45:180).');
            testCase.verifyEqual(lat, -90:45:90);
        end

        function rejectsMissingSlice(testCase, MissingSliceMethod, DimOrder)
            % Spline and makima require finite samples in every slice.
            lon = (0:45:315).';
            lat = -75:30:75;
            data = nan(numel(lon), numel(lat));
            if strcmp(DimOrder, 'latlon')
                data = data.';
            end
            testCase.verifyError(@() ulmo.grid.interpSpatial(lon, lat, data, 15, 0, MissingSliceMethod), ...
                'MATLAB:interp2:NotEnoughPointsNanStrip');
        end

        function matchesReference(testCase, Method, Precision, DimOrder)
            % A nonseparable field can expose changes in the order of interpolation.
            inLon = cast((-165:15:195).', Precision);
            inLat = cast(-75:15:60, Precision);
            field = sind(3 * inLon + inLat) + cosd(inLon - 4 * inLat);
            data = cat(3, field, field.^2, nan(size(field), 'like', field));
            data(end, :, 1) = 100;
            % One missing cell affects one latitude and one longitude. A
            % gap at the same longitude affects more latitudes than longitudes.
            data(10, 5, 2) = NaN;
            if ismember(Method, {'spline', 'makima'})
                data(:, :, 3) = field;
                data(10, 5:7, 3) = NaN;
            end

            % The shifted grid samples both sides of 0 degrees and extends
            % beyond the source latitudes. Compare in latitude-first order.
            if strcmp(DimOrder, 'latlon')
                data = permute(data, [2, 1, 3]);
            end
            [expected, x, y] = interpolateReference(inLon, inLat, data, 6, 178.5, Method, DimOrder);
            [grid, lon, lat] = ulmo.grid.interpSpatial(inLon, inLat, data, 6, 178.5, Method);
            if strcmp(DimOrder, 'lonlat')
                grid = permute(grid, [2, 1, 3]);
            end
            testCase.verifyEqual(lon, x);
            testCase.verifyEqual(lat, y);
            testCase.assertSize(grid, size(expected));
            testCase.verifyClass(grid, Precision);
            testCase.assertEqual(isnan(grid), isnan(expected));
            if strcmp(Method, 'nearest')
                testCase.verifyEqual(grid, expected);
                return
            end

            % Allow round-off at the scale of the reference values.
            idx = isfinite(expected);
            values = double(expected(idx));
            difference = double(grid(idx)) - values;
            tolerance = 32 * double(eps(Precision)) * max(1, max(abs(values)));
            testCase.log(2, sprintf('%s %s %s: max abs %.6g, RMS %.6g, tolerance %.6g', ...
                Method, Precision, DimOrder, max(abs(difference)), rms(difference), tolerance));
            testCase.verifyLessThanOrEqual(max(abs(difference)), tolerance);
        end

        function matchesCubicOnNonuniformLatitudes(testCase, DimOrder)
            % Cubic interpolation switches to a spline on this descending grid.
            inLon = (0:30:330).';
            inLat = [75, 60, 25, 0, -15, -30, -60, -75];
            data = sind(3 * inLon + inLat) + cosd(inLon - 4 * inLat);
            data(4, 3:4) = NaN;
            if strcmp(DimOrder, 'latlon')
                data = data.';
            end
            expected = interpolateReference(inLon, inLat, data, 15, 3, "cubic", DimOrder);
            grid = ulmo.grid.interpSpatial(inLon, inLat, data, 15, 3, "cubic");
            if strcmp(DimOrder, 'lonlat')
                grid = grid.';
            end
            testCase.verifyEqual(grid, expected);
        end

        function roundsOnlyAfterResampling(testCase, DimOrder)
            % Converting the input to single first would give a zero midpoint.
            lon = (0:90:270).';
            lat = -90:90:90;
            data = repmat([1 + 2^-25; -1; 0; 0], 1, 3);
            if strcmp(DimOrder, 'latlon')
                data = data.';
            end
            grid = ulmo.grid.interpSpatial(lon, lat, data, 45, 180, "linear", ...
                OutputPrecision = "single");
            if strcmp(DimOrder, 'latlon')
                grid = grid.';
            end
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

        function matchesSinglePrecisionSSHAtGreenwich(testCase, Method, DimOrder)
            % Rounding 1/6-degree cell centres to single precision matters for
            % cubic interpolation. Promotion to double can trigger a spline fit.
            inLon = single((0.5:2159.5).' / 6);
            inLat = single((-29.5:29.5) / 6);
            data = cosd(5 * inLon) + sind(19 * inLon + 3 * inLat);
            if strcmp(DimOrder, 'latlon')
                [grid, lon, lat] = ulmo.grid.interpSpatial(inLon, inLat, data.', 1, 180.37, Method);
                grid = grid.';
            else
                [grid, lon, lat] = ulmo.grid.interpSpatial(inLon, inLat, data, 1, 180.37, Method);
            end

            % Use the SSH reader's full coordinate matrices on both sides of 0 degrees.
            [x, y] = meshgrid([inLon(end) - 360; inLon; inLon(1) + 360], inLat);
            field = [data(end, :); data; data(1, :)].';
            idx = lon < 1 | (lon > 359 & lon < 360);
            expected = interp2(x, y, field, lon(idx), [0; 0], Method);
            testCase.verifyNumElements(expected, 2);
            testCase.verifyEqual(grid(idx, lat == 0), expected);
            if strcmp(Method, 'cubic')
                testCase.verifyTrue(all(isnan(grid(:, abs(lat) > 5)), 'all'));
            elseif ismember(Method, {'spline', 'makima'})
                % Extrapolation amplifies round-off when the axes are reversed.
                poles = interp2(x, y, field, lon(idx).', [-90; 90], Method);
                testCase.verifyEqual(grid(idx, [1, end]), poles.');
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

        function returnsMatchingGridUnchanged(testCase, Precision, DimOrder)
            % Resampling would replace the distinct values at 360 degrees.
            lon = (0:90:360).';
            lat = -90:90:90;
            data = cast(lon + lat + reshape([0, 1], 1, 1, []), Precision);
            data(2, 2, 1) = NaN;
            if strcmp(DimOrder, 'latlon')
                data = permute(data, [2, 1, 3]);
            end
            [grid, x, y] = ulmo.grid.interpSpatial(lon, lat, data, 90, 180, ...
                OutputPrecision = "single");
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

function [grid, lon, lat] = interpolateReference(inLon, inLat, data, meshSize, lonOrigin, method, dimOrder)
% Reproduce the original SSH permutations and longitude-first interpolation.
% Return both orders in latitude-first order for comparison.
if strcmp(dimOrder, 'latlon')
    data = permute(data, [2, 1, 3]);
end
lon = (-180:meshSize:180).' + lonOrigin;
lat = -90:meshSize:90;
if inLon(end) - inLon(1) == 360
    inLon = inLon(1:end-1);
    data = data(1:end-1, :, :);
end
[inLon, order] = sort(mod(inLon, 360));
data = data(order, :, :);
inLon = [inLon(end) - 360; inLon; inLon(1) + 360];
data = cat(1, data(end, :, :), data, data(1, :, :));
[x, y] = meshgrid(mod(lon, 360), lat);
grid = nan(numel(lon), numel(lat), size(data, 3), 'like', data);
for iDate = 1:size(data, 3)
    grid(:, :, iDate) = interp2(inLon, inLat, data(:, :, iDate).', x, y, method).';
end
grid = permute(grid, [2, 1, 3]);
end

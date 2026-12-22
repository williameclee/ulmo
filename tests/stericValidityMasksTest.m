%% STERICVALIDITYMASKSTEST - Tests shared validity rules for steric fields.
% Uses temporary grids covering observed shallow water, intermittent deep
% observations, finite zeros and cells outside the product coverage.
%
% Created by
%   2026/11/21, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

classdef stericValidityMasksTest < matlab.unittest.TestCase

    properties
        data
        nativePath
        deepPath
    end

    methods (TestMethodSetup)

        function prepare(testCase)
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', folder.Folder));
            testCase.nativePath = ulmo.steric.stericfilepath('EN4c14');
            [parent, name] = fileparts(testCase.nativePath);
            testCase.deepPath = fullfile(parent, [name, '-deep.mat']);
            mkdir(parent);

            data.lon = [0, 90, 180, 270];
            data.lat = [-45; 45];
            data.dates = datetime(2020, 1, (1:2:9)');
            data.shallowStericSl = repmat([2, 4, 8, NaN; 3, 4, 5, 6], 1, 1, 5);
            data.deepStericSl = repmat([NaN, 6, 0, NaN; 2, 2, 2, 2], 1, 1, 5);
            data.stericSl = data.shallowStericSl + data.deepStericSl;
            data.stericSl(1, 1, :) = data.shallowStericSl(1, 1, :);
            data.deepStericSl(1, 2, 2) = NaN;
            data.shallowHalostericSl = data.shallowStericSl / 2;
            data.deepHalostericSl = data.deepStericSl / 2;
            data.halostericSl = data.stericSl / 2;

            testCase.data = data;
            testCase.writeNative();
        end

    end

    methods (Test)

        function interpolatesBothSpatialOrdersAcrossRepeatedLongitude(testCase)
            lon = -180:90:180;
            lat = (-90:90:90).';
            dates = testCase.data.dates;
            stericSl = abs(lon) + 2 * lat + reshape(1:numel(dates), 1, 1, []);
            for iOrder = 1:2
                save(testCase.nativePath, 'stericSl', 'lon', 'lat', 'dates');
                [grid, ~, times, x, y] = ulmo.steric.steric2lonlatt('EN4c14', MeshSize = 45, ...
                    LonOrigin = 0, SaveData = false, BeQuiet = true);
                testCase.verifyEqual(x, -180:45:180);
                testCase.verifyEqual(y, (-90:45:90).');
                testCase.verifyEqual(times, dates);
                testCase.verifyEqual(grid, abs(x) + 2 * y + reshape(1:numel(dates), 1, 1, []));
                stericSl = permute(stericSl, [2, 1, 3]);
            end
        end

        function nativeAndResidualDeepGrids(testCase)
            % A finite zero in any component establishes deep coverage.
            data = testCase.data;
            data.deepStericSl(1, 3, 1:4) = NaN;
            data.deepHalostericSl(1, 3, :) = NaN;
            data.deepStericSl(1, 4, 1) = 9; % Deep value outside the product ocean mask.
            data.deepStericSl(2, 1, 1) = Inf;
            data.deepHalostericSl(2, 2, 1) = NaN;
            data.shallowStericSl(1, 1, 3) = NaN;
            data.shallowStericSl(1, 2, 3) = NaN;
            testCase.data = data;
            testCase.writeNative();

            deep = ulmo.steric.steric2lonlatt('EN4c14', Depth = 'deep', BeQuiet = true);
            testCase.verifyEqual(reshape(deep(1, 1, :), [], 1), [0; 0; NaN; 0; 0]);
            testCase.verifyEqual(reshape(deep(1, 2, :), [], 1), [6; NaN; 6; 6; 6]);
            testCase.verifyEqual(reshape(deep(1, 3, :), [], 1), [NaN; NaN; NaN; NaN; 0]);
            testCase.verifyTrue(all(isnan(deep(1, 4, :)), 'all'));
            testCase.verifyEqual(deep(2, 1, 1), Inf);
            residual = ulmo.steric.steric2lonlatt('EN4c14', Depth = 'deep', Component = 'non-halosteric', BeQuiet = true);
            testCase.verifyEqual(residual(1, 1, 1), 0);
            testCase.verifyEqual(residual(1, 2, 1), 3);
            testCase.verifyTrue(isnan(residual(2, 2, 1)));

            cache = load(testCase.deepPath);
            testCase.verifyEqual(cache.oceanMask, logical([1, 1, 1, 0; 1, 1, 1, 1]));
            testCase.verifyEqual(cache.deepOceanMask, logical([0, 1, 1, 1; 1, 1, 1, 1]));
            testCase.verifyEqual(cache.nativeLon, data.lon);
            testCase.verifyEqual(cache.nativeLat, data.lat);
            testCase.verifyEqual(cache.deepStericSl, deep);
            testCase.verifyEqual(load(testCase.nativePath), data);
        end

        function commonAreaForAllDepthMeans(testCase)
            % All positive-weight cells have the same area in this fixture.
            % A shallow-water zero retains its weight while the intermittent
            % deep value removes the whole cell from the second epoch.
            request = ["full-depth", "shallow", "deep"];
            means = ulmo.steric.steric2gmsl('EN4c14', repmat("total", size(request)), request, BeQuiet = true);
            weights = [7; 6; 7; 7; 7];
            sums = [32, 28, 32, 32, 32; 14, 8, 14, 14, 14]';
            testCase.verifyEqual(means(:, 2:3), sums ./ weights, AbsTol = 1e-12);
            testCase.verifyEqual(means(:, 1), sum(means(:, 2:3), 2));
            cached = ulmo.steric.steric2gmsl('EN4c14', repmat("total", size(request)), request, BeQuiet = true);
            testCase.verifyEqual(cached, means);

            stored = load(testCase.nativePath);
            original = fieldnames(testCase.data);

            for iField = 1:numel(original)
                name = original{iField};
                testCase.verifyEqual(stored.(name), testCase.data.(name));
            end

        end

        function fillingPrecedesEpochAveraging(testCase)
            % At this cell each source field has monthly observations, but
            % they occur on different days. The deep grid has no valid zero.
            data = testCase.data;
            data.dates(end) = datetime(2020, 1, 20);
            data.stericSl(1, 1, 2:5) = NaN;
            data.shallowStericSl(1, 1, 1) = NaN;
            testCase.data = data;
            testCase.writeNative();

            deep = ulmo.steric.steric2lonlatt('EN4c14', TimeStep = 'midmonth', Depth = 'deep', BeQuiet = true);
            full = ulmo.steric.steric2lonlatt('EN4c14', TimeStep = 'midmonth', Depth = 'full-depth', BeQuiet = true);
            shallow = ulmo.steric.steric2lonlatt('EN4c14', TimeStep = 'midmonth', Depth = 'shallow', BeQuiet = true);
            testCase.verifyEqual(full(1, 1), 2);
            testCase.verifyEqual(shallow(1, 1), 2);
            testCase.verifyTrue(isnan(deep(1, 1)));
            testCase.verifyEqual(deep(1, 2), 6);

            delete(testCase.nativePath);
            cached = ulmo.steric.steric2lonlatt('EN4c14', TimeStep = 'midmonth', Depth = 'deep', BeQuiet = true);
            testCase.verifyEqual(cached, deep);
        end

        function spatialMasksUseInterpolatedFields(testCase)
            % The midpoint beside shallow water has no finite interpolated
            % deep value. The adjacent midpoint retains intermittent coverage.
            [spatial, ~, ~, lon, lat] = ulmo.steric.steric2lonlatt('EN4c14', MeshSize = 45, Depth = 'deep', BeQuiet = true);
            cache = load(ulmo.steric.stericfilepath('EN4c14', [], 45, [], "linear"));
            shallowRow = lat == -45;
            shallowLon = lon == 45;
            deepRow = lat == 0;
            deepLon = lon == 135;
            testCase.verifySize(cache.oceanMask, size(spatial, 1:2));
            testCase.verifySize(cache.deepOceanMask, size(spatial, 1:2));
            testCase.verifyEqual(cache.lon(:), lon(:));
            testCase.verifyEqual(cache.lat(:), lat(:));
            testCase.verifyTrue(cache.oceanMask(shallowRow, shallowLon));
            testCase.verifyFalse(cache.deepOceanMask(shallowRow, shallowLon));
            testCase.verifyEqual(spatial(shallowRow, shallowLon, 1), 0);
            testCase.verifyTrue(cache.deepOceanMask(deepRow, deepLon));
            testCase.verifyEqual(spatial(deepRow, deepLon, 1), 2.5, AbsTol = 1e-12);
            testCase.verifyTrue(isnan(spatial(deepRow, deepLon, 2)));
            testCase.verifyEqual(ulmo.steric.steric2lonlatt('EN4c14', MeshSize = 45, Depth = 'deep', BeQuiet = true), spatial);
        end

        function spatialMasksWithTemporalProcessing(testCase)
            data = testCase.data;
            data.dates(end) = datetime(2020, 1, 20);
            testCase.data = data;
            testCase.writeNative();

            [averaged, ~, ~, lon, lat] = ulmo.steric.steric2lonlatt( ...
                'EN4c14', TimeStep = 'midmonth', MeshSize = 45, Depth = 'deep', BeQuiet = true);
            testCase.verifyEqual(averaged(lat == -45, lon == 45), 0);
            testCase.verifyEqual(averaged(lat == 0, lon == 135), 2.5, AbsTol = 1e-12);

            [interpolated, ~, dates, lon, lat] = ulmo.steric.steric2lonlatt( ...
                'EN4c14', TimeStep = days(1), MeshSize = 45, Depth = 'deep', BeQuiet = true);
            testCase.verifyEqual(dates(2), data.dates(1) + days(1));
            shallow = interpolated(lat == -45, lon == 45, :);
            testCase.verifyEqual(shallow, zeros(size(shallow)));
        end

        function fillingPrecedesTemporalInterpolationOnNativeGrid(testCase)
            % Interpolation uses the shallow-water zeros at the native dates.
            [temporal, ~, dates] = ulmo.steric.steric2lonlatt('EN4c14', TimeStep = days(1), ...
                Depth = 'deep', BeQuiet = true);
            testCase.verifyEqual(reshape(temporal(1, 1, :), [], 1), zeros(numel(dates), 1));
            testCase.verifyEqual(dates(2), testCase.data.dates(1) + days(1));
            testCase.verifyTrue(all(isnan(temporal(1, 4, :)), 'all'));
            processedPath = ulmo.steric.stericfilepath('EN4c14', days(1), [], [], "linear");
            cache = load(processedPath, 'oceanMask', 'deepOceanMask', 'creationDate');
            testCase.verifyTrue(isdatetime(cache.creationDate));
            testCase.verifyFalse(cache.deepOceanMask(1, 1));
        end

        function nativeCacheReadsAndForcedRefresh(testCase)
            first = ulmo.steric.steric2lonlatt('EN4c14', Depth = 'deep', SaveData = false, BeQuiet = true);
            testCase.verifyFalse(isfile(testCase.deepPath));
            saved = ulmo.steric.steric2lonlatt('EN4c14', Depth = 'deep', BeQuiet = true);
            testCase.verifyEqual(saved, first);

            creationDate = datetime(2000, 1, 1);
            save(testCase.deepPath, 'creationDate', '-append');
            oldCache = load(testCase.deepPath);
            data = testCase.data;
            data.deepStericSl(1, 1, :) = 1;
            data.stericSl(1, 1, :) = 3;
            testCase.data = data;
            testCase.writeNative();
            testCase.verifyEqual(ulmo.steric.steric2lonlatt('EN4c14', Depth = 'deep', BeQuiet = true), saved);

            fresh = ulmo.steric.steric2lonlatt('EN4c14', Depth = 'deep', ...
                ForceNew = true, SaveData = false, BeQuiet = true);
            testCase.verifyEqual(fresh(1, 1, 1), 1);
            testCase.verifyEqual(load(testCase.deepPath), oldCache);
            testCase.verifyEqual(load(testCase.nativePath), data);

            refreshed = ulmo.steric.steric2lonlatt('EN4c14', Depth = 'deep', ForceNew = true, BeQuiet = true);
            cache = load(testCase.deepPath);
            testCase.verifyEqual(refreshed, fresh);
            testCase.verifyGreaterThan(cache.creationDate, oldCache.creationDate);
            testCase.verifyTrue(cache.deepOceanMask(1, 1));
            testCase.verifyTrue(all(isnan(cache.deepHalostericSl(1, 1, :)), 'all'));
        end

    end

    methods (Access = private)

        function writeNative(testCase)
            data = testCase.data;
            save(testCase.nativePath, '-struct', 'data', '-v7.3');
        end

    end

end

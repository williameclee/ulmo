%% STERIC2GMSLTEST - Tests native steric means, field availability and cache reuse.
%
% Syntax
%   results = runtests('tests/steric2gmslTest.m')
%
% Notes
%   Exercises component/layer means on uniform and nonuniform latitude grids,
%   finite support, native schemas, output formats and cache reuse/rebuilding.
%   Latitude cases include descending order and clipped polar boundaries.
%   Each test writes synthetic MAT files to a temporary IFILES folder.
%
% Created by
%   2026/11/04, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/21, En-Chi Lee (williameclee@gmail.com)

classdef steric2gmslTest < matlab.unittest.TestCase

    properties
        nativePath
        data
    end

    methods (TestMethodSetup)

        function prepareNativeFile(testCase)
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', folder.Folder));
            testCase.nativePath = ulmo.steric.stericfilepath('EN4c14');
            mkdir(fileparts(testCase.nativePath));
            data.lon = [0, 120, 240];
            data.lat = [0; 60];
            data.dates = datetime(2020, 1, (1:5)');
            base = [1, 3, 5; 2, 4, 6] + reshape(0:4, 1, 1, []);
            data.shallowHalostericSl = base;
            data.deepHalostericSl = 0.5 * base - 0.5;
            data.halostericSl = data.shallowHalostericSl + data.deepHalostericSl;
            data.shallowThermostericSl = 2 * base;
            data.deepThermostericSl = base + 1;
            data.thermostericSl = data.shallowThermostericSl + data.deepThermostericSl;
            data.shallowStericSl = 10 * base;
            data.deepStericSl = base + 2;
            data.stericSl = data.shallowStericSl + data.deepStericSl;
            data.preservedNote = 'An unrelated native variable';
            testCase.data = data;
            testCase.writeNative;
        end

    end

    methods (Test)

        function weightedComponentsAndResiduals(testCase)
            % Independent latitude-weighted base mean: (9 + 0.5*12)/4.5.
            baseMean = 10/3 + (0:4)';
            expected = [11 * baseMean + 2, 3 * baseMean + 1, 1.5 * baseMean - 0.5, ...
                            8 * baseMean + 1, 9.5 * baseMean + 2.5];
            components = ["total", "thermosteric", "halosteric", "non-thermosteric", "non-halosteric"];

            for iComponent = 1:numel(components)
                [actual, dates] = ulmo.steric.steric2gmsl('EN4c14', components(iComponent), BeQuiet = true);
                testCase.verifyEqual(actual, expected(:, iComponent), AbsTol = 1e-12);
                testCase.verifyEqual(dates, testCase.data.dates);
            end

            stored = load(testCase.nativePath);
            testCase.verifyEqual(stored.preservedNote, testCase.data.preservedNote);
            original = fieldnames(testCase.data);

            for iName = 1:numel(original)
                testCase.verifyEqual(stored.(original{iName}), testCase.data.(original{iName}));
            end

            cached = who('-file', testCase.nativePath);
            testCase.verifyEqual(nnz(endsWith(cached, 'Gmsl')), 9);
            testCase.verifyFalse(any(contains(lower(string(cached)), ["nonthermosteric", "nonhalosteric"])));
            difference = ulmo.steric.steric2gmsl('EN4c14', 'non-thermosteric', BeQuiet = true);
            testCase.verifyEqual(difference, stored.stericGmsl - stored.thermostericGmsl);
            testCase.verifyNotEqual(difference, stored.halostericGmsl);
        end

        function differenceIgnoresPreviouslyCachedValues(testCase)
            total = ulmo.steric.steric2gmsl('EN4c14', 'total', BeQuiet = true);
            thermo = ulmo.steric.steric2gmsl('EN4c14', 'thermosteric', BeQuiet = true);
            halo = ulmo.steric.steric2gmsl('EN4c14', 'halosteric', BeQuiet = true);
            nonThermostericGmsl = -999 * ones(size(total));
            nonHalostericGmsl = nonThermostericGmsl;
            save(testCase.nativePath, 'nonThermostericGmsl', 'nonHalostericGmsl', '-append');
            testCase.verifyEqual(ulmo.steric.steric2gmsl('EN4c14', 'non-thermosteric', BeQuiet = true), total - thermo);
            testCase.verifyEqual(ulmo.steric.steric2gmsl('EN4c14', 'non-halosteric', BeQuiet = true), total - halo);
        end

        function pairedLayersOnColdCache(testCase)
            % Pair by linear index across different shapes and retain duplicates.
            types = ["halosteric", "non-thermosteric"; "total", "halosteric"];
            depths = {'deep', "shallow", 'full-depth', "deep"};
            before = testCase.fileBytes;
            [actual, dates] = ulmo.steric.steric2gmsl('EN4c14', types, depths, ...
                SaveData = false, Unit = "mm", TimeFormat = "datenum", BeQuiet = true);
            baseMean = 10/3 + (0:4)';
            haloDeep = 0.5 * baseMean - 0.5;
            expected = [haloDeep, 10 * baseMean, 8 * baseMean + 1, haloDeep];
            testCase.verifyEqual(actual, 1000 * expected, AbsTol = 1e-8);
            testCase.verifyEqual(dates, datenum(testCase.data.dates)); %#ok<DATNM>
            testCase.verifyEqual(testCase.fileBytes, before);
        end

        function pairedNativeUpperOceanCoverage(testCase)
            data = testCase.data;
            names = string(fieldnames(data));
            data = rmfield(data, cellstr(names(startsWith(names, ["shallow", "deep"]))));
            path = ulmo.steric.stericfilepath('SIO');
            mkdir(fileparts(path));
            save(path, '-struct', 'data', '-v7.3');
            expected = ulmo.steric.steric2gmsl('SIO', 'total', 'shallow', BeQuiet = true);
            actual = ulmo.steric.steric2gmsl('SIO', ["total", "total"], ["native", "shallow"], BeQuiet = true);
            testCase.verifyEqual(actual, [expected, expected]);
            testCase.verifyError(@() ulmo.steric.steric2gmsl('SIO', ["total", "halosteric"], ...
                ["native", "full-depth"]), 'ULMO:steric2gmsl:UnsupportedField');
        end

        function explicitDepthCountsMustMatch(testCase)
            % Only an omitted depth supplies a default for every component.
            mismatched = 'ULMO:steric2gmsl:PairCountMismatch';
            testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14', ["total", "halosteric"], "full-depth"), mismatched);
            testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14', "total", ["full-depth", "deep"]), mismatched);
        end

        function directLayersRetainZeroContributions(testCase)
            shallow = ulmo.steric.steric2gmsl('EN4c14', "halosteric", "shallow");
            deep = ulmo.steric.steric2gmsl('EN4c14', "halosteric", "deep", BeQuiet = true);
            fullDepth = ulmo.steric.steric2gmsl('EN4c14', "halosteric", BeQuiet = true);
            testCase.verifyEqual(shallow, 10/3 + (0:4)', AbsTol = 1e-12);
            testCase.verifyEqual(deep, 7/6 + 0.5 * (0:4)', AbsTol = 1e-12);
            testCase.verifyEqual(fullDepth, shallow + deep);
        end

        function commonSupportAndFiniteNonzeroCounts(testCase)
            % Reference cell (1,1) has only three finite nonzero samples;
            % a zero and an Inf must exclude it for the entire record.
            testCase.data.halostericSl(1, 1, 1) = Inf;
            testCase.data.halostericSl(1, 1, 2) = 0;
            % A different component removes one more cell at date 3 only.
            testCase.data.thermostericSl(2, 3, 3) = NaN;
            testCase.writeNative;
            actual = ulmo.steric.steric2gmsl('EN4c14', "halosteric", "shallow", SaveData = false, BeQuiet = true);
            expected = 4 + (0:4)'; % Remaining weights sum to 3.5.
            expected(3) = (5 + 7 + 0.5 * (4 + 6)) / 3;
            testCase.verifyEqual(actual, expected, AbsTol = 1e-12);
        end

        function noObservedSupportReturnsNaN(testCase)
            testCase.data.thermostericSl(:, :, 2) = NaN;
            testCase.writeNative;
            actual = ulmo.steric.steric2gmsl('EN4c14', "total", BeQuiet = true);
            testCase.verifyTrue(isnan(actual(2)));
            testCase.verifyTrue(all(isfinite(actual([1, 3:5]))));
        end

        function completeCacheDoesNotReadGrids(testCase)
            types = {'halosteric'; 'total'};
            expected = ulmo.steric.steric2gmsl('EN4c14', types, ["full-depth", "full-depth"], BeQuiet = true);
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            writelines(["function out = matfile(varargin)"; ...
                            "error('test:GridRead', 'A complete cache must bypass grid reads.');"; "end"], ...
                fullfile(folder.Folder, 'matfile.m'));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
            [actual, dates] = ulmo.steric.steric2gmsl('EN4c14', types, BeQuiet = true);
            testCase.verifyEqual(actual, expected);
            testCase.verifyEqual(dates, testCase.data.dates);
            testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14', "total", ForceNew = true, BeQuiet = true), 'test:GridRead');
        end

        function incompleteAndMalformedCachesRebuildTogether(testCase)
            halostericGmsl = 999 * ones(5, 1);
            save(testCase.nativePath, 'halostericGmsl', '-append');
            actual = ulmo.steric.steric2gmsl('EN4c14', "halosteric", BeQuiet = true);
            testCase.verifyEqual(actual, 4.5 + 1.5 * (0:4)', AbsTol = 1e-12);
            stericGmsl = zeros(1, 5);
            halostericGmsl = 999 * ones(5, 1);
            save(testCase.nativePath, 'stericGmsl', 'halostericGmsl', '-append');
            rebuilt = ulmo.steric.steric2gmsl('EN4c14', "halosteric", BeQuiet = true);
            testCase.verifyEqual(rebuilt, actual);
            stored = load(testCase.nativePath, 'stericGmsl');
            testCase.verifySize(stored.stericGmsl, [5, 1]);
        end

        function saveFalsePreservesBytesAndForceNewRefreshes(testCase)
            before = testCase.fileBytes;
            expected = ulmo.steric.steric2gmsl('EN4c14', "total", SaveData = false, BeQuiet = true);
            testCase.verifyEqual(testCase.fileBytes, before);
            ulmo.steric.steric2gmsl('EN4c14', "total", BeQuiet = true);
            % No automatic source invalidation: a changed grid keeps the cache
            % until an explicit ForceNew call; all refreshed means stay coherent.
            source = matfile(testCase.nativePath, 'Writable', true);
            source.stericSl = testCase.data.stericSl + 3;
            source.shallowStericSl = testCase.data.shallowStericSl + 3;
            before = testCase.fileBytes;
            cached = ulmo.steric.steric2gmsl('EN4c14', "total", BeQuiet = true);
            testCase.verifyEqual(cached, expected);
            fresh = ulmo.steric.steric2gmsl('EN4c14', "total", ForceNew = true, SaveData = false, BeQuiet = true);
            testCase.verifyEqual(fresh, expected + 3, AbsTol = 1e-12);
            testCase.verifyEqual(testCase.fileBytes, before);
            ulmo.steric.steric2gmsl('EN4c14', "total", ForceNew = true, BeQuiet = true);
            saved = ulmo.steric.steric2gmsl('EN4c14', "total", BeQuiet = true);
            testCase.verifyEqual(saved, fresh);
        end

        function formatsChangeOnlyReturnedVectors(testCase)
            [actual, dates] = ulmo.steric.steric2gmsl('EN4c14', "halosteric", Unit = "mm", TimeFormat = "datenum", BeQuiet = true);
            testCase.verifySize(actual, [5, 1]);
            testCase.verifyEqual(actual, 1000 * (4.5 + 1.5 * (0:4)'), AbsTol = 1e-9);
            testCase.verifyEqual(dates, datenum(testCase.data.dates)); %#ok<DATNM>
            [charValues, charDates] = ulmo.steric.steric2gmsl('EN4c14', "halosteric", Unit = 'mm', TimeFormat = 'datenum', BeQuiet = true);
            testCase.verifyEqual(charValues, actual);
            testCase.verifyEqual(charDates, dates);
            [metres, nativeDates] = ulmo.steric.steric2gmsl('EN4c14', "halosteric", Unit = 'm', TimeFormat = 'datetime', BeQuiet = true);
            testCase.verifyEqual(metres, actual / 1000, AbsTol = 1e-12);
            testCase.verifyEqual(nativeDates, testCase.data.dates);
            stored = load(testCase.nativePath, 'halostericGmsl', 'dates');
            testCase.verifyEqual(stored.halostericGmsl, actual / 1000, AbsTol = 1e-12);
            testCase.verifyClass(stored.dates, 'datetime');
        end

        function thermalOnlyProductAndUnavailableDepth(testCase)
            data = testCase.data;
            testCase.data = struct('lon', data.lon, 'lat', data.lat, 'dates', data.dates, ...
                'thermostericSl', data.thermostericSl, 'deepThermostericSl', []);
            testCase.writeNative;
            before = testCase.fileBytes;
            testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14', ["thermosteric", "thermosteric"], ["full-depth", "deep"]), ...
            'ULMO:steric2gmsl:UnsupportedField');
            testCase.verifyEqual(testCase.fileBytes, before);
            actual = ulmo.steric.steric2gmsl('EN4c14', "thermosteric", BeQuiet = true);
            testCase.verifyEqual(actual, 11 + 3 * (0:4)', AbsTol = 1e-12);
            testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14', "thermosteric", "deep"), 'ULMO:steric2gmsl:UnsupportedField');
            testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14', "halosteric"), 'ULMO:steric2gmsl:UnsupportedField');
            stored = who('-file', testCase.nativePath);
            testCase.verifyEqual(nnz(endsWith(stored, 'Gmsl')), 1);
        end

        function partialSplitFailsBeforeWriting(testCase)
            testCase.data = rmfield(testCase.data, 'deepHalostericSl');
            testCase.writeNative;
            before = testCase.fileBytes;
            testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14', "total"), 'ULMO:steric2gmsl:InvalidSchema');
            testCase.verifyEqual(testCase.fileBytes, before);
        end

        function inconsistentDepthFailsBeforeWriting(testCase)
            testCase.data.stericSl = testCase.data.stericSl + 1;
            testCase.writeNative;
            before = testCase.fileBytes;
            testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14', "total"), 'ULMO:steric2gmsl:DepthMismatch');
            testCase.verifyEqual(testCase.fileBytes, before);
        end

        function cyclicEndpointAndTransposedGrids(testCase)
            expected = ulmo.steric.steric2gmsl('EN4c14', "total", SaveData = false, BeQuiet = true);
            testCase.data.lon = [0, 120, 240, 360];
            names = fieldnames(testCase.data);

            for iName = 1:numel(names)

                if endsWith(names{iName}, 'Sl')
                    field = testCase.data.(names{iName});
                    field(:, 4, :) = field(:, 1, :);
                    testCase.data.(names{iName}) = permute(field, [2, 1, 3]);
                end

            end

            testCase.writeNative;
            actual = ulmo.steric.steric2gmsl('EN4c14', "total", SaveData = false, BeQuiet = true);
            testCase.verifyEqual(actual, expected);
        end

        function invalidGeometryAndDimensions(testCase)
            testCase.data.lon = [0, 110, 240];
            testCase.writeNative;
            testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14', "total"), 'ULMO:preparegridcoordinates:InvalidGrid');
            testCase.data.lon = [0, NaN, 240];
            testCase.writeNative;
            testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14', "total"), 'ULMO:preparegridcoordinates:InvalidGrid');
            testCase.data.lon = [0, 120, 240];
            testCase.data.stericSl = testCase.data.stericSl(:, :, 1:4);
            testCase.writeNative;
            testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14', "total"), 'ULMO:steric2gmsl:InvalidSchema');
        end

        function fractionalSingleLongitudeCoordinates(testCase)
            % Rounding at the positive end of the grid also affects reversed grids.
            dates = testCase.data.dates;

            for lonOrigin = [-180, 0, 20]
                lon = single(lonOrigin + (0:4319) / 12);

                for descending = [false, true]

                    if descending
                        lon = flip(lon);
                    end

                    testCase.data = struct('lon', lon, 'lat', [-1; 1], 'dates', dates, ...
                        'thermostericSl', ones(2, numel(lon), numel(dates), 'single'));
                    testCase.writeNative;
                    actual = ulmo.steric.steric2gmsl('EN4c14', "thermosteric", SaveData = false, BeQuiet = true);
                    testCase.verifyEqual(actual, ones(numel(dates), 1), AbsTol = 1e-12);
                end

            end

        end

        function missingLongitudeMeridianFailsBeforeSaving(testCase)
            % A missing meridian can lie at the wraparound or inside the grid.
            for missingIndex = [2160, 4320]
                lon = (0:4319) / 12;
                lon(missingIndex) = [];
                testCase.data = struct('lon', lon, 'lat', [-1; 1], ...
                    'dates', datetime(2020, 1, 1), 'stericSl', ones(2, numel(lon)));
                testCase.writeNative;
                before = testCase.fileBytes;
                testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14', "total"), ...
                'ULMO:preparegridcoordinates:InvalidGrid');
                testCase.verifyEqual(testCase.fileBytes, before);
            end

        end

        function nonuniformLatitudeMidpointAreas(testCase)
            % Explicit boundaries cover polar clipping and limited coverage;
            % neither irregular spacing nor descending order needs regridding.
            lats = {[-80; -20; 30; 85], [-40; -10; 10; 35]};
            bdrys = {[-90; -50; 5; 57.5; 90], [-55; -25; 0; 22.5; 47.5]};
            rowVals = [1; 4; 9; 16];
            dates = testCase.data.dates;

            for iGrid = 1:numel(lats)
                area = diff(sind(bdrys{iGrid}));
                expected = sum(area .* rowVals) / sum(area) + (0:4)';
                field = repmat(rowVals, 1, 3, 5) + reshape(0:4, 1, 1, []);

                for descending = [false, true]
                    latitude = lats{iGrid};
                    grid = field;

                    if descending
                        latitude = flip(latitude);
                        grid = flip(grid, 1);
                    end

                    testCase.data = struct('lon', [0, 120, 240], 'lat', latitude, ...
                        'dates', dates, 'stericSl', grid, ...
                        'shallowStericSl', 0.25 * grid, 'deepStericSl', 0.75 * grid);
                    testCase.writeNative;
                    fullDepth = ulmo.steric.steric2gmsl('EN4c14', "total", BeQuiet = true);
                    shallow = ulmo.steric.steric2gmsl('EN4c14', "total", "shallow", BeQuiet = true);
                    deep = ulmo.steric.steric2gmsl('EN4c14', "total", "deep", BeQuiet = true);
                    testCase.verifyEqual(fullDepth, expected, AbsTol = 1e-12);
                    testCase.verifyEqual(shallow, 0.25 * expected, AbsTol = 1e-12);
                    testCase.verifyEqual(deep, 0.75 * expected, AbsTol = 1e-12);
                    testCase.verifyEqual(fullDepth, shallow + deep);
                end

            end

        end

        function nearlyUniformLatitudeRetainsCosineWeights(testCase)
            % Coordinate rounding below the spacing tolerance retains the
            % existing uniform-grid convention, including at the outer rows.
            lats = [-60; 0; 60 + 1e-5];
            rowVals = [1; 5; 13];
            testCase.data = struct('lon', [0, 90, 180, 270], 'lat', lats, ...
                'dates', testCase.data.dates, 'stericSl', repmat(rowVals, 1, 4, 5));
            testCase.writeNative;
            actual = ulmo.steric.steric2gmsl('EN4c14', "total", SaveData = false, BeQuiet = true);
            expected = sum(cosd(lats) .* rowVals) / sum(cosd(lats));
            testCase.verifyEqual(actual, repmat(expected, 5, 1), AbsTol = 1e-12);
        end

        function latitudeMustBeStrictlyMonotone(testCase)
            testCase.data = struct('lon', [0, 90, 180, 270], 'lat', [0; 60; 30], ...
                'dates', testCase.data.dates, 'stericSl', ones(3, 4, 5));
            testCase.writeNative;
            testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14', "total"), 'ULMO:preparegridcoordinates:InvalidGrid');
            testCase.data.lat = [0; 30; 30];
            testCase.writeNative;
            testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14', "total"), 'ULMO:preparegridcoordinates:InvalidGrid');
        end

        function numericAndInvalidDates(testCase)
            expected = testCase.data.dates;
            testCase.data.dates = datenum(expected); %#ok<DATNM>
            testCase.writeNative;
            [~, dates] = ulmo.steric.steric2gmsl('EN4c14', "total", SaveData = false, BeQuiet = true);
            testCase.verifyEqual(dates, expected);
            testCase.data.dates(2) = testCase.data.dates(1);
            testCase.writeNative;
            testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14', "total"), 'ULMO:steric2gmsl:InvalidDates');
        end

        function singleSampleSinglePrecisionAndZeroDeep(testCase)
            % Native single-precision storage permits rounding in depth closure;
            % a singleton time axis and an entirely zero layer remain supported.
            names = fieldnames(testCase.data);

            for iName = 1:numel(names)

                if endsWith(names{iName}, 'Sl')
                    testCase.data.(names{iName}) = single(testCase.data.(names{iName})(:, :, 1) / 7);
                end

            end

            testCase.data.dates = testCase.data.dates(1);
            testCase.data.deepHalostericSl(:) = 0;
            testCase.data.halostericSl = testCase.data.shallowHalostericSl;
            testCase.writeNative;
            actual = ulmo.steric.steric2gmsl('EN4c14', "halosteric", "deep", BeQuiet = true);
            testCase.verifyEqual(actual, 0);
            total = ulmo.steric.steric2gmsl('EN4c14', "total", BeQuiet = true);
            testCase.verifyEqual(total, (11 * 10/3 + 2) / 7, AbsTol = 1e-6);
        end

        function explicitComponentAndMissingFile(testCase)
            testCase.verifyError(@() ulmo.steric.steric2gmsl('EN4c14'), 'MATLAB:minrhs');
            testCase.verifyError(@() ulmo.steric.steric2gmsl('NOAA', "total"), 'ULMO:steric2gmsl:FileNotFound');
        end

    end

    methods (Access = private)

        function writeNative(testCase)
            data = testCase.data;
            save(testCase.nativePath, '-struct', 'data', '-v7.3');
        end

        function bytes = fileBytes(testCase)
            fid = fopen(testCase.nativePath, 'rb');
            cleanup = onCleanup(@() fclose(fid));
            bytes = fread(fid, Inf, '*uint8');
        end

    end

end

%% GLDAS2LONLATTTEST - Checks public GLDAS grids and processed netCDF files.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/22, En-Chi Lee (williameclee@gmail.com)

classdef gldas2lonlattTest < matlab.unittest.TestCase

    properties (Constant)
        Lon = [-135; -45; 45; 135]
        Lat = [-45, 0, 45]
        Dates = datetime(2004, [1; 2; 3], [16; 15; 16], 12, 0, 0)
    end

    properties
        Source
        Cache
        Reference
        Months
        Total
    end

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root, IncludingSubfolders = true));
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            folder = fixture.Folder;
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', folder));
            source = fullfile(folder, 'source');
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('GLDASDATA', source));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('ORIGINALGRACEDATA', folder));
            testCase.Source = fullfile(source, 'NOAH21');
            testCase.Cache = fullfile(folder, 'GLDAS');
            testCase.Reference = fullfile(folder, 'RL06', 'CSR');
            mkdir(testCase.Source);

            testCase.Months = fullfile(testCase.Source, "GLDAS_NOAH10_M.A20040" + (1:3) + ".021.nc4");
            writeMonth(testCase.Months(1), testCase.Lon, testCase.Lat);
            for iMonth = 1:3
                file = testCase.Months(iMonth);
                if iMonth > 1
                    copyfile(testCase.Months(1), file);
                end
                bounds = datetime(2004, [iMonth; iMonth + 1], 1);
                offsets = days(bounds - datetime(2000, 1, 1));
                ncwrite(file, 'time', offsets(1));
                ncwrite(file, 'time_bnds', offsets);
                ncwrite(file, 'CanopInt_inst', (16 + 30 * (iMonth - 1)) * ones(4, 3));
            end
            ncwrite(testCase.Months(2), 'SWE_inst', -9999, [4, 3, 1]);
            testCase.Total = 63 + (1:4).' + [10, 20, 30] + reshape([0, 30, 60], 1, 1, []);
            testCase.Total(4, 3, 2) = NaN;
        end

    end

    methods (Test)

        function readsNativeComponentsAndLayouts(testCase)
            [grid, sigma, dates, lon, lat] = ulmo.hydrology.gldas2lonlatt( ...
                TimeStep = [], SaveData = false);
            testCase.verifyEqual(grid, permute(testCase.Total, [2, 1, 3]));
            testCase.verifyEqual(sigma, []);
            testCase.verifyEqual(dates, testCase.Dates);
            testCase.verifyEqual(lon, testCase.Lon.');
            testCase.verifyEqual(lat, testCase.Lat.');

            args = {ulmo.hydrology.GLDASProduct.NOAH21, [], 'TimeStep', 'midmonth', ...
                'OutputFormat', 'ndgrid', 'SaveData', false};
            [soil, ~, ~, x, y] = ulmo.hydrology.gldas2lonlatt(args{:}, Component = "soil");
            canopy = ulmo.hydrology.gldas2lonlatt(args{:}, Component = "canopy");
            snow = ulmo.hydrology.gldas2lonlatt(args{:}, Component = "snow");
            testCase.verifyEqual(x, testCase.Lon);
            testCase.verifyEqual(y, testCase.Lat);
            testCase.verifyEqual(soil, repmat(15 + (1:4).' + [10, 20, 30], 1, 1, 3));
            testCase.verifyEqual(canopy, repmat(reshape([16, 46, 76], 1, 1, []), 4, 3));
            testCase.verifyEqual(soil + canopy + snow, testCase.Total);
            testCase.verifyFalse(isfolder(testCase.Cache));
        end

        function cachesInCurrentFolderWhenIFilesIsUnset(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(getenv('IFILES')));
            setenv('IFILES', '');
            args = {'NOAH21', [], 'TimeStep', [], 'OutputFormat', 'ndgrid', 'BeQuiet', true};
            grid = ulmo.hydrology.gldas2lonlatt(args{:}, SaveData = false);
            testCase.verifyEqual(grid, testCase.Total);
            testCase.verifyFalse(isfolder(testCase.Cache));

            ulmo.hydrology.gldas2lonlatt(args{:});
            testCase.verifyEqual(fileparts(testCase.cacheFile()), fullfile(testCase.Cache, 'NOAH21'));
            movefile(testCase.Source, [testCase.Source, '-offline']);
            cached = ulmo.hydrology.gldas2lonlatt(args{:}, SaveData = false);
            testCase.verifyEqual(cached, grid);
        end

        function readsRelativeMonthlyFilesWhenBothRootsAreUnset(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(getenv('IFILES')));
            setenv('GLDASDATA', '');
            setenv('IFILES', '');
            folder = fullfile('GLDAS', 'GLDAS2.1');
            mkdir(folder);
            movefile(testCase.Source, fullfile(folder, 'NOAH21'));
            [grid, sigma, dates] = ulmo.hydrology.gldas2lonlatt(TimeStep = [], ...
                OutputFormat = MeshFormat.ndgrid, SaveData = false);
            testCase.verifyEqual(grid, testCase.Total);
            testCase.verifyEqual(sigma, []);
            testCase.verifyEqual(dates, testCase.Dates);
            testCase.verifyFalse(isfolder(fullfile('GLDAS', 'NOAH21')));
        end

        function returnsEmptyOutputOutsideRecord(testCase)
            limits = datetime(2005, 1, [1, 2]);
            [grid, ~, dates, lon, lat, bounds] = ulmo.hydrology.gldas2lonlatt("NOAH21", limits, ...
                TimeStep = [], SaveData = false);
            testCase.verifySize(bounds, [0, 2]);
            testCase.verifySize(grid, [3, 4, 0]);
            testCase.verifySize(dates, [0, 1]);
            testCase.verifyEqual(lon, testCase.Lon.');
            testCase.verifyEqual(lat, testCase.Lat.');

            % The cached selection has no grid slices to read.
            ulmo.hydrology.gldas2lonlatt(TimeStep = [], BeQuiet = true);
            [cached, ~, cachedDates, ~, ~, cachedBounds] = ulmo.hydrology.gldas2lonlatt("NOAH21", limits, ...
                TimeStep = [], BeQuiet = true);
            testCase.verifyEqual(cachedBounds, bounds);
            testCase.verifyEqual(cached, grid);
            testCase.verifyEqual(cachedDates, dates);
        end

        function rejectsReversedLimits(testCase)
            testCase.verifyError(@() ulmo.hydrology.gldas2lonlatt("NOAH21", ...
                testCase.Dates([2, 1])), 'ULMO:notValidTimeRange');
        end

        function cachesFullGraceMeansBeforeTruncation(testCase)
            % The second window includes 16 days of January and 15 days of February.
            windows = [datetime(2004, 1, 1), datetime(2004, 1, 16); ...
                datetime(2004, 1, 16), datetime(2004, 2, 16)];
            testCase.writeGraceFiles(windows);
            dates = mean(windows, 2);
            meanGrid = (16 * testCase.Total(:, :, 1) + 15 * testCase.Total(:, :, 2)) / 31;
            [one, ~, midpoint] = ulmo.hydrology.gldas2lonlatt("NOAH21", dates([2, 2]), BeQuiet = true);
            testCase.verifyEqual(midpoint, dates(2));
            testCase.verifyEqual(one, meanGrid.', AbsTol = 1e-12);

            file = testCase.cacheFile();
            info = ncinfo(file, 'gldas_load');
            testCase.verifyEqual({info.Dimensions.Name}, {'lat', 'lon', 'time'});
            testCase.verifyEqual(info.Datatype, 'double');
            testCase.verifyEqual(ncreadatt(file, '/', 'product'), 'NOAH21');
            testCase.verifyNotEmpty(ncreadatt(file, '/', 'date_created'));
            testCase.verifyEqual(ncreadatt(file, '/', 'component'), 'total');
            testCase.verifyEqual(ncreadatt(file, 'gldas_load', 'long_name'), ...
                'water mass per unit area over land from GLDAS');
            testCase.verifyEqual(ncreadatt(file, 'gldas_load', 'source_variables'), ...
                ['SoilMoi0_10cm_inst SoilMoi10_40cm_inst SoilMoi40_100cm_inst ', ...
                'SoilMoi100_200cm_inst CanopInt_inst SWE_inst']);
            testCase.verifyTrue(contains(ncreadatt(file, 'gldas_load', 'comment'), ...
                'excludes groundwater and surface water storage'));
            testCase.verifyEqual(ncreadatt(file, 'gldas_load', 'units'), 'kg m-2');
            testCase.verifyEqual(ncreadatt(file, 'gldas_load', 'cell_methods'), 'time: mean');
            testCase.verifyEqual(ncreadatt(file, 'time', 'bounds'), 'time_bounds');
            testCase.verifyEqual(ncreadatt(file, 'time', 'calendar'), 'proleptic_gregorian');
            testCase.verifyEqual(ncreadatt(file, 'time', 'units'), 'seconds since 2000-01-01 00:00:00');
            origin = datetime(2000, 1, 1);
            testCase.verifyEqual(ncread(file, 'time'), seconds(dates - origin));
            testCase.verifyEqual(ncread(file, 'time_bounds'), seconds(windows - origin).');
            testCase.verifyEqual(ncread(file, 'lon'), testCase.Lon);
            testCase.verifyEqual(ncread(file, 'lat'), testCase.Lat.');
            expected = cat(3, testCase.Total(:, :, 1), meanGrid);
            testCase.verifyEqual(ncread(file, 'gldas_load'), permute(expected, [2, 1, 3]), AbsTol = 1e-12);

            % Neither the monthly files nor the reference schedule is available.
            movefile(testCase.Source, [testCase.Source, '-offline']);
            movefile(testCase.Reference, [testCase.Reference, '-offline']);
            [allGrids, ~, allDates] = ulmo.hydrology.gldas2lonlatt(TimeStep = "grace", ...
                Interpolation = "mean", OutputFormat = "ndgrid", SaveData = false, BeQuiet = true);
            testCase.verifyEqual(allGrids, expected, AbsTol = 1e-12);
            testCase.verifyEqual(allDates, dates);
        end

        function reusesNativeCacheAcrossRangesAndLayouts(testCase)
            limits = datenum(testCase.Dates(2:3)); %#ok<DATNM>
            [subset, ~, subsetDates, ~, ~, subsetBounds] = ulmo.hydrology.gldas2lonlatt("NOAH21", limits, ...
                TimeStep = [], BeQuiet = true);
            testCase.verifyEqual(subsetDates, testCase.Dates(2:3));
            testCase.verifyEqual(subset, permute(testCase.Total(:, :, 2:3), [2, 1, 3]));
            bounds = [datetime(2004, 1:3, 1); datetime(2004, 2:4, 1)];
            testCase.verifyEqual(subsetBounds, bounds(:, 2:3).');
            testCase.verifyEqual(ncread(testCase.cacheFile(), 'time_bounds'), ...
                seconds(bounds - datetime(2000, 1, 1)));
            movefile(testCase.Source, [testCase.Source, '-offline']);
            [fullGrid, ~, dates] = ulmo.hydrology.gldas2lonlatt(TimeStep = "MIDMONTH", ...
                OutputFormat = "ndgrid", BeQuiet = true);
            [~, ~, ~, ~, ~, cachedBounds] = ulmo.hydrology.gldas2lonlatt("NOAH21", limits, ...
                TimeStep = "midmonth", BeQuiet = true);
            testCase.verifyEqual(cachedBounds, subsetBounds);
            testCase.verifyEqual(fullGrid, testCase.Total);
            testCase.verifyEqual(dates, testCase.Dates);
        end

        function separatesComponentsAndFixedStepMethods(testCase)
            args = {'NOAH21', [], 'TimeStep', 31, 'OutputFormat', 'ndgrid', 'BeQuiet', true};
            [linear, ~, ~, ~, ~, bounds] = ulmo.hydrology.gldas2lonlatt(args{:});
            testCase.verifySize(bounds, [0, 2]);
            % Linearly interpolated samples do not represent averaging windows.
            file = testCase.cacheFile();
            info = ncinfo(file);
            testCase.verifyFalse(ismember('time_bounds', {info.Variables.Name}));
            timeInfo = ncinfo(file, 'time');
            loadInfo = ncinfo(file, 'gldas_load');
            testCase.verifyFalse(ismember('bounds', {timeInfo.Attributes.Name}));
            testCase.verifyFalse(ismember('cell_methods', {loadInfo.Attributes.Name}));
            averaged = ulmo.hydrology.gldas2lonlatt(args{:}, Interpolation = "mean");
            canopy = ulmo.hydrology.gldas2lonlatt(args{:}, Component = "canopy");
            testCase.verifyEqual(linear(1, 1, 2), 74 + 31, AbsTol = 1e-12);
            testCase.verifyEqual(averaged(1, 1, 2), (13.5 * 104 + 17.5 * 134) / 31, AbsTol = 1e-12);
            testCase.verifyEqual(canopy(1, 1, 2), 47, AbsTol = 1e-12);
            testCase.verifyNumElements(dir(fullfile(testCase.Cache, '**', '*.nc')), 3);

            movefile(testCase.Source, [testCase.Source, '-offline']);
            reread = ulmo.hydrology.gldas2lonlatt(TimeStep = hours(744), ...
                OutputFormat = "ndgrid", SaveData = false, BeQuiet = true);
            testCase.verifyEqual(reread, linear);

            for method = ["linear", "mean"]
                if method == "linear"
                    expectedTime = testCase.Dates(1) + days(31);
                    expectedGrid = linear(:, :, 2);
                else
                    expectedTime = testCase.Dates(1) + days(46.5);
                    expectedGrid = averaged(:, :, 2);
                end
                limits = [expectedTime, expectedTime];
                [subset, ~, dates] = ulmo.hydrology.gldas2lonlatt("NOAH21", limits, ...
                    TimeStep = 31, Interpolation = method, OutputFormat = "ndgrid", BeQuiet = true);
                testCase.verifyEqual(dates, expectedTime);
                testCase.verifyEqual(subset, expectedGrid);
            end
        end

        function rejectsNaNSpacing(testCase)
            testCase.verifyError(@() ulmo.hydrology.gldas2lonlatt(MeshSize = NaN), ...
                'MATLAB:validators:mustBeFinite');
            testCase.verifyError(@() ulmo.hydrology.gldas2lonlatt(MeshSize = [NaN, 0]), ...
                'MATLAB:validators:mustBeFinite');
        end

        function usesOneDegreeWithLongitudeCentreOnly(testCase)
            [~, ~, ~, lon, lat] = ulmo.hydrology.gldas2lonlatt(TimeStep = [], ...
                LonOrigin = 0, OutputFormat = "ndgrid", SaveData = false);
            testCase.verifyEqual(lon, (-180:180).');
            testCase.verifyEqual(lat, -90:90);
        end

        function sharesOnlyEquivalentSpatialSettings(testCase)
            args = {'NOAH21', [], 'TimeStep', [], 'OutputFormat', 'ndgrid', 'BeQuiet', true};
            native = ulmo.hydrology.gldas2lonlatt(args{:});
            [grid, ~, ~, lon, lat] = ulmo.hydrology.gldas2lonlatt(args{:}, MeshSize = 1);
            testCase.verifyEqual(native, testCase.Total);
            testCase.verifyEqual(lon, (0:360).');
            testCase.verifyEqual(lat, -90:90);
            testCase.verifyEqual(grid(1, :, :), grid(end, :, :));
            testCase.verifyEqual(grid(1, lat == 0, 1), 85.5);
            testCase.verifyTrue(all(isnan(grid(:, abs(lat) > 45, :)), 'all'));
            testCase.verifyNumElements(dir(fullfile(testCase.Cache, '**', '*.nc')), 2);
            testCase.verifyTrue(isfile(fullfile(testCase.Cache, 'NOAH21', 'NOAH21-total-H1O180.nc')));

            movefile(testCase.Source, [testCase.Source, '-offline']);
            testCase.verifyEqual(ulmo.hydrology.gldas2lonlatt(args{:}, LonOrigin = 180), grid);
            testCase.verifyEqual(ulmo.hydrology.gldas2lonlatt(args{:}, MeshSize = [1, 180]), grid);
            testCase.verifyError(@() ulmo.hydrology.gldas2lonlatt(args{:}, LonOrigin = 0), ...
                'ULMO:locateGldasInputPaths:MissingData');
        end

        function encodesFractionalSpacingAndNegativeLongitude(testCase)
            args = {'TimeStep', [], 'BeQuiet', true};
            grid = ulmo.hydrology.gldas2lonlatt(args{:}, MeshSize = 2.5, LonOrigin = -30.25);
            expected = fullfile(testCase.Cache, 'NOAH21', 'NOAH21-total-H2p5On30p25.nc');
            testCase.verifyEqual(testCase.cacheFile(), expected);

            movefile(testCase.Source, [testCase.Source, '-offline']);
            cached = ulmo.hydrology.gldas2lonlatt(args{:}, MeshSize = [2.5, -30.25], SaveData = false);
            testCase.verifyEqual(cached, grid);
        end

        function requiresBoundsOnlyForRequestedMeanBounds(testCase)
            args = {'NOAH21', [], 'TimeStep', [], 'OutputFormat', 'ndgrid', 'BeQuiet', true};
            ulmo.hydrology.gldas2lonlatt(args{:});
            file = testCase.cacheFile();
            % Simulate an otherwise complete cache without epoch bounds.
            delete(file);
            ulmo.nc.writeTimeCoordinate(file, testCase.Dates);
            ulmo.nc.writeCoordinate(file, 'lon', testCase.Lon);
            ulmo.nc.writeCoordinate(file, 'lat', testCase.Lat);
            cached = zeros(size(testCase.Total));
            ulmo.nc.writeVariable(file, 'gldas_load', permute(cached, [2, 1, 3]), ...
                Dimensions = {'lat', 'lon', 'time'});
            testCase.verifyEqual(ulmo.hydrology.gldas2lonlatt(args{:}), cached);
            [grid, ~, ~, ~, ~, bounds] = ulmo.hydrology.gldas2lonlatt(args{:}, SaveData = false);
            testCase.verifyEqual(grid, testCase.Total);
            testCase.verifyEqual(bounds, datetime(2004, [(1:3)' (2:4)'], 1));
            testCase.verifyFalse(ulmo.nc.hasVariables(file, "time_bounds"));
            [~, ~, ~, ~, ~, saved] = ulmo.hydrology.gldas2lonlatt(args{:});
            testCase.verifyEqual(saved, bounds);
            testCase.verifyTrue(ulmo.nc.hasVariables(file, "time_bounds"));
        end

        function rebuildsIncompleteCacheOnlyWhenSaving(testCase)
            args = {'NOAH21', [], 'TimeStep', [], 'OutputFormat', 'ndgrid', 'BeQuiet', true};
            ulmo.hydrology.gldas2lonlatt(args{:});
            file = testCase.cacheFile();
            delete(file);
            nccreate(file, 'gldas_load', 'Format', 'netcdf4');
            ncwrite(file, 'gldas_load', 0);
            testCase.verifyEqual(ulmo.hydrology.gldas2lonlatt(args{:}, SaveData = false), testCase.Total);
            testCase.verifyEqual(ncread(file, 'gldas_load'), 0);
            testCase.verifyEqual(ulmo.hydrology.gldas2lonlatt(args{:}), testCase.Total);
            testCase.verifyEqual(testCase.cacheFile(), file);
            testCase.verifyEqual(ncread(file, 'gldas_load'), permute(testCase.Total, [2, 1, 3]));
            testCase.verifyEqual(ncread(file, 'time'), seconds(testCase.Dates - datetime(2000, 1, 1)));
        end

        function ignoresExistingMatCache(testCase)
            % Leave an old cache intact and build the netCDF file from the sources.
            folder = fullfile(testCase.Cache, 'NOAH21');
            mkdir(folder);
            oldFile = fullfile(folder, 'NOAH21-total-native.mat');
            gldas = zeros(size(testCase.Total));
            dates = testCase.Dates;
            lon = testCase.Lon;
            lat = testCase.Lat;
            save(oldFile, 'gldas', 'dates', 'lon', 'lat');
            grid = ulmo.hydrology.gldas2lonlatt(TimeStep = [], OutputFormat = "ndgrid", BeQuiet = true);
            testCase.verifyEqual(grid, testCase.Total);
            testCase.verifyEqual(testCase.cacheFile(), fullfile(folder, 'NOAH21-total.nc'));
            old = load(oldFile);
            testCase.verifyEqual(old.gldas, gldas);
        end

        function respectsRefreshAndSaveOptions(testCase)
            args = {'NOAH21', [], 'TimeStep', [], 'OutputFormat', 'ndgrid', 'BeQuiet', true};
            original = ulmo.hydrology.gldas2lonlatt(args{:}, ForceNew = true, SaveData = false);
            testCase.verifyFalse(isfolder(testCase.Cache));
            ulmo.hydrology.gldas2lonlatt(args{:});
            ncwrite(testCase.Months(1), 'SWE_inst', 33, [1, 1, 1]);
            changed = original;
            changed(1, 1, 1) = changed(1, 1, 1) + 1;
            testCase.verifyEqual(ulmo.hydrology.gldas2lonlatt(args{:}, SaveData = false), original);
            fresh = ulmo.hydrology.gldas2lonlatt(args{:}, ForceNew = true, SaveData = false);
            testCase.verifyEqual(fresh, changed);
            testCase.verifyEqual(ulmo.hydrology.gldas2lonlatt(args{:}), original);
            testCase.verifyEqual(ulmo.hydrology.gldas2lonlatt(args{:}, ForceNew = true), changed);
            testCase.verifyEqual(ulmo.hydrology.gldas2lonlatt(args{:}, SaveData = false), changed);
        end

        function cachesIncompleteFixedWindowOutsideLimits(testCase)
            % Select the first epoch. The second extends beyond March.
            centres = testCase.Dates(1) + days([22.5; 67.5]);
            bounds = testCase.Dates(1) + days([0 45; 45 90]);
            [grid, ~, date] = ulmo.hydrology.gldas2lonlatt("NOAH21", centres([1 1]), ...
                TimeStep = 45, Interpolation = "mean", BeQuiet = true);
            testCase.verifyEqual(date, centres(1));
            expected = (15.5 * 74 + 29 * 104 + 0.5 * 134) / 45;
            testCase.verifyEqual(grid(1, 1), expected, AbsTol = 1e-12);
            testCase.verifyEqual(ncread(testCase.cacheFile(), 'time_bounds'), ...
                seconds(bounds - datetime(2000, 1, 1)));

            % Load the full record without the monthly files.
            movefile(testCase.Source, [testCase.Source, '-offline']);
            [cached, ~, dates] = ulmo.hydrology.gldas2lonlatt(TimeStep = 45, ...
                Interpolation = "mean", SaveData = false, BeQuiet = true);
            testCase.verifyEqual(dates, centres);
            testCase.verifyEqual(cached(:, :, 1), grid);
            testCase.verifyEqual(cached(:, :, 2), nan(size(grid)));
        end

        function refreshesCachedGraceWindowWhenCoverageChanges(testCase)
            testCase.writeGraceFiles([datetime(2004, 1, 1), datetime(2004, 2, 1); ...
                datetime(2004, 3, 1), datetime(2004, 4, 1)]);
            original = ulmo.hydrology.gldas2lonlatt();
            february = fullfile(getenv('IFILES'), 'feb.nc4');
            movefile(testCase.Months(2), february);
            [grid, ~, dates] = ulmo.hydrology.gldas2lonlatt(ForceNew = true, BeQuiet = true);
            testCase.verifyEqual(dates, testCase.Dates);
            testCase.verifyTrue(all(isnan(grid(:, :, 2)), 'all'));
            testCase.verifyEqual(grid(:, :, [1, 3]), original(:, :, [1, 3]));

            % Restoring February leaves the cached gap until the next refresh.
            movefile(february, testCase.Months(2));
            [cached, ~, cachedDates] = ulmo.hydrology.gldas2lonlatt();
            testCase.verifyEqual(cachedDates, dates);
            testCase.verifyEqual(cached, grid);
            refreshed = ulmo.hydrology.gldas2lonlatt(ForceNew = true, BeQuiet = true);
            testCase.verifyEqual(refreshed, original);
            testCase.verifyEqual(ulmo.hydrology.gldas2lonlatt(BeQuiet = true), original);
        end

        function cachesCoveredWindowsWithMissingCells(testCase)
            % Disjoint monthly masks leave no valid cells in the covered mean.
            for iMonth = 1:2
                snow = -9999 * ones(4, 3);
                snow(iMonth, 1) = 32;
                ncwrite(testCase.Months(iMonth), 'SWE_inst', snow);
            end
            testCase.writeGraceFiles([datetime(2004, 1, 16), datetime(2004, 2, 16)]);
            grid = ulmo.hydrology.gldas2lonlatt(BeQuiet = true);
            testCase.verifyTrue(all(isnan(grid), 'all'));
            testCase.verifyTrue(isfile(testCase.cacheFile()));
        end

    end

    methods (Access = private)

        function file = cacheFile(testCase)
            files = dir(fullfile(testCase.Cache, '**', '*.nc'));
            testCase.assertNumElements(files, 1);
            file = fullfile(files.folder, files.name);
        end

        function writeGraceFiles(testCase, windows)
            mkdir(testCase.Reference);
            for iWindow = 1:size(windows, 1)
                bounds = string(windows(iWindow, :), 'yyyyMMdd.HHmm');
                name = "GSM-2_" + iWindow + "_BA01_0600";
                writelines("GRCOF2 0 0 0 0 0 0 " + join(bounds) + " 0", fullfile(testCase.Reference, name));
            end
        end

    end

end

function writeMonth(file, lon, lat)
nccreate(file, 'lon', Dimensions = {'lon', numel(lon)}, Format = 'netcdf4');
ncwrite(file, 'lon', lon);
nccreate(file, 'lat', Dimensions = {'lat', numel(lat)});
ncwrite(file, 'lat', lat.');
nccreate(file, 'time', Dimensions = {'time', 1});
ncwriteatt(file, 'time', 'units', 'days since 2000-01-01 00:00:00');
ncwriteatt(file, 'time', 'bounds', 'time_bnds');
nccreate(file, 'time_bnds', Dimensions = {'bnds', 2, 'time', 1});

fields = ["SoilMoi0_10cm_inst", "SoilMoi10_40cm_inst", "SoilMoi40_100cm_inst", ...
    "SoilMoi100_200cm_inst", "CanopInt_inst", "SWE_inst"];
for iField = 1:numel(fields)
    nccreate(file, fields(iField), Dimensions = {'lon', numel(lon), 'lat', numel(lat), 'time', 1}, ...
        Datatype = 'single', FillValue = single(-9999));
    values = 2^(iField - 1) * ones(numel(lon), numel(lat));
    if iField == 1
        values = values + (1:4).' + [10, 20, 30];
    end
    ncwrite(file, fields(iField), values);
end
end

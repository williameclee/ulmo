%% SSH2SLEPTTEST - Checks SSH temporal sampling, fits, observation masks and projection caches.
%
% Created by
%   2026/11/08, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

classdef ssh2sleptTest < matlab.unittest.TestCase
    properties
        Folder
        Dates
        Polygon = [0 -11; 32 -11; 32 11; 0 11; 0 -11]
    end

    properties (TestParameter)
        polarBuffer = {0, 1.5}
        nearby = {false, true}
        forceNew = {false, true}
        truncation = struct('defaultCount', "Shannon", 'explicitCount', 4)
        sampling = {{}, {'TimeStep', 'midmonth'}, {'TimeStep', 'GRACE'}, ...
            {'TimeStep', 30}, {'TimeStep', 30, 'Interpolation', 'nearest'}, ...
            {'TimeStep', 30, 'Interpolation', 'mean'}}
    end

    methods (TestMethodSetup)
        function nativeFile(t)
            % Use four calendar months with known coefficients and one empty month.
            tmp = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            t.Folder = fullfile(tmp.Folder, 'SSH');
            mkdir(t.Folder);
            original = getenv('IFILES');
            t.addTeardown(@() setenv('IFILES', original));
            setenv('IFILES', tmp.Folder);
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('ORIGINALGRACEDATA', tmp.Folder));
            fixtures = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fixtures));

            for folder = ["GLMALPHA", "KERNELC", "KERNELCP", "LEGENDRE"]
                mkdir(fullfile(getenv('IFILES'), folder));
            end

            constants = fullfile(getenv('IFILES'), 'EARTHMODELS', 'CONSTANTS');
            mkdir(constants);
            Earth.Radius = 6371000;
            save(fullfile(constants, 'Earth.mat'), 'Earth');
            lon = (0.25:0.5:33.75)';
            lat = (-10.75:0.5:10.75)';
            starts = datetime(2020, (1:4)', 1);
            dates = starts + (starts + calmonths(1) - starts) / 2;
            [x, y] = ndgrid(lon, lat);
            field = sqrt(3) * (2 * cosd(y) .* cosd(x) + 3 * sind(y) + 4 * cosd(y) .* sind(x));
            sshs = field + reshape(1:4, 1, 1, []);
            sshs(:, :, 1) = NaN;
            sshs(2:5, :, 2) = NaN;
            sshs(:, 3:10, 3) = NaN;

            t.Dates = dates;
            % Two samples in February must be averaged before the fit.
            time = datetime(2020, 1, 6) + days([0; 28; 35; 56; 105]);
            samples = sshs(:, :, [1 2 2 3 4]);
            samples(:, :, 2) = samples(:, :, 2) - 1;
            samples(:, :, 3) = samples(:, :, 3) + 1;
            writeSSHGridFixture(fullfile(t.Folder, 'NASASSH.nc'), time, lon, lat, samples);
        end
    end

    methods (Test)
        function usesExpandedCountForTiedModes(t)
            folder = fullfile(getenv('IFILES'), 'GLMALPHA');
            id = "Outline" + hash(t.Polygon, 'sha1');
            writeBasisFixture(folder, id, eye(4), [0.9; 0.5; 0.5; 0.1], 2);
            args = {'NASASSH', t.Polygon, 1, 'TimeStep', 'midmonth'};
            ordinary = ulmo.ssh.ssh2slept(args{:});
            [expanded, ~, basis] = ulmo.ssh.ssh2slept(args{:}, Truncation = "Shannon+ties");
            t.verifyEqual(size(ordinary, 1), 2);
            t.verifyEqual(size(expanded, 1), 3);
            t.verifySize(basis{1}, [4 3]);
            delete(fullfile(t.Folder, 'NASASSH*.nc'));
            t.verifyEqual(ulmo.ssh.ssh2slept(args{:}, Truncation = 3), expanded);
            t.verifyEqual(ulmo.ssh.ssh2slept(args{:}, Truncation = "Shannon+ties"), expanded);
            t.verifyEqual(ulmo.ssh.ssh2slept(args{:}), ordinary);
        end

        function descendingNonuniformCyclicSource(t)
            % The source is lon-by-lat even when both coordinate vectors are in descending order.
            lon = (360:-30:0).'; lat = [50; 15; -10; -40];
            dates = datetime(2020, 1, 16, 12, 0, 0);
            [x, y] = ndgrid(lon, lat); sshs = 2 + x / 100 + y / 80;
            sshs(end, :) = 1e6; % Excluded duplicate of the first longitude.
            % Large uncertainties on one meridian must not alter area weighting.
            sshStd = ones(size(sshs));
            sshStd(2, :) = 100;
            writeSSHGridFixture(fullfile(t.Folder, 'NASASSH.nc'), dates, lon, lat, sshs, sshStd);
            polygon = [10 -60; 130 -60; 130 60; 10 60; 10 -60];
            wlat = abs(diff(sind([67.5; 32.5; 2.5; -25; -55])));
            wghts = repmat(wlat.', numel(lon), 1);
            selected = x >= 10 & x <= 130;
            expected = sum(wghts(selected) .* sshs(selected)) / sum(wghts(selected));
            [c, when] = ulmo.ssh.ssh2slept('NASASSH', polygon, 0, GVN = {1, 1, 1}, Unit = 'm');
            t.verifyEqual(c, expected, AbsTol = 1e-12); t.verifyEqual(when, dates);
        end

        function invalidCoordinatesDoNotDependOnStericValidation(t)
            % Check the public SSH error for unordered or out-of-range latitudes.
            native = fullfile(t.Folder, 'NASASSH.nc');
            lat = ncread(native, 'lat'); lat([2 3]) = lat([3 2]);
            ncwrite(native, 'lat', lat);
            t.verifyError(@() ulmo.ssh.ssh2slept('NASASSH', t.Polygon, 0, GVN = {1, 1, 1}, SaveData = false), ...
                'ULMO:ssh2slept:SourceGrid');
            lat = sort(lat);
            lat(end) = 91;
            ncwrite(native, 'lat', lat);
            t.verifyError(@() ulmo.ssh.ssh2slept('NASASSH', t.Polygon, 0, GVN = {1, 1, 1}, SaveData = false), ...
                'ULMO:ssh2slept:SourceGrid');
        end

        function unsavedComputedBasisCreatesNoCaches(t)
            % Check that a computed basis honours SaveData for each cache.
            root = fileparts(t.Folder);
            before = dir(fullfile(root, '**', '*'));
            ulmo.ssh.ssh2slept('NASASSH', t.Polygon, 0, SaveData = false, Unit = 'm');
            after = dir(fullfile(root, '**', '*'));
            t.verifyEqual({after(~[after.isdir]).name}, {before(~[before.isdir]).name});
        end

        function selectsEpochColumnsAndScalesUnits(t, forceNew)
            % Check a non-square subset on a fresh fit and a source-free cache hit.
            args = {"NASASSH", t.Polygon, 1};
            [full, nativeTime, fullBasis] = ulmo.ssh.ssh2slept(args{:}, Truncation = 4, Unit = "m");
            file = dir(fullfile(t.Folder, 'SlepianExpansions', '*.nc'));
            t.assertNumElements(file, 1);
            path = fullfile(file.folder, file.name);
            originalBytes = readbinary(path);
            if ~forceNew
                delete(fullfile(t.Folder, 'NASASSH*.nc'));
            end

            limits = nativeTime([2 3]);
            opts = {'Truncation', 4, 'ForceNew', forceNew, 'SaveData', false};
            [selected, time, basis] = ulmo.ssh.ssh2slept(args{:}, limits, opts{:});
            t.verifySize(selected, [4 2]);
            t.verifyEqual(selected, full(:, 2:3) * 1000);
            t.verifyEqual(time, limits);
            t.verifyEqual(basis, fullBasis);

            one = ulmo.ssh.ssh2slept(args{:}, nativeTime([3 3]), opts{:}, Unit = "m");
            t.verifyEqual(one, full(:, 3));
            t.verifyError(@() ulmo.ssh.ssh2slept(args{:}, nativeTime(2) + days([1 2]), opts{:}), ...
                'ULMO:selectTimeRange:EmptyTimeSelection');
            t.verifyEqual(readbinary(path), originalBytes);
            t.verifyNumElements(dir(fullfile(t.Folder, 'SlepianExpansions', '*.nc')), 1);
        end

        function rejectsRetiredInterface(t)
            % Reject the legacy option and product before creating any cache.
            args = {"NASASSH", t.Polygon, 1};
            t.verifyError(@() ulmo.ssh.ssh2slept(args{:}, OutputFormat = "traditional"), ...
                'MATLAB:TooManyInputs');
            t.verifyError(@() ulmo.ssh.ssh2slept("NASASSHMonthly", t.Polygon, 1), ...
                'MATLAB:validation:UnableToConvert');
            t.verifyFalse(isfolder(fullfile(t.Folder, 'SlepianExpansions')));
        end

        function monthlyProjectionSharesCache(t, forceNew)
            % Compare an explicit monthly fit with a forced refit or a source-free cache read.
            args = {'NASASSH', t.Polygon, 1};
            expected = cell(1, 3);
            actual = cell(1, 3);
            [expected{:}] = ulmo.ssh.ssh2slept(args{:}, TimeStep = "midmonth", Truncation = 4, Unit = 'm');
            t.verifyTrue(isfile(fullfile(t.Folder, 'NASASSH-Tmidmonth.nc')));
            file = dir(fullfile(t.Folder, 'SlepianExpansions', '*.nc'));
            cache = fullfile(file.folder, file.name);
            original = readbinary(cache);

            if ~forceNew
                delete(fullfile(t.Folder, 'NASASSH*.nc'));
            end

            [actual{:}] = ulmo.ssh.ssh2slept(args{:}, TimeStep = 'midmonth', Truncation = 4, ...
                Unit = 'm', ForceNew = forceNew, SaveData = false);
            t.verifyEqual(actual, expected);
            t.verifyEqual(readbinary(cache), original);
            [selected, dates, basis] = ulmo.ssh.ssh2slept(args{:}, t.Dates([2 4]), ...
                TimeStep = "MIDMONTH", Truncation = 4, Unit = 'm');
            t.verifyEqual(selected, expected{1}(:, 2:4));
            t.verifyEqual(dates, t.Dates(2:4).');
            t.verifyEqual(basis, expected{3});
            t.verifyNumElements(dir(fullfile(t.Folder, 'SlepianExpansions', '*.nc')), 1);
        end

        function fitsResampledGrids(t, sampling)
            % The two February samples have different coverage. Averaging their
            % coefficients would give the wrong fit for the monthly grid.
            t.writeGraceEpochs();
            native = fullfile(t.Folder, 'NASASSH.nc');
            samples = ncread(native, 'ssh');
            samples(:, 20:end, 3) = NaN;
            ncwrite(native, 'ssh', samples);
            basis = {eye(4), ones(4, 1), 4};
            [grid, ~, dates, lon, lat] = ulmo.ssh.ssh2lonlatt('NASASSH', sampling{:}, ...
                OutputFormat = "ndgrid", BeQuiet = true, SaveData = false);
            expected = fitgriddedslepian(struct('ssh', grid), dates, ...
                lon(:), lat(:), t.Polygon, 1, basis, SkipUnderdeterminedEpochs = true, SaveData = false);

            [c, time, supplied] = ulmo.ssh.ssh2slept('NASASSH', t.Polygon, 1, sampling{:}, ...
                GVN = basis, Unit = "m", SaveData = false);
            t.verifyEqual(time, dates);
            t.verifyEqual(c, expected.ssh, AbsTol = 1e-10);
            t.verifyEqual(supplied, basis);
            t.verifyEqual({dir(fullfile(t.Folder, '*.nc')).name}, {'NASASSH.nc'});
            t.verifyFalse(isfolder(fullfile(t.Folder, 'SlepianExpansions')));
        end

        function nativeSamplingSharesCache(t)
            % Omitted and empty time steps preserve both February samples and native coverage.
            args = {'NASASSH', t.Polygon, 1};
            [dates, bounds] = ulmo.nc.readTimeCoordinate(fullfile(t.Folder, 'NASASSH.nc'));
            [c, time, basis] = ulmo.ssh.ssh2slept(args{:});
            t.verifyEqual(time, dates.');
            t.verifyNumElements(time, 5);
            path = t.locateProjectionFile("Tnative");
            [saved, coverage] = ulmo.nc.readTimeCoordinate(path);
            t.verifyEqual(saved, dates);
            t.verifyEqual(coverage, bounds);
            t.verifyFalse(any(strcmp({ncinfo(path, 'ssh').Attributes.Name}, 'cell_methods')));
            original = readbinary(path);
            delete(fullfile(t.Folder, 'NASASSH*.nc'));
            for step = {[], ""}
                [cached, when, cachedBasis] = ulmo.ssh.ssh2slept(args{:}, TimeStep = step{1});
                t.verifyEqual(cached, c);
                t.verifyEqual(when, dates.');
                t.verifyEqual(cachedBasis, basis);
            end
            t.verifyEqual(readbinary(path), original);
        end

        function nativeMeanWithoutBounds(t)
            % The source cell method and the presence of coverage bounds are independent.
            native = fullfile(t.Folder, 'NASASSH.nc');
            ncwriteatt(native, 'ssh', 'cell_methods', 'area: mean time: mean');
            ncid = netcdf.open(native, 'WRITE');
            closeFile = onCleanup(@() netcdf.close(ncid));
            netcdf.renameVar(ncid, netcdf.inqVarID(ncid, 'time_bounds'), 'hidden');
            netcdf.delAtt(ncid, netcdf.inqVarID(ncid, 'time'), 'bounds');
            clear closeFile
            ulmo.ssh.ssh2slept("NASASSH", t.Polygon, 1);
            path = t.locateProjectionFile("Tnative");
            t.verifyFalse(ulmo.nc.hasVariables(path, "time_bounds"));
            t.verifyEqual(ncreadatt(path, 'ssh', 'cell_methods'), 'time: mean');
        end

        function graceSelectionPreservesEpochs(t)
            % Select one solution by midpoint. Preserve the overlap and the March gap.
            t.writeGraceEpochs();
            bounds = [datetime(2020, 1, 6), datetime(2020, 2, 10); ...
                datetime(2020, 2, 3), datetime(2020, 2, 24); ...
                datetime(2020, 2, 24), datetime(2020, 4, 4); ...
                datetime(2020, 4, 4), datetime(2020, 5, 1)];
            dates = mean(bounds, 2);
            args = {'NASASSH', t.Polygon, 1};
            [selected, time] = ulmo.ssh.ssh2slept(args{:}, dates([2 2]), TimeStep = "GRACE");
            t.verifyEqual(time, dates(2));
            path = t.locateProjectionFile("Tgrace");
            [saved, intervals] = ulmo.nc.readTimeCoordinate(path);
            t.verifyEqual(saved, dates);
            t.verifyEqual(intervals, bounds);
            t.verifyEqual(ncreadatt(path, 'ssh', 'cell_methods'), 'time: mean');
            original = readbinary(path);
            delete(fullfile(t.Folder, 'NASASSH*.nc'));
            [cached, time] = ulmo.ssh.ssh2slept(args{:}, TimeStep = "grace", Interpolation = "nearest");
            t.verifyEqual(time, dates.');
            t.verifyEqual(selected, cached(:, 2));
            t.verifyEqual(readbinary(path), original);
        end

        function selectsLastFixedStepMean(t)
            % The last interval starts on the last native sample. Its midpoint
            % lies beyond the native record and its end must remain unchanged.
            args = {'NASASSH', t.Polygon, 1};
            nativeTime = ulmo.nc.readTimeCoordinate(fullfile(t.Folder, 'NASASSH.nc'));
            starts = (nativeTime(1):days(35):nativeTime(end)).';
            midpoints = starts + days(17.5);
            [selected, time] = ulmo.ssh.ssh2slept(args{:}, [midpoints(end) midpoints(end)], ...
                TimeStep = 35, Interpolation = "mean");
            t.verifyEqual(time, midpoints(end));
            path = t.locateProjectionFile("T3024000s_mean");
            [saved, intervals] = ulmo.nc.readTimeCoordinate(path);
            t.verifyEqual(saved, midpoints);
            t.verifyEqual(intervals, [starts, starts + days(35)]);
            delete(fullfile(t.Folder, 'NASASSH*.nc'));
            [full, time] = ulmo.ssh.ssh2slept(args{:}, TimeStep = days(35), Interpolation = "mean");
            t.verifyEqual(time, midpoints.');
            t.verifyEqual(selected, full(:, end));
        end

        function separatesSamplingCaches(t)
            % Use the same product, region and basis for all sampling choices.
            args = {'NASASSH', t.Polygon, 1};
            ulmo.ssh.ssh2slept(args{:});
            ulmo.ssh.ssh2slept(args{:}, TimeStep = "midmonth");
            t.writeGraceEpochs();
            ulmo.ssh.ssh2slept(args{:}, TimeStep = "GRACE");
            [linear, dates] = ulmo.ssh.ssh2slept(args{:}, TimeStep = 30);
            nearest = ulmo.ssh.ssh2slept(args{:}, TimeStep = 30, Interpolation = "nearest");
            [means, midpoints] = ulmo.ssh.ssh2slept(args{:}, TimeStep = 30, Interpolation = "mean");
            t.verifyNotEqual(linear, nearest);
            t.verifyEqual(midpoints, dates + days(15));
            t.verifyNumElements(dir(fullfile(t.Folder, 'SlepianExpansions', '*.nc')), 6);
            for method = ["linear", "nearest"]
                path = t.locateProjectionFile("T2592000s_" + method);
                t.verifyFalse(ulmo.nc.hasVariables(path, "time_bounds"));
                t.verifyFalse(any(strcmp({ncinfo(path, 'ssh').Attributes.Name}, 'cell_methods')));
            end
            path = t.locateProjectionFile("T2592000s_mean");
            [saved, intervals] = ulmo.nc.readTimeCoordinate(path);
            t.verifyEqual(saved, midpoints.');
            t.verifyEqual(intervals, [dates; dates + days(30)].');
            t.verifyEqual(ncreadatt(path, 'ssh', 'cell_methods'), 'time: mean');

            % Equivalent durations and method names must work without any source grids.
            delete(fullfile(t.Folder, 'NASASSH*.nc'));
            t.verifyEqual(ulmo.ssh.ssh2slept(args{:}, TimeStep = days(30), Interpolation = "LINEAR"), linear);
            t.verifyEqual(ulmo.ssh.ssh2slept(args{:}, TimeStep = days(30), Interpolation = "nearest"), nearest);
            t.verifyEqual(ulmo.ssh.ssh2slept(args{:}, TimeStep = days(30), Interpolation = "MEAN"), means);
        end

        function rebuildsIncompleteProjectionFromMonthlyGrid(t, truncation)
            % Discard the previous schema even when no native file is available.
            args = {"NASASSH", t.Polygon, 1, 'TimeStep', 'midmonth', 'Truncation', truncation};
            [expected, dates, basis] = ulmo.ssh.ssh2slept(args{:});
            file = dir(fullfile(t.Folder, 'SlepianExpansions', '*.nc'));
            path = fullfile(file.folder, file.name);
            delete(fullfile(t.Folder, 'NASASSH.nc'));
            delete(path);
            ulmo.nc.writeTimeCoordinate(path, dates(:));
            ulmo.nc.writeVariable(path, 'coefficients', zeros(size(expected)), Dimensions = {'mode', 'time'});
            original = readbinary(path);
            t.verifyEqual(ulmo.ssh.ssh2slept(args{:}, SaveData = false), expected);
            t.verifyEqual(readbinary(path), original);

            [actual, when, rebuiltBasis] = ulmo.ssh.ssh2slept(args{:});
            t.verifyEqual(actual, expected);
            t.verifyEqual(when, dates);
            t.verifyEqual(rebuiltBasis, basis);
            t.verifyTrue(ulmo.nc.hasVariables(path, ["ssh", "fit_observation_count", "residual_rms"]));
            t.verifyFalse(ulmo.nc.hasVariables(path, "coefficients"));
        end

        function serialDateLimitsSelectEpochs(t, forceNew)
            % Numeric limits must select the same epochs on a refit and a source-free cache hit.
            args = {'NASASSH', t.Polygon, 1};
            full = ulmo.ssh.ssh2slept(args{:}, TimeStep = 'midmonth', Truncation = 4);

            if ~forceNew
                delete(fullfile(t.Folder, 'NASASSH*.nc'));
            end

            limits = datenum(t.Dates([2 3])); %#ok<DATNM>
            [selected, dates] = ulmo.ssh.ssh2slept(args{:}, limits, ...
                TimeStep = 'midmonth', Truncation = 4, ForceNew = forceNew);
            t.verifyEqual(dates, t.Dates(2:3).');
            t.verifyEqual(selected, full(:, 2:3));
        end

        function productsUseSeparateCaches(t)
            % Distinct constant heights test product selection and source reference levels.
            products = enumeration('ulmo.ssh.SSHProduct');
            folder = fullfile(t.Folder, 'SlepianExpansions');
            for iProduct = 1:numel(products)
                product = products(iProduct);
                name = string(char(product));
                levels = iProduct + (1:4);
                ssh = repmat(reshape(levels, 1, 1, []), 2, 2);
                writeSSHGridFixture(fullfile(t.Folder, name + ".nc"), t.Dates, [5; 15], [-5; 5], ssh);
                [c, time] = ulmo.ssh.ssh2slept(product, t.Polygon, 0, Unit = "m");
                t.verifyEqual(time, t.Dates.');
                t.verifyEqual(c, levels, AbsTol = 1e-12);
                file = dir(fullfile(folder, "ssh2slept-" + name + "-*.nc"));
                t.assertNumElements(file, 1);
                t.verifyEqual(ncreadatt(fullfile(file.folder, file.name), '/', 'product'), char(product));
            end
            delete(fullfile(t.Folder, '*.nc'));
            for iProduct = 1:numel(products)
                name = string(char(products(iProduct)));
                cached = ulmo.ssh.ssh2slept(name, t.Polygon, 0, Unit = "m");
                t.verifyEqual(cached, iProduct + (1:4), AbsTol = 1e-12);
            end
            t.verifyNumElements(dir(fullfile(folder, '*.nc')), numel(products));
        end

        function readerAcceptsOpenDateRanges(t)
            % The grid reader and projection use the same inclusive limits.
            product = 'NASASSH';
            [~, ~, dates] = ulmo.ssh.ssh2lonlatt(product, [-Inf Inf], TimeStep = "midmonth", BeQuiet = true);
            t.verifyEqual(dates, t.Dates.');
            middle = datenum(t.Dates(2)); %#ok<DATNM>
            [~, ~, dates] = ulmo.ssh.ssh2lonlatt(product, [-Inf middle], TimeStep = "midmonth", BeQuiet = true);
            t.verifyEqual(dates, t.Dates(1:2).');
            [~, ~, dates] = ulmo.ssh.ssh2lonlatt(product, [middle Inf], TimeStep = "midmonth", BeQuiet = true);
            t.verifyEqual(dates, t.Dates(2:end).');
        end

        function projectionAcceptsOpenDateRanges(t, forceNew)
            % Infinite endpoints select the full record or the requested side of a date.
            args = {'NASASSH', t.Polygon, 0};
            opts = {'TimeStep', 'midmonth', 'ForceNew', forceNew};
            [full, dates] = ulmo.ssh.ssh2slept(args{:}, [-Inf Inf], opts{:});
            t.verifyEqual(dates, t.Dates.');
            if ~forceNew
                delete(fullfile(t.Folder, 'NASASSH*.nc'));
            end
            middle = datenum(t.Dates(2)); %#ok<DATNM>
            [first, dates] = ulmo.ssh.ssh2slept(args{:}, [-Inf middle], opts{:}, SaveData = false);
            t.verifyEqual(dates, t.Dates(1:2).');
            t.verifyEqual(first, full(:, 1:2));
            [last, dates] = ulmo.ssh.ssh2slept(args{:}, [middle Inf], opts{:}, SaveData = false);
            t.verifyEqual(dates, t.Dates(2:end).');
            t.verifyEqual(last, full(:, 2:end));
        end

        function degreeDependentExteriorFit(t)
            % A constant basis isolates which observed cells enter the fit.
            G = zeros(61 ^ 2, 1);
            G(1) = 1;
            args = {"NASASSH", t.Polygon, 60};
            source = fullfile(t.Folder, 'NASASSH.nc');
            lat = ncread(source, 'lat');
            nLon = numel(ncread(source, 'lon'));
            % Only the first three meridians lie within the 1.5 degree buffer.
            values = repmat([600, 700, 1400, 3200], numel(lat), 1);
            ncwrite(source, 'ssh', values, [1 nLon-3 1]);
            c = ulmo.ssh.ssh2slept(args{:}, GVN = {G, 1, 1}, Unit = "m", SaveData = false);
            t.verifyEqual(c(1), mean(values(1, 1:3)), 'AbsTol', 1e-8);
        end

        function subsetBuildsWholeRecord(t)
            % A single-date request must cache coefficients and diagnostics for all dates.
            args = {"NASASSH", t.Polygon, 1};
            opts = {'TimeStep', 'midmonth', 'Truncation', 4};
            [c, d, b] = ulmo.ssh.ssh2slept(args{:}, t.Dates([3 3]), opts{:});
            t.verifyEqual(b{1} * c, [3; 2; 3; 4] * 1000, 'AbsTol', 1e-8);
            t.verifyEqual(d, t.Dates(3));
            t.verifySize(b{1}, [4 4]);
            file = dir(fullfile(t.Folder, 'SlepianExpansions', '*.nc'));
            t.assertNumElements(file, 1);
            expectedName = sprintf('ssh2slept-NASASSH-Tmidmonth-%s-1-4-m.nc', hash(t.Polygon, 'sha1'));
            t.verifyEqual(file.name, expectedName);
            path = fullfile(file.folder, file.name);
            fit = readCachedFit(path);
            t.verifyLessThan(fit.residualRms(3), 1e-12);
            t.verifyEqual(fit.areaFraction(3), 36/44, 'AbsTol', 0.005);
            % Cache hits must work with no source cube, including a new unit.
            delete(fullfile(t.Folder, 'NASASSH*.nc'));
            [allC, dates, b2] = ulmo.ssh.ssh2slept(args{:}, opts{:}, Unit = "m");
            t.verifyEqual(dates, t.Dates.');
            t.verifyTrue(all(isnan(allC(:, 1))));
            t.verifyEqual(b2{1} * allC(:, 2:4), [2:4; repmat([2; 3; 4], 1, 3)], 'AbsTol', 1e-10);
            t.verifyEqual(fit.nObs, [0; 64 * 44; 68 * 36; 68 * 44]);
            t.verifyEqual(fit.areaFraction([1 4]), [0; 1], 'AbsTol', 1e-12);
            t.verifyEqual(b2, b);
            t.verifyError(@() ulmo.ssh.ssh2slept(args{:}, t.Dates(2) + days([1 2]), opts{:}), ...
                'ULMO:selectTimeRange:EmptyTimeSelection');
            ncwriteatt(path, 'time', 'units', 'days since 2000-01-01');
            t.verifyError(@() ulmo.ssh.ssh2slept(args{:}, opts{:}), 'ULMO:readTimeCoordinate:InvalidTime');
        end

        function projectionCacheMetadata(t)
            % Three modes and four months distinguish the two axes on disk.
            [c, time, basis] = ulmo.ssh.ssh2slept("NASASSH", t.Polygon, 1, ...
                TimeStep = "midmonth", Truncation = 3, Unit = "m");
            file = dir(fullfile(t.Folder, 'SlepianExpansions', '*.nc'));
            t.assertNumElements(file, 1);
            path = fullfile(file.folder, file.name);
            info = ncinfo(path);
            diagnostics = ["fit_observation_count", "observed_target_area_fraction", ...
                "fit_condition_number", "residual_rms"];
            names = ["time", "time_bounds", "slep_mode", "ssh", "max_sh_degree", ...
                "max_slep_mode", "shannon_number", diagnostics];
            t.verifyEqual(sort(string({info.Variables.Name})), sort(names));
            t.verifyEqual(ncreadatt(path, '/', 'product'), 'NASASSH');
            t.verifyEqual(ncreadatt(path, '/', 'observation_buffer_degrees'), 90);
            t.verifyTrue(isfinite(ulmo.nc.readCreationTime(path)));
            t.verifyEmpty(intersect({info.Attributes.Name}, {'G', 'V', 'N', 'defaultTruncation'}));
            for name = names
                t.verifyNotEmpty(ncreadatt(path, name, 'long_name'));
            end

            [savedTime, bounds] = ulmo.nc.readTimeCoordinate(path);
            starts = datetime(2020, (1:4)', 1);
            t.verifyEqual(ncreadatt(path, 'time', 'standard_name'), 'time');
            t.verifyEqual(savedTime, time.');
            t.verifyEqual(bounds, [starts, starts + calmonths(1)]);
            t.verifyEqual(ncread(path, 'slep_mode'), int32((1:3)'));
            t.verifyEqual(ncread(path, 'max_sh_degree'), int32(1));
            t.verifyEqual(ncread(path, 'max_slep_mode'), int32(3));
            t.verifyEqual(ncread(path, 'shannon_number'), basis{3});
            variable = ncinfo(path, 'ssh');
            t.verifyEqual({variable.Dimensions.Name}, {'slep_mode', 'time'});
            t.verifyEqual(ncread(path, 'ssh'), c);
            t.verifyEqual(ncreadatt(path, 'ssh', 'units'), 'm');
            t.verifyEqual(ncreadatt(path, 'ssh', 'long_name'), 'geocentric sea level above mean sea level');
            t.verifyEqual(ncreadatt(path, 'ssh', 'cell_methods'), 'time: mean');

            % Compare the saved diagnostics in metres with a fit of the monthly grid.
            [grid, ~, dates, lon, lat] = ulmo.ssh.ssh2lonlatt("NASASSH", ...
                TimeStep = "midmonth", OutputFormat = "ndgrid", BeQuiet = true);
            [~, fits] = fitgriddedslepian(struct('ssh', grid), dates, lon(:), lat(:), ...
                t.Polygon, 1, basis, SkipUnderdeterminedEpochs = true, SaveData = false);
            units = {'1', '1', '1', 'm'};
            for iVar = 1:numel(diagnostics)
                name = diagnostics(iVar);
                t.verifyEqual(ncread(path, name), fits.ssh{:, iVar});
                t.verifyEqual(ncreadatt(path, name, 'units'), units{iVar});
            end
        end

        function cacheHitSkipsBoundsAndDiagnostics(t)
            % All three outputs must remain available without bounds or fit diagnostics.
            t.verifyEqual(nargout(@ulmo.ssh.ssh2slept), 3);
            args = {"NASASSH", t.Polygon, 1, 'TimeStep', 'midmonth'};
            [c, time, basis] = ulmo.ssh.ssh2slept(args{:});
            file = dir(fullfile(t.Folder, 'SlepianExpansions', '*.nc'));
            t.assertNumElements(file, 1);
            path = fullfile(file.folder, file.name);
            delete(fullfile(t.Folder, 'NASASSH*.nc'));

            optional = ["time_bounds", "fit_observation_count", "observed_target_area_fraction", ...
                "fit_condition_number", "residual_rms"];
            reads = recordNcReads(t, "netcdf.getVar");
            [cached, dates] = ulmo.ssh.ssh2slept(args{:}, Truncation = "Shannon");
            t.verifyEqual({cached, dates}, {c, time});
            t.verifyEmpty(intersect(reads.names(), ["slep_basis", "slep_eigval"]));
            [cached, dates, cachedBasis] = ulmo.ssh.ssh2slept(args{:});
            reads.verifySlab('slep_basis', [1 1], [4 size(c, 1)]);
            reads.verifySlab('slep_eigval');
            t.verifyEmpty(intersect(reads.names(), optional));
            t.verifyEqual(cached, c);
            t.verifyEqual(dates, time);
            t.verifyEqual(cachedBasis, basis);

            ncid = netcdf.open(path, 'WRITE');
            closeFile = onCleanup(@() netcdf.close(ncid));
            for name = optional
                netcdf.renameVar(ncid, netcdf.inqVarID(ncid, name), "hidden_" + name);
            end
            clear closeFile
            original = readbinary(path);
            [cached, dates, cachedBasis] = ulmo.ssh.ssh2slept(args{:});
            t.verifyEqual(cached, c);
            t.verifyEqual(dates, time);
            t.verifyEqual(cachedBasis, basis);
            t.verifyEqual(readbinary(path), original);
        end

        function mixedObservationCounts(t)
            % Fit four modes to zero, three, four and many observations.
            native = fullfile(t.Folder, 'NASASSH.nc');
            lon = ncread(native, 'lon');
            lat = ncread(native, 'lat');
            cells = sub2ind([numel(lon), numel(lat)], [2 58 6 35], [2 4 42 22]);
            ssh = nan(numel(lon) * numel(lat), 4);
            ssh(cells(1:3), 2) = 2;
            ssh(cells, 3) = 3;
            ssh(:, 4) = 4;
            writeSSHGridFixture(native, t.Dates, lon, lat, reshape(ssh, numel(lon), numel(lat), 4));

            args = {"NASASSH", t.Polygon, 1};
            [c, time, basis] = ulmo.ssh.ssh2slept(args{:}, Truncation = 4, Unit = "m");
            fit = readCachedFit(t.locateProjectionFile("Tnative", 4));
            t.verifyEqual(time, t.Dates.');
            t.verifyEqual(fit.nObs, [0; 3; 4; numel(lon) * numel(lat)]);
            % The target contains 64 longitude columns. Its area varies with latitude.
            targetWeight = nnz(lon < 32) * sum(cosd(lat));
            fraction = sum(cosd(lat([2 4 42]))) / targetWeight;
            t.verifyEqual(fit.areaFraction(1:2), [0; fraction], AbsTol = 1e-12);
            t.verifyTrue(all(isnan(c(:, 1:2)), 'all'));
            t.verifyTrue(all(isnan([fit.condNum(1:2); fit.residualRms(1:2)])));
            t.verifyTrue(all(isfinite([fit.condNum(3:4); fit.residualRms(3:4)])));
            t.verifyEqual(basis{1} * c(:, 3:4), [3 4; zeros(3, 2)], AbsTol = 1e-9);

            % A cached selection can consist entirely of skipped months.
            delete(fullfile(t.Folder, 'NASASSH*.nc'));
            [skipped, dates] = ulmo.ssh.ssh2slept(args{:}, t.Dates(1:2), ...
                Truncation = 4, Unit = "m");
            t.verifyEqual(skipped, c(:, 1:2));
            t.verifyEqual(dates, t.Dates(1:2).');
        end

        function failedRefitPreservesProjection(t)
            % No usable months and rank-deficient fits must leave a valid cache intact.
            args = {"NASASSH", t.Polygon, 1, 'TimeStep', 'midmonth', 'Truncation', 4};
            ulmo.ssh.ssh2slept(args{:});
            file = dir(fullfile(t.Folder, 'SlepianExpansions', '*.nc'));
            path = fullfile(file.folder, file.name);
            original = readbinary(path);
            monthly = fullfile(t.Folder, 'NASASSH-Tmidmonth.nc');
            grid = ncread(monthly, 'ssh');
            refit = @() ulmo.ssh.ssh2slept(args{:}, ForceNew = true);

            sparseGrid = nan(size(grid));
            ncwrite(monthly, 'ssh', sparseGrid);
            t.verifyError(refit, 'ULMO:ssh2slept:EmptyRecord');
            t.verifyEqual(readbinary(path), original);
            sparseGrid(10, 1:3, 3) = 1;
            ncwrite(monthly, 'ssh', sparseGrid);
            t.verifyError(refit, 'ULMO:ssh2slept:FitFailed');
            t.verifyEqual(readbinary(path), original);

            % Five samples at one latitude cannot separate the constant and zonal modes.
            sparseGrid(10, 1:5, 3) = 1;
            sparseGrid(:, :, 4) = grid(:, :, 4);
            ncwrite(monthly, 'ssh', sparseGrid);
            t.verifyError(refit, 'ULMO:ssh2slept:FitFailed');
            t.verifyEqual(readbinary(path), original);
        end

        function repeatedMasksKeepMonthsAligned(t)
            % Months two and four share a mask but have different coefficients.
            source = fullfile(t.Folder, 'NASASSH.nc');
            samples = ncread(source, 'ssh');
            samples(:, :, 5) = mean(samples(:, :, 2:3), 3) + 2;
            ncwrite(source, 'ssh', samples);
            [c, dates, basis] = ulmo.ssh.ssh2slept("NASASSH", t.Polygon, 1, ...
                TimeStep = "midmonth", Truncation = 4, Unit = "m");
            fit = readCachedFit(t.locateProjectionFile("Tmidmonth", 4));
            t.verifyEqual(dates, t.Dates.');
            t.verifyTrue(all(isnan([c(:, 1); fit.condNum(1); fit.residualRms(1)])));
            t.verifyEqual(basis{1} * c(:, 2:4), [2:4; repmat([2; 3; 4], 1, 3)], 'AbsTol', 1e-10);
            t.verifyEqual(fit.nObs, [0; 64 * 44; 68 * 36; 64 * 44]);
            t.verifyEqual(fit.areaFraction(2), fit.areaFraction(4));
            t.verifyEqual(fit.condNum(2), fit.condNum(4));
            t.verifyLessThan(fit.residualRms(2:4), 1e-10);
        end

        function computedBasisAndNamedRegion(t)
            % The region name and its ulmo.GeoRegion must give the same projection.
            region = 'xyzs2slepregionfixture';
            opts = {t.Dates([2 4]), 'TimeStep', 'midmonth', 'Unit', 'm'};
            [c, dates, basis] = ulmo.ssh.ssh2slept("NASASSH", region, 0, ...
                opts{:}, SaveData = false);
            t.verifyFalse(isfolder(fullfile(t.Folder, 'SlepianExpansions')));
            t.verifyEqual(dates, t.Dates(2:4).');
            t.verifySize(c, [1 3]);
            t.verifySize(basis{1}, [1 1]);
            t.verifyTrue(all(isfinite(c)));
            % ForceNew must also save the first cache when the folder is absent.
            fromObject = ulmo.ssh.ssh2slept("NASASSH", ulmo.GeoRegion(region), 0, ...
                opts{:}, ForceNew = true);
            t.verifyEqual(fromObject, c, 'AbsTol', 1e-12);
            geo = ulmo.GeoRegion(region);
            file = dir(fullfile(t.Folder, 'SlepianExpansions', '*.nc'));
            t.verifyEqual({file.name}, {sprintf('ssh2slept-NASASSH-Tmidmonth-%s-0-1-m.nc', geo.Id)});
            delete(fullfile(t.Folder, 'NASASSH*.nc'));
            t.verifyEqual(ulmo.ssh.ssh2slept("NASASSH", region, 0, opts{:}, Truncation = 1), c);
            t.verifyEqual(ulmo.ssh.ssh2slept("NASASSH", region, 0, opts{:}), c);
        end

        function suppliedBasisBypassesProjectionCache(t)
            % A supplied basis can create a monthly grid but cannot publish a projection.
            args = {"NASASSH", t.Polygon, 1, t.Dates([4 4]), 'TimeStep', 'midmonth'};
            custom = {eye(4), ones(4, 1), 4};
            folder = fullfile(t.Folder, 'SlepianExpansions');
            [c, ~, basis] = ulmo.ssh.ssh2slept(args{:}, GVN = custom, Unit = "m");
            t.verifyEqual(basis, custom);
            t.verifyEqual(c, [4; 2; 3; 4], AbsTol = 1e-10);
            t.verifyFalse(isfolder(folder));
            t.verifyEmpty(dir(fullfile(getenv('IFILES'), 'REGIONMASK', '*.mat')));
            t.assertTrue(isfile(fullfile(t.Folder, 'NASASSH-Tmidmonth.nc')));

            % Distinguish the saved projection, the monthly grid and the modified native data.
            [cached, ~, standard] = ulmo.ssh.ssh2slept(args{:}, Truncation = 4, Unit = "m");
            file = dir(fullfile(folder, '*.nc'));
            path = fullfile(file.folder, file.name);
            ncwrite(path, 'ssh', -cached, [1 4]);
            original = readbinary(path);
            source = fullfile(t.Folder, 'NASASSH.nc');
            samples = ncread(source, 'ssh');
            ncwrite(source, 'ssh', 2 * samples(:, :, 5), [1 1 5]);
            fresh = ulmo.ssh.ssh2slept(args{:}, GVN = standard, Truncation = 4, Unit = "m");
            t.verifyEqual(fresh, cached, AbsTol = 1e-10);
            t.verifyEqual(readbinary(path), original);
            t.verifyNumElements(dir(fullfile(folder, '*.nc')), 1);
        end

        function separateTruncationsAndDefaultLookup(t)
            % An explicit four-mode file cannot satisfy the one-mode default.
            args = {"NASASSH", t.Polygon, 1, 'TimeStep', 'midmonth'};
            explicit = ulmo.ssh.ssh2slept(args{:}, Truncation = "all");
            [defaultC, ~, expectedBasis] = ulmo.ssh.ssh2slept(args{:}, Truncation = 'Shannon');
            t.verifySize(expectedBasis{1}, [4 1]);
            t.verifySize(defaultC, [1 4]);
            folder = fullfile(t.Folder, 'SlepianExpansions');
            t.verifyNumElements(dir(fullfile(folder, '*.nc')), 2);
            delete(fullfile(t.Folder, 'NASASSH*.nc'));

            [cached, ~, cachedBasis] = ulmo.ssh.ssh2slept(args{:});
            t.verifyEqual(cached, defaultC);
            t.verifyEqual(cachedBasis, expectedBasis);
            % A cache hit must still validate the requested mode count.
            for request = {{'Shannon'}, {"all"}}
                t.verifyError(@() ulmo.ssh.ssh2slept(args{:}, Truncation = request{1}), ...
                    'ULMO:resolveSlepianModeCount:InvalidTruncation');
            end
            t.verifyEqual(ulmo.ssh.ssh2slept(args{:}, Truncation = 1), defaultC);

            % Simulate a four-mode default with stale metadata in the first candidate.
            first = dir(fullfile(folder, '*-1-1-m.nc'));
            incomplete = fullfile(folder, first.name);
            delete(incomplete);
            ulmo.nc.writeTimeCoordinate(incomplete, t.Dates);
            ulmo.nc.writeVariable(incomplete, 'shannon_number', 1);
            last = dir(fullfile(folder, '*-1-4-m.nc'));
            ncwrite(fullfile(folder, last.name), 'shannon_number', 3.7);
            t.verifyEqual(ulmo.ssh.ssh2slept(args{:}), explicit);
        end

        function forceNewRefreshesOnlyProjection(t)
            % Change each layer independently so that both a cache hit and a grid refit give wrong answers.
            args = {"NASASSH", t.Polygon, 1, 'TimeStep', 'midmonth', 'Truncation', 4, 'Unit', 'm'};
            original = ulmo.ssh.ssh2slept(args{:});
            file = dir(fullfile(t.Folder, 'SlepianExpansions', '*.nc'));
            path = fullfile(file.folder, file.name);
            native = fullfile(t.Folder, 'NASASSH.nc');
            monthly = fullfile(t.Folder, 'NASASSH-Tmidmonth.nc');
            ncwrite(native, 'ssh', 3 * ncread(native, 'ssh'));
            ncwrite(monthly, 'ssh', 2 * ncread(monthly, 'ssh'));
            gridBytes = readbinary(monthly);
            projectionBytes = readbinary(path);
            mask = dir(fullfile(getenv('IFILES'), 'REGIONMASK', '*.mat'));
            t.assertNumElements(mask, 1);
            maskPath = fullfile(mask.folder, mask.name);
            maskBytes = readbinary(maskPath);
            basis = dir(fullfile(getenv('IFILES'), 'GLMALPHA', '*.nc'));
            t.assertNumElements(basis, 1);
            basisPath = fullfile(basis.folder, basis.name);
            basisBytes = readbinary(basisPath);

            unsaved = ulmo.ssh.ssh2slept(args{:}, ForceNew = true, SaveData = false);
            t.verifyEqual(unsaved, 2 * original, AbsTol = 1e-10);
            t.verifyEqual(readbinary(path), projectionBytes);
            rebuilt = ulmo.ssh.ssh2slept(args{:}, ForceNew = true);
            t.verifyEqual(rebuilt, unsaved);
            t.verifyEqual(readbinary(monthly), gridBytes);
            t.verifyEqual(readbinary(maskPath), maskBytes);
            t.verifyEqual(readbinary(basisPath), basisBytes);
            delete(fullfile(t.Folder, 'NASASSH*.nc'));
            t.verifyEqual(ulmo.ssh.ssh2slept(args{:}), rebuilt);
        end

        function sshUsesPolarObservations(t, polarBuffer)
            % Polar SSH is 2 m. Equatorial SSH is 99 m, including an empty polar month.
            t.writePolarSSH();
            degree = 0;

            if polarBuffer > 0
                degree = 60;
            end

            G = zeros((degree + 1) ^ 2, 1);
            G(1) = 1;
            coeffs = ulmo.ssh.ssh2slept('NASASSH', 'arctic', degree, ...
                GVN = {G, 1, 1}, Unit = 'm');
            t.verifyEqual(coeffs, [2 NaN], 'AbsTol', 1e-10);
        end

        function ignoresRotatedProjectionCache(t)
            % An existing Arctic projection must be rebuilt using geographic observations.
            t.writePolarSSH();
            folder = fullfile(fileparts(t.Folder), 'GLMALPHA');
            writeBasisFixture(folder, 'Arctic', 1, 0.01, 0.01);
            folder = fullfile(fileparts(t.Folder), 'SSH', 'SlepianExpansions');
            mkdir(folder);
            path = fullfile(folder, 'ssh2slept-NASASSH-Tmidmonth-Arctic-0-1-m.nc');
            writeProjection(path, t.Dates(1:2), [99 99]);
            actual = ulmo.ssh.ssh2slept('NASASSH', 'arctic', 0, TimeStep = 'midmonth', Unit = 'm');
            t.verifyEqual(actual, [2 NaN], 'AbsTol', 1e-12);
            t.verifyTrue(isfile(fullfile(folder, ...
                'ssh2slept-NASASSH-Tmidmonth-Arctic-rotb-0-1-m.nc')));
            delete(fullfile(t.Folder, 'NASASSH*.nc'));
            t.verifyEqual(ulmo.ssh.ssh2slept('NASASSH', 'arctic', 0, ...
                TimeStep = 'midmonth', Truncation = 1, Unit = 'm'), actual);
        end

        function nearbySelectsProjectionCache(t, nearby)
            % The same projection settings must retain separate NearBy coefficients.
            folder = fullfile(t.Folder, 'SlepianExpansions');
            mkdir(folder);
            identifiers = ["Greenland0-2", "Greenland0-2-nearby"];
            dates = t.Dates(1:2);
            for iRegion = 1:2
                path = fullfile(folder, "ssh2slept-NASASSH-Tmidmonth-" + identifiers(iRegion) + "-0-1-m.nc");
                writeProjection(path, dates, iRegion * [10 11]);
            end
            delete(fullfile(t.Folder, 'NASASSH*.nc'));
            region = ulmo.GeoRegion('greenland', 'Buffer', 2, 'NearBy', nearby);
            expectedIndex = 1 + double(nearby);
            [coeffs, actualDates] = ulmo.ssh.ssh2slept('NASASSH', region, 0, TimeStep = 'midmonth', Unit = 'm');
            t.verifyEqual(coeffs, expectedIndex * [10 11]);
            t.verifyEqual(actualDates, dates.');
            t.verifyEqual(ulmo.ssh.ssh2slept('NASASSH', region, 0, ...
                TimeStep = 'midmonth', Truncation = 1, Unit = 'm'), coeffs);
        end
    end

    methods (Access = private)
        function path = locateProjectionFile(t, timeConfig, truncation)
            if nargin < 3
                truncation = 1;
            end
            name = sprintf('ssh2slept-NASASSH-%s-%s-1-%d-m.nc', timeConfig, hash(t.Polygon, 'sha1'), truncation);
            path = fullfile(t.Folder, 'SlepianExpansions', name);
            t.assertTrue(isfile(path), name);
        end

        function writeGraceEpochs(~)
            folder = fullfile(getenv('ORIGINALGRACEDATA'), 'RL06', 'CSR');
            mkdir(folder);
            windows = ["20200106.0000 20200210.0000"; "20200203.0000 20200224.0000"; ...
                "20200404.0000 20200501.0000"];
            for iWindow = 1:numel(windows)
                writelines(["# End of YAML header"; "GRCOF2 0 0 1 0 0 0 " + windows(iWindow) + " 0"], ...
                    fullfile(folder, "GSM-2_" + iWindow + "_BA01_0600"));
            end
        end

        function writePolarSSH(t)
            % Supply polar coastlines and SSH spanning both coordinate frames.
            coasts = fullfile(fileparts(t.Folder), 'COASTS');
            mkdir(coasts);
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('COASTS', coasts));
            writeArcticCoastlineFixture(coasts, [10 60; 20 60; 20 65; 10 65; 10 60]);
            folder = fullfile(fileparts(t.Folder), 'SSH');
            lon = (0.25:0.5:359.75)';
            lat = (-34.75:0.5:74.75)';
            dates = datetime(2020, [1; 2], [6; 17]);
            sshs = 99 * ones(numel(lon), numel(lat), 2);
            sshs(:, lat > 50, 1) = 2;
            sshs(:, lat > 50, 2) = NaN;
            writeSSHGridFixture(fullfile(folder, 'NASASSH.nc'), dates, lon, lat, sshs);
        end
    end
end

function fit = readCachedFit(path)
fit = table();
fit.nObs = ncread(path, 'fit_observation_count');
fit.areaFraction = ncread(path, 'observed_target_area_fraction');
fit.condNum = ncread(path, 'fit_condition_number');
fit.residualRms = ncread(path, 'residual_rms');
end

function bytes = readbinary(path)
file = fopen(path, 'rb');
cleanup = onCleanup(@() fclose(file));
bytes = fread(file, Inf, '*uint8');
end

function writeProjection(path, time, sshSlep)
% Supply a complete degree-zero projection with no optional creation metadata.
monthStart = dateshift(time, 'start', 'month');
ulmo.nc.writeTimeCoordinate(path, time, [monthStart, monthStart + calmonths(1)]);
ulmo.nc.writeCoordinate(path, 'slep_mode', int32(1));
ulmo.nc.writeVariable(path, 'ssh', sshSlep, Dimensions = {'slep_mode', 'time'});
ulmo.nc.writeVariable(path, 'max_sh_degree', int32(0));
ulmo.nc.writeVariable(path, 'max_slep_mode', int32(1));
ulmo.nc.writeVariable(path, 'shannon_number', 0.01);
for name = ["fit_observation_count", "observed_target_area_fraction", "fit_condition_number", "residual_rms"]
    ulmo.nc.writeVariable(path, name, ones(size(time)), Dimensions = {'time'});
end
end

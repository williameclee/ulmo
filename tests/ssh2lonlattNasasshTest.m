%% SSH2LONLATTNASASSHTEST - Checks native NASA-SSH grids, epoch means and cache reuse.
%
% Last modified
%   2026/12/26, En-Chi Lee (williameclee@gmail.com)

classdef ssh2lonlattNasasshTest < matlab.unittest.TestCase

    properties
        Folder
        Source
        Time
        Values
    end

    methods (TestMethodSetup)
        function createAggregate(t)
            tmp = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', tmp.Folder));
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('ORIGINALGRACEDATA', tmp.Folder));
            t.Folder = fullfile(tmp.Folder, 'SSH');
            mkdir(t.Folder);
            t.Source = fullfile(t.Folder, 'NASASSH.nc');
            % February has one valid map and one entirely missing map. March has no maps.
            t.Time = datetime(2019, 12, 30) + days([0; 7; 14; 21; 28; 35; 42; 98]);
            t.Values = reshape(1:6, 2, 3) + reshape(1:numel(t.Time), 1, 1, []) + 2^-35;
            t.Values(1, 1, 2) = NaN;
            t.Values(:, :, 7) = NaN;
            ulmo.nc.writeTimeCoordinate(t.Source, t.Time, [t.Time - days(5), t.Time + days(5)]);
            ulmo.nc.writeVariable(t.Source, 'lon', single([0; 120; 240]), Dimensions = {'lon'});
            ulmo.nc.writeVariable(t.Source, 'lat', single([-60; 60]), Dimensions = {'lat'});
            ulmo.nc.writeVariable(t.Source, 'ssh', t.Values, Dimensions = {'lat', 'lon', 'time'});
        end
    end

    methods (Test)
        function readsNativeRangeWithoutWriting(t)
            % Native requests bypass the single-precision MAT files and need no second cache.
            sshs = single(permute(t.Values, [2 1 3]));
            dates = t.Time;
            lon = [0; 120; 240];
            lat = [-60; 60];
            save(fullfile(t.Folder, 'NASASSH-linear.mat'), 'sshs', 'dates', 'lon', 'lat');
            [grid, sigma, time, x, y, timeInfo] = ulmo.ssh.ssh2lonlatt( ...
                ulmo.ssh.SSHProduct.NASASSH, t.Time([2 4]), BeQuiet = true);
            t.verifyEqual(grid, t.Values(:, :, 2:4));
            t.verifyEqual(time, t.Time(2:4).');
            t.verifyEqual(timeInfo.timeBound, [time - days(5); time + days(5)]);
            t.verifyFalse(timeInfo.isTimeMean);
            t.verifyEmpty(sigma);
            t.verifyEqual(x, single(lon.'));
            t.verifyEqual(y, single(lat));
            [grid, ~, time, ~, ~, timeInfo] = ulmo.ssh.ssh2lonlatt("NASASSH", t.Time([6 6]), ...
                OutputFormat = "ndgrid", Unit = "mm", ForceNew = true, BeQuiet = true);
            t.verifyEqual(grid, t.Values(:, :, 6).' * 1000);
            t.verifyEqual(time, t.Time(6));
            t.verifyEqual(timeInfo.timeBound, t.Time(6) + days([-5; 5]));
            t.verifyEqual({dir(fullfile(t.Folder, '*.nc')).name}, {'NASASSH.nc'});
            t.verifyEqual(ncread(t.Source, 'ssh'), t.Values);
        end

        function rejectsRangesBetweenTimestamps(t)
            limits = t.Time(1) + days([1 2]);
            id = 'ULMO:selectTimeRange:EmptyTimeSelection';
            t.verifyError(@() ulmo.ssh.ssh2lonlatt("NASASSH", limits, BeQuiet = true), id);
            t.verifyError(@() ulmo.ssh.ssh2lonlatt("NASASSH", limits, TimeStep = days(14), BeQuiet = true), id);

            % The full interpolated record was saved before selecting the output.
            delete(t.Source);
            [grid, ~, time] = ulmo.ssh.ssh2lonlatt("NASASSH", TimeStep = days(14), BeQuiet = true);
            t.verifyEqual(time, t.Time(1):days(14):t.Time(end));
            t.verifyEqual(grid(:, :, 1), t.Values(:, :, 1));
        end

        function rejectsMatFilesWithoutNetcdf(t)
            % Even complete legacy native and derived MAT files must be ignored.
            delete(t.Source);
            sshs = permute(t.Values, [2 1 3]);
            dates = t.Time;
            lon = [0; 120; 240];
            lat = [-60; 60];
            for file = ["NASASSH.mat", "NASASSH-linear.mat", "NASASSH-Tmidmonth-mean-linear.mat"]
                save(fullfile(t.Folder, file), 'sshs', 'dates', 'lon', 'lat');
            end
            t.verifyError(@() ulmo.ssh.ssh2lonlatt(), 'ULMO:InputDataNotFound');
            t.verifyError(@() ulmo.ssh.ssh2lonlatt("NASASSH", TimeStep = "midmonth"), 'ULMO:InputDataNotFound');
            t.verifyEmpty(dir(fullfile(t.Folder, '*.nc')));
        end

        function cachesFullMonthsBeforeSelection(t)
            % All four January samples contribute to a request for the midpoint alone.
            starts = datetime(2020, (1:3)', 1);
            bounds = [starts, starts + calmonths(1)];
            midpoints = mean(bounds, 2);
            limits = midpoints([1 1]);
            args = {'TimeStep', 'midmonth', 'BeQuiet', true};
            [grid, ~, time, ~, ~, timeInfo] = ulmo.ssh.ssh2lonlatt("NASASSH", limits, args{:});
            january = mean(t.Values(:, :, 2:5), 3, 'omitmissing');
            t.verifyEqual(grid, january);
            t.verifyEqual(time, midpoints(1));
            t.verifyEqual(timeInfo.timeBound, bounds(1, :).');
            t.verifyTrue(timeInfo.isTimeMean);
            cache = fullfile(t.Folder, 'NASASSH-Tmidmonth.nc');
            [savedTime, savedBounds] = ulmo.nc.readTimeCoordinate(cache);
            t.verifyEqual(savedTime, midpoints);
            t.verifyEqual(savedBounds, bounds);
            t.verifyEqual(ncinfo(cache, 'ssh').Datatype, 'double');
            t.verifyFalse(ulmo.nc.hasVariables(cache, "ssh_std"));
            t.verifyEqual(ncreadatt(cache, 'ssh', 'cell_methods'), 'time: mean');
            t.verifyNotEmpty(ncreadatt(cache, '/', 'date_created'));

            delete(t.Source);
            [allMonths, ~, time, x, y] = ulmo.ssh.ssh2lonlatt("NASASSH", args{:});
            t.verifyEqual(time, midpoints.');
            t.verifyEqual(allMonths, cat(3, january, t.Values(:, :, 6), nan(2, 3)));
            t.verifyClass(x, 'single');
            t.verifyClass(y, 'single');
            limits = [datenum(midpoints(3)), Inf]; %#ok<DATNM>
            [march, ~, time, ~, ~, timeInfo] = ulmo.ssh.ssh2lonlatt("NASASSH", limits, args{:});
            t.verifyEqual(time, midpoints(3));
            t.verifyEqual(timeInfo.timeBound, bounds(3, :).');
            t.verifyTrue(timeInfo.isTimeMean);
            t.verifyTrue(all(isnan(march), 'all'));
            t.verifyError(@() ulmo.ssh.ssh2lonlatt("NASASSH", datetime(2021, 1, [1 2]), args{:}), ...
                'ULMO:selectTimeRange:EmptyTimeSelection');
        end

        function distinguishesFixedStepMeansAndInterpolation(t)
            % A two-week mean and a two-week interpolant use different epochs and caches.
            args = {'NASASSH', 'TimeStep', days(14), 'BeQuiet', true};
            [samples, ~, sampleTime, ~, ~, sampleInfo] = ulmo.ssh.ssh2lonlatt(args{:});
            [means, ~, meanTime, ~, ~, meanInfo] = ulmo.ssh.ssh2lonlatt(args{:}, Interpolation = "mean");
            t.verifyEqual(sampleTime(1), t.Time(1));
            t.verifyEqual(sampleInfo.timeBound, NaT(2, 0));
            t.verifyFalse(sampleInfo.isTimeMean);
            t.verifyEqual(samples(:, :, 1), t.Values(:, :, 1));
            t.verifyEqual(meanTime(1), t.Time(1) + days(7));
            t.verifyEqual(meanInfo.timeBound, [sampleTime; sampleTime + days(14)]);
            t.verifyTrue(meanInfo.isTimeMean);
            t.verifyEqual(means(:, :, 1), mean(t.Values(:, :, 1:2), 3, 'omitmissing'));
            delete(t.Source);
            % Numeric days and the equivalent duration share each cache.
            [cached, ~, ~, ~, ~, cachedInfo] = ulmo.ssh.ssh2lonlatt("NASASSH", TimeStep = 14, BeQuiet = true);
            t.verifyEqual(cached, samples);
            t.verifyEqual(cachedInfo, sampleInfo);
            [cached, ~, ~, ~, ~, cachedInfo] = ulmo.ssh.ssh2lonlatt("NASASSH", ...
                TimeStep = 14, Interpolation = "mean", BeQuiet = true);
            t.verifyEqual(cached, means);
            t.verifyEqual(cachedInfo, meanInfo);
        end

        function selectsWholeMonthsByMidpoint(t)
            % A request for the January midpoint includes samples on both sides.
            midpoint = datetime(2020, 1, 16, 12, 0, 0);
            args = {'TimeStep', 'midmonth', 'SaveData', false, 'BeQuiet', true};
            [grid, ~, time] = ulmo.ssh.ssh2lonlatt("NASASSH", [midpoint midpoint], args{:});
            t.verifyEqual(time, midpoint);
            t.verifyEqual(grid, mean(t.Values(:, :, 2:5), 3, 'omitmissing'));

            t.verifyError(@() ulmo.ssh.ssh2lonlatt("NASASSH", midpoint + days([1 2]), args{:}), ...
                'ULMO:selectTimeRange:EmptyTimeSelection');
            t.verifyEqual({dir(fullfile(t.Folder, '*.nc')).name}, {'NASASSH.nc'});
        end

        function keepsFixedStepOriginAndLastWindow(t)
            % Both limits are midpoints. The first window starts before the request.
            limits = t.Time(1) + days([21 35]);
            args = {'TimeStep', days(14), 'Interpolation', 'mean', 'SaveData', false, 'BeQuiet', true};
            [grid, ~, time] = ulmo.ssh.ssh2lonlatt("NASASSH", limits, args{:});
            t.verifyEqual(time, limits);
            t.verifyEqual(grid, cat(3, mean(t.Values(:, :, 3:4), 3), mean(t.Values(:, :, 5:6), 3)));

            % A final window starts on the last sample and ends beyond the native span.
            last = t.Time(end) + days(7);
            [grid, ~, time, ~, ~, timeInfo] = ulmo.ssh.ssh2lonlatt("NASASSH", [last last], args{:});
            t.verifyEqual(time, last);
            t.verifyEqual(timeInfo.timeBound, [t.Time(end); t.Time(end) + days(14)]);
            t.verifyTrue(timeInfo.isTimeMean);
            t.verifyEqual(grid, t.Values(:, :, end));
        end

        function preservesGraceOverlapAndGap(t)
            % The two solutions share 3 February. The missing March window
            % extends from the end of the second solution to the start of April's.
            folder = fullfile(getenv('ORIGINALGRACEDATA'), 'RL06', 'CSR');
            mkdir(folder);
            windows = ["20200106.0000 20200210.0000"; "20200203.0000 20200224.0000"; ...
                "20200404.0000 20200501.0000"];
            for iWindow = 1:numel(windows)
                writelines(["# End of YAML header"; "GRCOF2 0 0 1 0 0 0 " + windows(iWindow) + " 0"], ...
                    fullfile(folder, "GSM-2_" + iWindow + "_BA01_0600"));
            end
            bounds = [datetime(2020, 1, 6), datetime(2020, 2, 10); ...
                datetime(2020, 2, 3), datetime(2020, 2, 24); ...
                datetime(2020, 2, 24), datetime(2020, 4, 4)];
            midpoints = mean(bounds, 2);
            args = {'TimeStep', 'GRACE', 'SaveData', false, 'BeQuiet', true};
            [grid, ~, time, ~, ~, timeInfo] = ulmo.ssh.ssh2lonlatt("NASASSH", midpoints([1 3]), args{:});
            t.verifyEqual(time, midpoints.');
            t.verifyEqual(timeInfo.timeBound, bounds.');
            t.verifyTrue(timeInfo.isTimeMean);
            t.verifyEqual(grid, ulmo.time.averageTemporal(t.Time, t.Values, bounds));
            [grid, ~, time, ~, ~, timeInfo] = ulmo.ssh.ssh2lonlatt("NASASSH", midpoints([3 3]), args{:});
            t.verifyEqual(time, midpoints(3));
            t.verifyEqual(timeInfo.timeBound, bounds(3, :).');
            t.verifyTrue(timeInfo.isTimeMean);
            t.verifyTrue(all(isnan(grid), 'all'));
        end

        function averagesBeforeInterpolating(t)
            % At (60, 0), one corner has three January samples and the others have four.
            [grid, ~, ~, x, y] = ulmo.ssh.ssh2lonlatt("NASASSH", MeshSize = 30, LonOrigin = 180, ...
                TimeStep = "midmonth", SaveData = false, BeQuiet = true);
            t.verifyClass(grid, 'double');
            january = mean(t.Values(:, 1:2, 2:5), 3, 'omitmissing');
            t.verifyEqual(grid(y == 0, x == 60, 1), mean(january, 'all'));
            t.verifyEqual({dir(fullfile(t.Folder, '*.nc')).name}, {'NASASSH.nc'});
        end

        function usesGraceWindowsAndCentralTimestamps(t)
            % The source windows overlap. Only the three centres in [6 Jan, 27 Jan) count.
            folder = fullfile(getenv('ORIGINALGRACEDATA'), 'RL06', 'CSR');
            mkdir(folder);
            writelines(["# End of YAML header"; ...
                "GRCOF2 0 0 1 0 0 0 20200106.0000 20200127.0000 0"], ...
                fullfile(folder, 'GSM-2_test_BA01_0600'));
            [grid, ~, time] = ulmo.ssh.ssh2lonlatt("NASASSH", datetime(2020, 1, [16 17]), ...
                TimeStep = "GRACE", BeQuiet = true);
            t.verifyEqual(time, datetime(2020, 1, 16, 12, 0, 0));
            t.verifyEqual(grid, mean(t.Values(:, :, 2:4), 3, 'omitmissing'));

            % The same four native means contribute to the interpolated midpoint.
            [resampled, ~, ~, x, y] = ulmo.ssh.ssh2lonlatt("NASASSH", [time time], ...
                TimeStep = "GRACE", MeshSize = 30, SaveData = false, BeQuiet = true);
            t.verifyEqual(resampled(y == 0, x == 60), mean(grid(:, 1:2), 'all'));
        end

        function selectsUnsavedOutputAfterAveragingAllMonths(t)
            % January and February each require one read. March has no samples.
            fixtures = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fixtures));
            reads = recordNcReads(t);
            midpoint = datetime(2020, 1, 16, 12, 0, 0);
            [grid, ~, time, x, y] = ulmo.ssh.ssh2lonlatt("NASASSH", [midpoint midpoint], TimeStep = "midmonth", ...
                MeshSize = 30, SaveData = false, BeQuiet = true);
            t.verifyEqual(time, midpoint);
            t.verifySize(grid, [7 13]);
            january = mean(t.Values(:, 1:2, 2:5), 3, 'omitmissing');
            t.verifyEqual(grid(y == 0, x == 60), mean(january, 'all'));
            t.verifyEqual(nnz(reads.names() == "ssh"), 2);
        end

        function refreshesOnlyTheRequestedGridWhenSaving(t)
            % An unsaved refresh leaves the previous spatial result intact.
            args = {'TimeStep', 'midmonth', 'MeshSize', 30, 'BeQuiet', true};
            midpoint = datetime(2020, 1, 16, 12, 0, 0);
            limits = [midpoint midpoint];
            original = ulmo.ssh.ssh2lonlatt("NASASSH", limits, args{:});
            spatial = fullfile(t.Folder, 'NASASSH-Tmidmonth-H30O180_linear.nc');
            before = ulmo.nc.readCreationTime(spatial);
            ncwrite(t.Source, 'ssh', t.Values + 10);
            refreshed = ulmo.ssh.ssh2lonlatt("NASASSH", limits, args{:}, ForceNew = true, SaveData = false);
            t.verifyEqual(refreshed, original + 10, 'AbsTol', 1e-12);
            t.verifyEqual(ulmo.ssh.ssh2lonlatt("NASASSH", limits, args{:}, SaveData = false), original);
            t.verifyEqual(ulmo.nc.readCreationTime(spatial), before);

            % A successful refresh updates the cache even when the range misses every midpoint.
            t.verifyError(@() ulmo.ssh.ssh2lonlatt("NASASSH", limits + days(1), args{:}, ForceNew = true), ...
                'ULMO:selectTimeRange:EmptyTimeSelection');
            t.verifyEqual(ulmo.ssh.ssh2lonlatt("NASASSH", limits, args{:}), refreshed);
            t.verifyEqual(ncread(spatial, 'ssh', [1 1 1], [7 13 1]), refreshed);
            t.verifyNumElements(dir(fullfile(t.Folder, '*.nc')), 2);
        end

        function preservesCachedGridOnAveragingFailure(t)
            % Fail in the second field after the SSH averages have been written.
            args = {'NASASSH', 'TimeStep', 'midmonth', 'MeshSize', 30, 'BeQuiet', true};
            original = ulmo.ssh.ssh2lonlatt(args{:});
            spatial = fullfile(t.Folder, 'NASASSH-Tmidmonth-H30O180_linear.nc');
            before = ulmo.nc.readCreationTime(spatial);
            ncwrite(t.Source, 'ssh', t.Values + 10);
            ulmo.nc.writeVariable(t.Source, 'ssh_std', ones(2, 3, 2), Dimensions = {'lat', 'lon', 'sample'});
            t.verifyError(@() ulmo.ssh.ssh2lonlatt(args{:}, ForceNew = true), 'ULMO:Epochs:DimensionMismatch');
            t.verifyEqual(ulmo.nc.readCreationTime(spatial), before);
            t.verifyEqual(ulmo.ssh.ssh2lonlatt(args{:}), original);
            t.verifyNumElements(dir(fullfile(t.Folder, '*.nc')), 2);
        end

        function rebuildsIncompleteGridAndHonoursRefreshOptions(t)
            % A missing variable triggers a rebuild. An unsaved refresh leaves the cache intact.
            cache = fullfile(t.Folder, 'NASASSH-H60O180_linear.nc');
            ulmo.nc.writeTimeCoordinate(cache, t.Time);
            args = {'NASASSH', 'MeshSize', 60, 'BeQuiet', true};
            original = ulmo.ssh.ssh2lonlatt(args{:});
            t.verifyEqual(ncread(cache, 'ssh'), original);
            ncwrite(t.Source, 'ssh', t.Values + 10);
            refreshed = ulmo.ssh.ssh2lonlatt(args{:}, ForceNew = true, SaveData = false);
            t.verifyEqual(refreshed, original + 10);
            t.verifyEqual(ulmo.ssh.ssh2lonlatt(args{:}), original);
            t.verifyEqual(ulmo.ssh.ssh2lonlatt(args{:}, ForceNew = true), refreshed);
            t.verifyEqual(ncread(cache, 'ssh'), refreshed);
        end
    end
end

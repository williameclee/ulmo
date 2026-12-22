%% NCREADERSTEST - Checks netCDF time and harmonic reads with only the ULMO toolbox.
%
% Created by
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

classdef ncReadersTest < matlab.unittest.TestCase

    properties
        File
    end

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'tests', 'fixtures')));
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.File = fullfile(tmp.Folder, 'time.nc');
        end

    end

    methods (Test)

        function readsLegacySecondsUntilDateCreatedIsPresent(testCase)
            path = testCase.File;
            ulmo.nc.writeVariable(path, 'creation_time', 946684800.25, ...
                Attributes = {'units', 'seconds since 1970-01-01 00:00:00 UTC'});
            testCase.verifyEqual(ulmo.nc.readCreationTime(path), ...
                datetime(2000, 1, 1, 0, 0, 0, 250, 'TimeZone', 'UTC'));

            ncwriteatt(path, '/', 'date_created', '2024-02-29T23:59:58.427Z');
            created = ulmo.nc.readCreationTime(path);
            testCase.verifyEqual(created.TimeZone, 'UTC');
            testCase.verifyEqual(created, datetime(2024, 2, 29, 23, 59, 58, 427, 'TimeZone', 'UTC'));
        end

        function rejectsInvalidTimestampsWithoutFallingBack(testCase)
            path = testCase.File;
            ulmo.nc.writeVariable(path, 'creation_time', NaN);
            testCase.verifyError(@() ulmo.nc.readCreationTime(path), ...
                'ULMO:readCreationTime:InvalidCreationTime');
            ncwrite(path, 'creation_time', 0);
            for value = {123, 'invalid', '2023-02-29T12:00:00.000Z', 'NaT'}
                ncwriteatt(path, '/', 'date_created', value{1});
                testCase.verifyError(@() ulmo.nc.readCreationTime(path), ...
                    'ULMO:readCreationTime:InvalidDateCreated');
            end
        end

        function usesFileCreationTimeWhenMetadataIsAbsent(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(fileparts(testCase.File)));
            before = datetime('now', 'TimeZone', 'UTC');
            nccreate('time.nc', 'time');
            after = datetime('now', 'TimeZone', 'UTC');
            % Backdating a file can also change its creation time on macOS.
            file = java.io.File(testCase.File);
            testCase.assertTrue(file.setLastModified(int64(1000 * posixtime(after + days(1)))));
            created = ulmo.nc.readCreationTime('time.nc');
            testCase.verifyEqual(created.TimeZone, 'UTC');
            testCase.verifyGreaterThanOrEqual(created, dateshift(before, 'start', 'second'));
            testCase.verifyLessThanOrEqual(created, after);
        end

        function selectsTimesAndDegreesIndependently(testCase)
            path = testCase.File;
            ulmo.nc.writeTimeCoordinate(path, datetime(2000, 1, (1:5).'));
            ulmo.nc.writeShCoordinate(path, 2);
            values = reshape(1:45, 9, 5);
            values(3, 2) = NaN;
            ulmo.nc.writeShmodeVariable(path, 'gsm_stokes', values, ...
                LongName = 'GSM Stokes coefficients', Units = '1');

            testCase.verifyEqual(ulmo.nc.readShmodeVariable(path, 'gsm_stokes'), values);
            testCase.verifyEqual(ulmo.nc.readShmodeVariable(path, 'gsm_stokes', Lmax = 1), values(1:4, :));
            testCase.verifyEqual(ulmo.nc.readShmodeVariable(path, 'gsm_stokes', TimeSlice = [2, Inf]), values(:, 2:end));
            testCase.verifyEqual(ulmo.nc.readShmodeVariable(path, 'gsm_stokes', ...
                TimeSlice = [2, 3], Lmax = 1), values(1:4, 2:4));
            testCase.verifyEqual(ulmo.nc.readShmodeVariable(path, 'gsm_stokes', ...
                Lmax = 60, TimeSlice = [5, 1]), values(:, 5));
            testCase.verifyEqual(ulmo.nc.readShmodeVariable(path, 'gsm_stokes', ...
                TimeSlice = [2, Inf], Lmax = 0), values(1, 2:end));
            testCase.verifySize(ulmo.nc.readShmodeVariable(path, 'gsm_stokes', ...
                TimeSlice = [1, 0], Lmax = 1), [4, 0]);
        end

        function signedOrderReadRequestsOnlyTheSelectedSlab(testCase)
            path = testCase.File;
            ulmo.nc.writeTimeCoordinate(path, datetime(2000, 1, (1:3).'));
            ulmo.nc.writeShCoordinate(path, 2);
            ulmo.nc.writeShmodeVariable(path, 'gsm_stokes', ones(9, 3), ...
                LongName = 'GSM Stokes coefficients', Units = '1');
            reads = recordNcReads(testCase);
            ulmo.nc.readShmodeVariable(path, 'gsm_stokes', TimeSlice = [1, 0]);
            testCase.verifyEmpty(reads.names());
            ulmo.nc.readShmodeVariable(path, 'gsm_stokes', TimeSlice = [2, 1], Lmax = 1);
            testCase.verifyEqual(reads.names(), "gsm_stokes");
            reads.verifySlab("gsm_stokes", [1, 2], [4, 1]);
        end

        function rejectsInvalidTimeSlices(testCase)
            ulmo.nc.writeTimeCoordinate(testCase.File, datetime(2000, 1, 1));
            for slice = {[], 2, [1, 2, 3], [0, 1], [1.5, 1], [Inf, 1], [1, -1], [1, 1.5], [1, NaN]}
                testCase.verifyError(@() ulmo.nc.readShmodeVariable(testCase.File, 'gsm_stokes', ...
                    TimeSlice = slice{1}), 'ULMO:readShmodeVariable:InvalidTimeSlice');
            end
        end

        function ordersSelectedModesWithTimeFirstOrLast(testCase)
            path = testCase.File;
            ulmo.nc.writeTimeCoordinate(path, datetime(2000, 1, (1:3).'));
            ulmo.nc.writeShCoordinate(path, 2);
            values = reshape(1:27, 9, 3);
            values(4, 2) = NaN;
            ulmo.nc.writeShmodeVariable(path, 'gsm_stokes', values);

            for count = 0:2
                expected = values(1:4, 2:1 + count);
                testCase.verifyEqual(ulmo.nc.readShmodeVariable(path, 'gsm_stokes', ...
                    TimeSlice = [2, count], Lmax = 1, ShFormat = "mode", DimensionOrder = "timelast"), expected);
                testCase.verifyEqual(ulmo.nc.readShmodeVariable(path, 'gsm_stokes', ...
                    TimeSlice = [2, count], Lmax = 1, DimensionOrder = "timefirst"), expected.');
            end
        end

        function readsDegreeZeroAtOneTime(testCase)
            ulmo.nc.writeTimeCoordinate(testCase.File, datetime(2000, 1, 1));
            ulmo.nc.writeShCoordinate(testCase.File, 0);
            ulmo.nc.writeShmodeVariable(testCase.File, 'gsm_stokes', 1, ...
                LongName = 'GSM Stokes coefficients', Units = '1');
            testCase.verifyEqual(ulmo.nc.readShmodeVariable(testCase.File, 'gsm_stokes', ...
                TimeSlice = [1, 1], Lmax = []), 1);
        end

        function readsFractionalTimesWithOptionalUtcSuffix(testCase)
            time = datetime(2000, 1, 1) + seconds([-0.5; 0; 1.25]);
            ulmo.nc.writeTimeCoordinate(testCase.File, time);
            [actual, bounds] = ulmo.nc.readTimeCoordinate(testCase.File);
            testCase.verifyEqual(actual, time);
            testCase.verifyEqual(bounds, NaT(0, 2));
            ncwriteatt(testCase.File, 'time', 'units', 'seconds since 2000-01-01 00:00:00 UTC');
            testCase.verifyEqual(ulmo.nc.readTimeCoordinate(testCase.File), time);
        end

        function readsAllBoundsAndSelectedEpochs(testCase)
            bounds = datetime(2000, 1, 1) + seconds([-10 0; 0 5; 10 25]);
            time = mean(bounds, 2);
            ulmo.nc.writeTimeCoordinate(testCase.File, time, bounds);
            [actual, actualBounds] = ulmo.nc.readTimeCoordinate(testCase.File);
            testCase.verifyEqual(actual, time);
            testCase.verifyEqual(actualBounds, bounds);
            testCase.verifyEqual(ulmo.nc.readTimeBound(testCase.File, 2, 2), bounds(2:3, :));
            testCase.verifyEqual(ulmo.nc.readTimeBound(testCase.File, 3, 1), bounds(3, :));
        end

        function readsOnlyRequestedTimeValuesAndBounds(testCase)
            path = testCase.File;
            dates = datetime(2003, 1, 1) + days((0:2)');
            bounds = [dates - hours(12), dates + hours(12)];
            ulmo.nc.writeTimeCoordinate(path, dates, bounds);
            ncwriteatt(path, 'time', 'units', 'seconds since 2000-01-01 00:00:00 UTC');
            reads = recordNcReads(testCase);
            testCase.verifyEqual(ulmo.nc.readTimeCoordinate(path), dates);
            testCase.verifyEqual(ulmo.nc.readTimeBound(path, 2, 1), bounds(2, :));
            testCase.verifyEqual(reads.names(), ["time", "time_bounds"]);
            reads.verifySlab('time_bounds', [1, 2], [2, 1]);
        end

        function convertsOneZonedEpochToUnzonedUtc(testCase)
            start = datetime(2000, 1, 1, 8, 0, 0, 'TimeZone', 'Asia/Taipei');
            ulmo.nc.writeTimeCoordinate(testCase.File, start + hours(1), [start, start + hours(2)]);
            [time, bounds] = ulmo.nc.readTimeCoordinate(testCase.File);
            origin = datetime(2000, 1, 1);
            testCase.verifyEqual(time, origin + hours(1));
            testCase.verifyEqual(bounds, origin + hours([0 2]));
        end

        function rejectsInvalidTimestampsAndUnits(testCase)
            ulmo.nc.writeTimeCoordinate(testCase.File, datetime(2000, 1, 1) + seconds([0; 1]));
            read = @() ulmo.nc.readTimeCoordinate(testCase.File);
            for offsets = [0 1 0 0; 0 0 NaN Inf]
                ncwrite(testCase.File, 'time', offsets);
                testCase.verifyError(read, 'ULMO:readTimeCoordinate:InvalidTime');
            end
            ncwrite(testCase.File, 'time', [0; 1]);
            ncwriteatt(testCase.File, 'time', 'units', 'days since 2000-01-01 00:00:00');
            testCase.verifyError(read, 'ULMO:readTimeCoordinate:InvalidTime');
        end

    end

end

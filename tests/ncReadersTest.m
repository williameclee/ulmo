%% NCREADERSTEST - Checks netCDF timestamps and epoch bounds with only the ULMO toolbox.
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
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.File = fullfile(tmp.Folder, 'time.nc');
        end

    end

    methods (Test)

        function readsFractionalTimesWithOptionalUtcSuffix(testCase)
            time = datetime(2000, 1, 1) + seconds([-0.5; 0; 1.25]);
            ulmo.nc.writeTimeAxis(testCase.File, time);
            [actual, bounds] = ulmo.nc.readTimeAxis(testCase.File);
            testCase.verifyEqual(actual, time);
            testCase.verifyEqual(bounds, NaT(0, 2));
            ncwriteatt(testCase.File, 'time', 'units', 'seconds since 2000-01-01 00:00:00 UTC');
            testCase.verifyEqual(ulmo.nc.readTimeAxis(testCase.File), time);
        end

        function readsAllBoundsAndSelectedEpochs(testCase)
            bounds = datetime(2000, 1, 1) + seconds([-10 0; 0 5; 10 25]);
            time = mean(bounds, 2);
            ulmo.nc.writeTimeAxis(testCase.File, time, bounds);
            [actual, actualBounds] = ulmo.nc.readTimeAxis(testCase.File);
            testCase.verifyEqual(actual, time);
            testCase.verifyEqual(actualBounds, bounds);
            testCase.verifyEqual(ulmo.nc.readTimeBounds(testCase.File, 2, 2), bounds(2:3, :));
            testCase.verifyEqual(ulmo.nc.readTimeBounds(testCase.File, 3, 1), bounds(3, :));
        end

        function convertsOneZonedEpochToUnzonedUtc(testCase)
            start = datetime(2000, 1, 1, 8, 0, 0, 'TimeZone', 'Asia/Taipei');
            ulmo.nc.writeTimeAxis(testCase.File, start + hours(1), [start, start + hours(2)]);
            [time, bounds] = ulmo.nc.readTimeAxis(testCase.File);
            origin = datetime(2000, 1, 1);
            testCase.verifyEqual(time, origin + hours(1));
            testCase.verifyEqual(bounds, origin + hours([0 2]));
        end

        function rejectsInvalidTimestampsAndUnits(testCase)
            ulmo.nc.writeTimeAxis(testCase.File, datetime(2000, 1, 1) + seconds([0; 1]));
            read = @() ulmo.nc.readTimeAxis(testCase.File);
            for offsets = [0 1 0 0; 0 0 NaN Inf]
                ncwrite(testCase.File, 'time', offsets);
                testCase.verifyError(read, 'ULMO:readshnc:InvalidTime');
            end
            ncwrite(testCase.File, 'time', [0; 1]);
            ncwriteatt(testCase.File, 'time', 'units', 'days since 2000-01-01 00:00:00');
            testCase.verifyError(read, 'ULMO:readshnc:InvalidTime');
        end

    end

end

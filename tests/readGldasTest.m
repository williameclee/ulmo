%% READGLDASTEST - Checks monthly epochs, coordinates and surface load on the native Noah grid.

classdef readGldasTest < matlab.unittest.TestCase

    properties
        File
    end

    properties (Constant)
        Fields = ["SoilMoi0_10cm_inst", "SoilMoi10_40cm_inst", "SoilMoi40_100cm_inst", ...
            "SoilMoi100_200cm_inst", "CanopInt_inst", "SWE_inst"]
    end

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            toolbox = fullfile(root, 'toolbox');
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(toolbox));
            folder = fullfile(toolbox, '+ulmo', '+hydrology', 'private');
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(folder));
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.File = fullfile(fixture.Folder, "GLDAS_NOAH10_M.A200401.021.nc4");
        end

    end

    methods (Test)

        function sortsEpochsAndComponentsTogether(testCase)
            testCase.writeMonth();
            feb = replace(testCase.File, "200401", "200402");
            copyfile(testCase.File, feb);
            setMonth(feb, datetime(2004, 2, 1));
            ncwrite(feb, 'SoilMoi0_10cm_inst', single(2^24), [317, 12, 1]);
            files = [feb; testCase.File];

            ncwriteatt(feb, 'time', 'calendar', 'standard');
            [total, bounds, times, lon, lat] = readGldas(files);
            testCase.verifyEqual(bounds, [datetime(2004, 1, 1), datetime(2004, 2, 1); ...
                datetime(2004, 2, 1), datetime(2004, 3, 1)]);
            testCase.verifyEqual(times, [datetime(2004, 1, 16, 12, 0, 0); datetime(2004, 2, 15, 12, 0, 0)]);
            testCase.verifyClass(total, 'double');
            testCase.verifySize(total, [360, 150, 2]);
            testCase.verifyEqual(lon, (-179.5:179.5).');
            testCase.verifyEqual(lat, -59.5:89.5);

            % The other three soil layers must survive addition to 2^24.
            soil = 15 * ones(360, 150, 2);
            soil(317, 12, 2) = 2^24 + 14;
            testCase.verifyEqual(readGldas(files, "soil"), soil);
            testCase.verifyEqual(readGldas(files, "canopy"), 16 * ones(size(soil)));
            testCase.verifyEqual(readGldas(files, "snow"), 32 * ones(size(soil)));
            testCase.verifyEqual(total, soil + 48);
        end

        function preservesCalendarIntervalsAcrossGap(testCase)
            testCase.writeMonth();
            mar = replace(testCase.File, "200401", "200403");
            copyfile(testCase.File, mar);
            setMonth(mar, datetime(2004, 3, 1));

            [~, bounds, times] = readGldas([mar; testCase.File]);
            testCase.verifyEqual(bounds, [datetime(2004, 1, 1), datetime(2004, 2, 1); ...
                datetime(2004, 3, 1), datetime(2004, 4, 1)]);
            testCase.verifyEqual(times, [datetime(2004, 1, 16, 12, 0, 0); datetime(2004, 3, 16, 12, 0, 0)]);
        end

        function usesBoundsNamedByTimeCoordinate(testCase)
            testCase.writeMonth();
            nccreate(testCase.File, 'epoch', Dimensions = {'bnds', 2, 'time', 1});
            ncwriteatt(testCase.File, 'time', 'bounds', 'epoch');
            ncwrite(testCase.File, 'epoch', [1127; 1155]);
            ncwrite(testCase.File, 'time', 1127);
            [~, bounds, times] = readGldas(testCase.File);
            testCase.verifyEqual(bounds, [datetime(2003, 2, 1), datetime(2003, 3, 1)]);
            testCase.verifyEqual(times, datetime(2003, 2, 15));
        end

        function rejectsDuplicateEpochsBeforeReadingFields(testCase)
            testCase.writeMonth("omitSnow");
            other = replace(testCase.File, "200401", "200402");
            copyfile(testCase.File, other);
            testCase.verifyError(@() readGldas([testCase.File; other]), 'ULMO:readGldas:DuplicateMonth');
        end

        function rejectsPartialMonth(testCase)
            testCase.writeMonth();
            ncwrite(testCase.File, 'time_bnds', [1461; 1491]);
            testCase.verifyError(@() readGldas(testCase.File), 'ULMO:readGldas:TimeBounds');
        end

        function rejectsTimeAtExclusiveEnd(testCase)
            testCase.writeMonth();
            ncwrite(testCase.File, 'time', 1492);
            testCase.verifyError(@() readGldas(testCase.File), 'ULMO:readGldas:TimeBounds');
        end

        function rejectsUnsupportedTimeUnits(testCase)
            testCase.writeMonth();
            ncwriteatt(testCase.File, 'time', 'units', 'hours since 2000-01-01 00:00:00');
            testCase.verifyError(@() readGldas(testCase.File), 'ULMO:readGldas:TimeUnits');
        end

        function rejectsUnsupportedCalendar(testCase)
            testCase.writeMonth();
            ncwriteatt(testCase.File, 'time', 'calendar', '360_day');
            testCase.verifyError(@() readGldas(testCase.File), 'ULMO:readGldas:TimeUnits');
        end

        function rejectsChangedCoordinatesInLaterMonth(testCase)
            testCase.writeMonth();
            feb = replace(testCase.File, "200401", "200402");
            copyfile(testCase.File, feb);
            setMonth(feb, datetime(2004, 2, 1));
            ncwrite(feb, 'lon', 0.25, 181);
            testCase.verifyError(@() readGldas([feb; testCase.File]), 'ULMO:readGldas:Grid');
        end

        function preservesFillAndMissingValues(testCase)
            testCase.writeMonth();
            for name = testCase.Fields
                ncwriteatt(testCase.File, name, 'missing_value', single(-7777));
                ncwrite(testCase.File, name, single([-9999; -7777]), [4, 9, 1]);
            end

            total = readGldas(testCase.File);
            expected = 63 * ones(360, 150);
            expected(4:5, 9) = NaN;
            testCase.verifyEqual(total, expected);
            testCase.verifyEqual(isnan(readGldas(testCase.File, "snow")), isnan(expected));
        end

        function preservesBothMissingMarkersInPackedData(testCase)
            testCase.writeMonth();
            for name = testCase.Fields
                ncwriteatt(testCase.File, name, 'missing_value', single(-7777));
                ncwrite(testCase.File, name, single([-9999; -7777]), [2, 3, 1]);
            end
            ncwriteatt(testCase.File, 'SWE_inst', 'scale_factor', 0.5);
            ncwriteatt(testCase.File, 'SWE_inst', 'add_offset', 4);
            expected = 20 * ones(360, 150);
            expected(2:3, 3) = NaN;
            testCase.verifyEqual(readGldas(testCase.File, "snow"), expected);
        end

        function rejectsShiftedLongitude(testCase)
            testCase.writeMonth();
            ncwrite(testCase.File, 'lon', (0:359).');
            testCase.verifyError(@() readGldas(testCase.File), 'ULMO:readGldas:Grid');
        end

        function rejectsReversedLatitude(testCase)
            testCase.writeMonth();
            ncwrite(testCase.File, 'lat', (89.5:-1:-59.5).');
            testCase.verifyError(@() readGldas(testCase.File), 'ULMO:readGldas:Grid');
        end

        function rejectsMissingUnselectedField(testCase)
            testCase.writeMonth("omitSnow");
            testCase.verifyError(@() readGldas(testCase.File, "soil"), ...
                'ULMO:readGldas:MissingVariable');
        end

        function rejectsWrongDimensionOrder(testCase)
            testCase.writeMonth("swapAxes");
            testCase.verifyError(@() readGldas(testCase.File), 'ULMO:readGldas:Dimensions');
        end

        function rejectsMultipleTimeSteps(testCase)
            testCase.writeMonth("twoTimes");
            testCase.verifyError(@() readGldas(testCase.File), 'ULMO:readGldas:Dimensions');
        end

        function rejectsIncorrectUnitsOnUnselectedField(testCase)
            testCase.writeMonth();
            ncwriteatt(testCase.File, 'SWE_inst', 'units', 'm');
            testCase.verifyError(@() readGldas(testCase.File, "canopy"), ...
                'ULMO:readGldas:Unit');
        end

        function rejectsDifferentMaskOnUnselectedField(testCase)
            testCase.writeMonth();
            ncwrite(testCase.File, 'SWE_inst', single(-9999), [5, 7, 1]);
            testCase.verifyError(@() readGldas(testCase.File, "soil"), ...
                'ULMO:readGldas:Mask');
        end

        function rejectsMaskChangeBetweenMonths(testCase)
            testCase.writeMonth();
            feb = replace(testCase.File, "200401", "200402");
            copyfile(testCase.File, feb);
            setMonth(feb, datetime(2004, 2, 1));
            for name = testCase.Fields
                ncwrite(feb, name, single(-9999), [5, 7, 1]);
            end
            testCase.verifyError(@() readGldas([testCase.File; feb]), 'ULMO:readGldas:Mask');
        end

        function rejectsInfiniteValues(testCase)
            testCase.writeMonth();
            ncwrite(testCase.File, 'CanopInt_inst', single(Inf), [1, 1, 1]);
            testCase.verifyError(@() readGldas(testCase.File), 'ULMO:readGldas:InvalidValues');
        end

        function rejectsAllMissingValues(testCase)
            testCase.writeMonth();
            ncwrite(testCase.File, testCase.Fields(1), -9999 * ones(360, 150, 'single'));
            testCase.verifyError(@() readGldas(testCase.File), 'ULMO:readGldas:InvalidValues');
        end

    end

    methods (Access = private)

        function writeMonth(testCase, variant)
            if nargin < 2
                variant = "native";
            end
            path = testCase.File;
            nccreate(path, 'lon', Dimensions = {'lon', 360}, Format = 'netcdf4');
            ncwrite(path, 'lon', (-179.5:179.5).');
            nccreate(path, 'lat', Dimensions = {'lat', 150});
            ncwrite(path, 'lat', (-59.5:89.5).');
            nTimes = 1 + (variant == "twoTimes");
            nccreate(path, 'time', Dimensions = {'time', nTimes});
            ncwriteatt(path, 'time', 'units', 'days since 2000-01-01 00:00:00');
            ncwriteatt(path, 'time', 'bounds', 'time_bnds');
            nccreate(path, 'time_bnds', Dimensions = {'bnds', 2, 'time', nTimes});
            setMonth(path, datetime(2004, 1, 1));
            for iField = 1:numel(testCase.Fields)
                name = testCase.Fields(iField);
                if name == "SWE_inst" && variant == "omitSnow"
                    continue
                end
                dims = {'lon', 360, 'lat', 150, 'time', nTimes};
                if name == "SWE_inst" && variant == "swapAxes"
                    dims = {'lat', 150, 'lon', 360, 'time', 1};
                end
                nccreate(path, name, Dimensions = dims, Datatype = 'single', FillValue = single(-9999));
                ncwriteatt(path, name, 'units', 'kg m-2');
                ncwrite(path, name, 2^(iField - 1) * ones(dims{2}, dims{4}, 'single'));
            end
        end

    end

end

function setMonth(path, monthStart)
    offsets = days([monthStart; monthStart + calmonths(1)] - datetime(2000, 1, 1));
    ncwrite(path, 'time', offsets(1));
    ncwrite(path, 'time_bnds', offsets);
end

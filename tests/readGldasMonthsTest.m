%% READGLDASMONTHSTEST - Checks surface load and the shared missing-data mask on the native Noah grid.

classdef readGldasMonthsTest < matlab.unittest.TestCase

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

        function selectsAbsoluteSurfaceLoadInFileOrder(testCase)
            testCase.writeMonth();
            feb = replace(testCase.File, "200401", "200402");
            copyfile(testCase.File, feb);
            ncwrite(feb, 'SoilMoi0_10cm_inst', single(2^24), [317, 12, 1]);
            files = [feb; testCase.File];

            [total, lon, lat] = readGldasMonths(files);
            testCase.verifyClass(total, 'double');
            testCase.verifySize(total, [360, 150, 2]);
            testCase.verifyEqual(lon, (-179.5:179.5).');
            testCase.verifyEqual(lat, -59.5:89.5);

            % The other three soil layers must survive addition to 2^24.
            soil = 15 * ones(360, 150, 2);
            soil(317, 12, 1) = 2^24 + 14;
            testCase.verifyEqual(readGldasMonths(files, "soil"), soil);
            testCase.verifyEqual(readGldasMonths(files, "canopy"), 16 * ones(size(soil)));
            testCase.verifyEqual(readGldasMonths(files, "snow"), 32 * ones(size(soil)));
            testCase.verifyEqual(total, soil + 48);
        end

        function preservesFillAndMissingValues(testCase)
            testCase.writeMonth();
            for name = testCase.Fields
                ncwriteatt(testCase.File, name, 'missing_value', single(-7777));
                ncwrite(testCase.File, name, single([-9999; -7777]), [4, 9, 1]);
            end

            total = readGldasMonths(testCase.File);
            expected = 63 * ones(360, 150);
            expected(4:5, 9) = NaN;
            testCase.verifyEqual(total, expected);
            testCase.verifyEqual(isnan(readGldasMonths(testCase.File, "snow")), isnan(expected));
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
            testCase.verifyEqual(readGldasMonths(testCase.File, "snow"), expected);
        end

        function rejectsShiftedLongitude(testCase)
            testCase.writeMonth();
            ncwrite(testCase.File, 'lon', (0:359).');
            testCase.verifyError(@() readGldasMonths(testCase.File), 'ULMO:readGldasMonths:Grid');
        end

        function rejectsReversedLatitude(testCase)
            testCase.writeMonth();
            ncwrite(testCase.File, 'lat', (89.5:-1:-59.5).');
            testCase.verifyError(@() readGldasMonths(testCase.File), 'ULMO:readGldasMonths:Grid');
        end

        function rejectsMissingUnselectedField(testCase)
            testCase.writeMonth("omitSnow");
            testCase.verifyError(@() readGldasMonths(testCase.File, "soil"), ...
                'ULMO:readGldasMonths:MissingVariable');
        end

        function rejectsWrongDimensionOrder(testCase)
            testCase.writeMonth("swapAxes");
            testCase.verifyError(@() readGldasMonths(testCase.File), 'ULMO:readGldasMonths:Dimensions');
        end

        function rejectsMultipleTimeSteps(testCase)
            testCase.writeMonth("twoTimes");
            testCase.verifyError(@() readGldasMonths(testCase.File), 'ULMO:readGldasMonths:Dimensions');
        end

        function rejectsIncorrectUnitsOnUnselectedField(testCase)
            testCase.writeMonth();
            ncwriteatt(testCase.File, 'SWE_inst', 'units', 'm');
            testCase.verifyError(@() readGldasMonths(testCase.File, "canopy"), ...
                'ULMO:readGldasMonths:Unit');
        end

        function rejectsDifferentMaskOnUnselectedField(testCase)
            testCase.writeMonth();
            ncwrite(testCase.File, 'SWE_inst', single(-9999), [5, 7, 1]);
            testCase.verifyError(@() readGldasMonths(testCase.File, "soil"), ...
                'ULMO:readGldasMonths:Mask');
        end

        function rejectsMaskChangeBetweenMonths(testCase)
            testCase.writeMonth();
            feb = replace(testCase.File, "200401", "200402");
            copyfile(testCase.File, feb);
            for name = testCase.Fields
                ncwrite(feb, name, single(-9999), [5, 7, 1]);
            end
            testCase.verifyError(@() readGldasMonths([testCase.File; feb]), 'ULMO:readGldasMonths:Mask');
        end

        function rejectsInfiniteValues(testCase)
            testCase.writeMonth();
            ncwrite(testCase.File, 'CanopInt_inst', single(Inf), [1, 1, 1]);
            testCase.verifyError(@() readGldasMonths(testCase.File), 'ULMO:readGldasMonths:InvalidValues');
        end

        function rejectsAllMissingValues(testCase)
            testCase.writeMonth();
            ncwrite(testCase.File, testCase.Fields(1), -9999 * ones(360, 150, 'single'));
            testCase.verifyError(@() readGldasMonths(testCase.File), 'ULMO:readGldasMonths:InvalidValues');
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
            for iField = 1:numel(testCase.Fields)
                name = testCase.Fields(iField);
                if name == "SWE_inst" && variant == "omitSnow"
                    continue
                end
                dims = {'lon', 360, 'lat', 150, 'time', 1};
                if variant == "twoTimes"
                    dims{6} = 2;
                end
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

%% NCWRITERSTEST - Checks the shared netCDF variable and coordinate writers.
% Last modified
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

classdef ncWritersTest < matlab.unittest.TestCase
    properties
        File
    end

    properties (TestParameter)
        integerType = {'int8', 'uint8', 'int16', 'uint16', 'int32', 'uint32', 'int64', 'uint64'}
    end

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.File = fullfile(tmp.Folder, 'coordinates.nc');
        end

    end

    methods (Test)

        function distinguishesScalarsFromSingletonDimensions(testCase)
            path = testCase.File;
            ulmo.nc.writeVariable(path, 'degree', int32(0));
            ulmo.nc.writeVariable(path, 'flag', uint8(1), Dimensions = {'time'});
            testCase.verifyEmpty(ncinfo(path, 'degree').Dimensions);
            testCase.verifyEqual(ncread(path, 'degree'), int32(0));
            testCase.verifyEqual({ncinfo(path, 'flag').Dimensions.Name}, {'time'});
            testCase.verifyEqual(ncread(path, 'flag'), uint8(1));
        end

        function writesVectorsAlongAnExistingDimension(testCase)
            path = testCase.File;
            ulmo.nc.writeCoordinate(path, 'mode', 1:3);
            testCase.verifyEmpty(ncinfo(path, 'mode').Attributes);
            ulmo.nc.writeVariable(path, 'degree', int32([0 1 1]), Dimensions = {'mode'});
            ulmo.nc.writeVariable(path, 'order', int32([0; -1; 1]), Dimensions = {'mode'});
            testCase.verifyEqual(ncread(path, 'degree'), int32([0; 1; 1]));
            testCase.verifyEqual(ncread(path, 'order'), int32([0; -1; 1]));
            testCase.verifyEqual({ncinfo(path, 'degree').Dimensions.Name}, {'mode'});
        end

        function preservesSingleEpochGridAndAttributes(testCase)
            path = testCase.File;
            values = single([1 2 3; 4 5 NaN]);
            ulmo.nc.writeVariable(path, 'steric', values, Dimensions = {'lat', "lon", 'time'}, ...
                Attributes = {'units', 'm', "range", int16([0 5])});
            info = ncinfo(path, 'steric');
            testCase.verifyEqual({info.Dimensions.Name}, {'lat', 'lon', 'time'});
            testCase.verifyEqual(info.Size, [2 3 1]);
            testCase.verifyEqual(ncread(path, 'steric'), values);
            testCase.verifyEqual(ncreadatt(path, 'steric', 'units'), 'm');
            testCase.verifyEqual(ncreadatt(path, 'steric', 'range'), int16([0 5]));
        end

        function writesMapsIndividuallyOrTogether(testCase)
            % Existing spatial axes and an unwritten first map exercise indexed writes.
            path = testCase.File;
            ulmo.nc.writeCoordinate(path, 'lat', [-1, 1]);
            ulmo.nc.writeCoordinate(path, 'lon', [30, 60, 90]);
            values = reshape(1:12, [2, 3, 2]);
            args = {'Attributes', {'units', 'm'}, 'FillValue', NaN, ...
                'ChunkSize', [2, 3, 1], 'DeflateLevel', 4, 'Shuffle', true};
            ulmo.nc.createVariable(path, 'maps', 'Dimensions', {'lat', 2, "lon", 3, 'time', 2}, args{:});
            testCase.verifyEqual(ncreadatt(path, 'maps', 'units'), 'm');
            ncwrite(path, 'maps', values(:, :, 2), [1, 1, 2]);
            testCase.verifyEqual(ncread(path, 'maps'), cat(3, nan(2, 3), values(:, :, 2)));
            ncwrite(path, 'maps', values(:, :, 1), [1, 1, 1]);

            ulmo.nc.writeVariable(path, 'all_maps', values, 'Dimensions', {'lat', 'lon', 'time'}, args{:});
            for name = ["maps", "all_maps"]
                info = ncinfo(path, name);
                testCase.verifyEqual({info.Dimensions.Name}, {'lat', 'lon', 'time'});
                testCase.verifyEqual(info.Datatype, 'double');
                testCase.verifyEqual(info.ChunkSize, [2, 3, 1]);
                testCase.verifyEqual(info.DeflateLevel, 4);
                testCase.verifyTrue(info.Shuffle);
                testCase.verifyEqual(ncreadatt(path, name, 'units'), 'm');
                testCase.verifyEqual(ncread(path, name), values);
            end
        end

        function definesTypedScalarAndSingletonAxis(testCase)
            % The variable definition must not require a sample array.
            path = testCase.File;
            ulmo.nc.createVariable(path, 'id', Datatype = 'int32');
            ulmo.nc.createVariable(path, 'height', Datatype = 'single', ...
                Dimensions = {'time', 1}, FillValue = single(-999));
            testCase.verifyEmpty(ncinfo(path, 'id').Dimensions);
            ncwrite(path, 'id', int32(7));
            testCase.verifyEqual(ncread(path, 'id'), int32(7));
            info = ncinfo(path, 'height');
            testCase.verifyEqual({info.Dimensions.Name}, {'time'});
            testCase.verifyEqual(info.Size, 1);
            testCase.verifyEqual(info.Datatype, 'single');
            testCase.verifyEqual(info.FillValue, single(-999));
        end

        function rejectsInvalidDefinitionsBeforeCreation(testCase)
            path = testCase.File;
            testCase.verifyError(@() ulmo.nc.createVariable(path, 'grid', ...
                Dimensions = {'lat', 2, 'lon'}), 'ULMO:createVariable:InvalidDimensions');
            testCase.verifyError(@() ulmo.nc.createVariable(path, 'grid', ...
                Dimensions = {'lat', 2, 'lon', 3}, ChunkSize = [3, 1]), ...
                'ULMO:createVariable:InvalidChunkSize');
            testCase.verifyError(@() ulmo.nc.createVariable(path, 'grid', ...
                Attributes = {'_FillValue', NaN}), 'ULMO:mustBeVariableAttributes:InvalidAttributes');
            testCase.verifyFalse(isfile(path));
        end

        function preservesPackedValues(testCase)
            % The complete writer receives stored values. ncread applies the scale and offset once.
            path = testCase.File;
            ulmo.nc.writeVariable(path, 'height', int16([2; 4]), Dimensions = {'time'}, ...
                Attributes = {'scale_factor', 0.5, 'add_offset', 10});
            testCase.verifyEqual(ncread(path, 'height'), [11; 12]);
        end

        function writesCompressedGridWithFillValue(testCase)
            % Include the trailing singleton time axis in the chunk shape.
            path = testCase.File;
            values = single([1 2 3; 4 5 NaN]);
            ulmo.nc.writeVariable(path, 'grid', values, Dimensions = {'lat', 'lon', 'time'}, ...
                FillValue = single(NaN), ChunkSize = [2, 1, 1], DeflateLevel = 3, Shuffle = true);
            info = ncinfo(path, 'grid');
            testCase.verifyEqual(info.ChunkSize, [2, 1, 1]);
            testCase.verifyEqual(info.DeflateLevel, 3);
            testCase.verifyTrue(info.Shuffle);
            testCase.verifyEqual(info.Datatype, 'single');
            testCase.verifyEqual(ncreadatt(path, 'grid', '_FillValue'), single(NaN));
            % ncread promotes single values to double when _FillValue is present.
            testCase.verifyEqual(ncread(path, 'grid'), double(values));
        end

        function writesFillValueWithoutChunking(testCase)
            % A custom fill value alone leaves the variable uncompressed.
            path = testCase.File;
            ulmo.nc.writeVariable(path, 'height', int16([1; 2]), Dimensions = {'time'}, ...
                FillValue = int16(-999));
            info = ncinfo(path, 'height');
            testCase.verifyEqual(info.FillValue, int16(-999));
            testCase.verifyEmpty(info.ChunkSize);
            testCase.verifyFalse(info.Shuffle);
        end

        function rejectsInvalidVariableChunksBeforeCreation(testCase)
            % Each chunk axis must fit its corresponding dimension.
            for chunk = {2, [3, 1], [1, 4], [1; 4], [2, 3, 1]}
                testCase.verifyError(@() ulmo.nc.writeVariable(testCase.File, 'grid', ones(2, 3), ...
                    Dimensions = {'lat', 'lon'}, ChunkSize = chunk{1}), ...
                    'ULMO:createVariable:InvalidChunkSize');
            end
            testCase.verifyFalse(isfile(testCase.File));
        end

        function acceptsColumnChunksWithMixedDimensionTypes(testCase)
            % The second dimension exceeds the range of the first length's datatype.
            ulmo.nc.createVariable(testCase.File, 'grid', ...
                Dimensions = {'lat', uint8(2), 'lon', 300}, ChunkSize = [2; 300]);
            info = ncinfo(testCase.File, 'grid');
            testCase.verifyEqual(info.ChunkSize, [2, 300]);
        end

        function rejectsInvalidInputsBeforeWriting(testCase)
            path = testCase.File;
            writeGrid = @(name) ulmo.nc.writeVariable(path, 'grid', ones(2, 3), ...
                Dimensions = {'lat', name});
            testCase.verifyError(@() writeGrid(""), 'MATLAB:validators:mustBeNonzeroLengthText');
            testCase.verifyError(@() writeGrid(string(missing)), 'MATLAB:validators:mustBeNonmissing');
            testCase.verifyError(@() writeGrid(["lon", "time"]), 'MATLAB:validators:mustBeTextScalar');
            testCase.verifyError(@() writeGrid(2), 'MATLAB:validators:mustBeTextScalar');
            testCase.verifyError(@() ulmo.nc.writeVariable(path, 'grid', ones(2, 3), ...
                Dimensions = {'time'}), 'ULMO:writeVariable:InvalidDimensions');
            testCase.verifyError(@() ulmo.nc.writeVariable(path, 'grid', ones(2, 3, 4), ...
                Dimensions = {'lat', 'lon'}), 'ULMO:writeVariable:InvalidDimensions');
            for attributes = {{'units'}, {'units', 'm', 'range', struct()}}
                testCase.verifyError(@() ulmo.nc.writeVariable(path, 'height', 1, ...
                    Attributes = attributes{1}), 'ULMO:mustBeVariableAttributes:InvalidAttributes');
            end
            testCase.verifyFalse(isfile(path));
        end

        function rejectsComplexValuesBeforeWriting(testCase)
            path = testCase.File;
            writeComplex = @() ulmo.nc.writeVariable(path, 'signal', [1+2i; 3+4i], ...
                Dimensions = {'time'});
            testCase.verifyError(writeComplex, 'MATLAB:validators:mustBeReal');
            testCase.verifyFalse(isfile(path));

            ulmo.nc.writeVariable(path, 'id', 1);
            info = ncinfo(path);
            testCase.verifyError(writeComplex, 'MATLAB:validators:mustBeReal');
            testCase.verifyEqual(ncinfo(path), info);
            testCase.verifyEqual(ncread(path, 'id'), 1);
        end

        function rejectsFillValueInAttributesBeforeWriting(testCase)
            path = testCase.File;
            writeHeight = @(name) ulmo.nc.writeVariable(path, 'height', int16([1; -999]), ...
                Dimensions = {'time'}, Attributes = {'units', 'm', name, int16(-999)});
            testCase.verifyError(@() writeHeight('_FillValue'), 'ULMO:mustBeVariableAttributes:InvalidAttributes');
            testCase.verifyFalse(isfile(path));

            ulmo.nc.writeVariable(path, 'id', 1);
            info = ncinfo(path);
            testCase.verifyError(@() writeHeight("_FillValue"), 'ULMO:mustBeVariableAttributes:InvalidAttributes');
            testCase.verifyEqual(ncinfo(path), info);
            testCase.verifyEqual(ncread(path, 'id'), 1);
        end

        function writesRowAndColumnCoordinates(testCase)
            path = testCase.File;
            ulmo.nc.writeCoordinate(path, 'lon', [0.5, 1.5], 'longitude', 'degrees_east', ...
                StandardName = 'longitude');
            ulmo.nc.writeCoordinate(path, 'sample', [1; 2; 3], 'sample index', '1');
            testCase.verifyEqual(ncread(path, 'lon'), [0.5; 1.5]);
            testCase.verifyEqual(ncreadatt(path, 'lon', 'standard_name'), 'longitude');
            testCase.verifyEqual(ncreadatt(path, 'lon', 'units'), 'degrees_east');
            info = ncinfo(path, 'sample');
            testCase.verifyEqual({info.Dimensions.Name}, {'sample'});
            testCase.verifyEqual(ncread(path, 'sample'), [1; 2; 3]);
            testCase.verifyEqual(ncreadatt(path, 'sample', 'long_name'), 'sample index');
            testCase.verifyFalse(ismember('standard_name', {info.Attributes.Name}));
        end

        function preservesCoordinatePrecision(testCase)
            % The latitude includes a value that cannot be represented in single precision.
            path = testCase.File;
            lon = single([0.25, 0.75]);
            lat = [-1; 1 + 2^-40];
            ulmo.nc.writeCoordinate(path, 'lon', lon, 'longitude', 'degrees_east', ...
                StandardName = 'longitude');
            ulmo.nc.writeCoordinate(path, 'lat', lat);
            ulmo.nc.writeCoordinate(path, 'depth', single(5));

            testCase.verifyEqual(ncinfo(path, 'lon').Datatype, 'single');
            testCase.verifyEqual(ncread(path, 'lon'), lon.');
            testCase.verifyEqual(ncreadatt(path, 'lon', 'long_name'), 'longitude');
            testCase.verifyEqual(ncreadatt(path, 'lon', 'standard_name'), 'longitude');
            testCase.verifyEqual(ncreadatt(path, 'lon', 'units'), 'degrees_east');
            testCase.verifyEqual(ncinfo(path, 'lat').Datatype, 'double');
            testCase.verifyEqual(ncread(path, 'lat'), lat);
            info = ncinfo(path, 'depth');
            testCase.verifyEqual({info.Dimensions.Name}, {'depth'});
            testCase.verifyEqual(info.Size, 1);
            testCase.verifyEqual(ncread(path, 'depth'), single(5));
        end

        function preservesIntegerCoordinates(testCase, integerType)
            % A conversion to double would collapse the two largest 64-bit integers.
            path = testCase.File;
            upper = intmax(integerType);
            values = [intmin(integerType); upper - cast(1, integerType); upper];
            ulmo.nc.writeCoordinate(path, 'mode', values);
            info = ncinfo(path, 'mode');
            testCase.verifyEqual(info.Datatype, integerType);
            testCase.verifyEqual({info.Dimensions.Name}, {'mode'});
            testCase.verifyEqual(ncread(path, 'mode'), values);
        end

        function writesLogicalCoordinatesAsUint8(testCase)
            path = testCase.File;
            ulmo.nc.writeCoordinate(path, 'flag', [false, true]);
            testCase.verifyEqual(ncinfo(path, 'flag').Datatype, 'uint8');
            testCase.verifyEqual(ncread(path, 'flag'), uint8([0; 1]));
        end

        function writesEpochsInSecondsSince2000(testCase)
            path = testCase.File;
            origin = datetime(2000, 1, 1);
            bounds = [0, 10; 10, 30; 30, 60];
            ulmo.nc.writeTimeCoordinate(path, origin + seconds([5; 20; 45]), origin + seconds(bounds));
            testCase.verifyEqual(ncread(path, 'time'), [5; 20; 45]);
            testCase.verifyEqual(ncreadatt(path, 'time', 'units'), 'seconds since 2000-01-01 00:00:00');
            testCase.verifyEqual(ncreadatt(path, 'time', 'calendar'), 'proleptic_gregorian');
            testCase.verifyEqual(ncreadatt(path, 'time', 'bounds'), 'time_bounds');
            info = ncinfo(path, 'time_bounds');
            testCase.verifyEqual({info.Dimensions.Name}, {'bnds', 'time'});
            testCase.verifyEqual(ncread(path, 'time_bounds'), bounds.');
        end

        function preservesTimeDimensionForOneEpoch(testCase)
            path = testCase.File;
            origin = datetime(2000, 1, 1);
            ulmo.nc.writeTimeCoordinate(path, origin + seconds(5), origin + seconds([0 10]));
            info = ncinfo(path, 'time_bounds');
            testCase.verifyEqual({info.Dimensions.Name}, {'bnds', 'time'});
            testCase.verifyEqual(info.Size, [2 1]);
            testCase.verifyEqual(ncread(path, 'time_bounds'), [0; 10]);
        end

        function omitsBoundsForSamplesAndConvertsToUtc(testCase)
            path = testCase.File;
            time = datetime(2000, 1, 1, 8, 0, 0, 'TimeZone', '+08:00');
            ulmo.nc.writeTimeCoordinate(path, time);
            testCase.verifyEqual(ncread(path, 'time'), 0);
            info = ncinfo(path);
            testCase.verifyEqual({info.Variables.Name}, {'time'});
            testCase.verifyFalse(ismember('bounds', {info.Variables.Attributes.Name}));
        end

        function rejectsMismatchedBoundsBeforeWriting(testCase)
            time = datetime(2000, 1, [1; 2; 3]);
            testCase.verifyError(@() ulmo.nc.writeTimeCoordinate(testCase.File, time, time(1:2).'), ...
                'ULMO:writeTimeCoordinate:InvalidBounds');
            testCase.verifyFalse(isfile(testCase.File));
        end

        function writesSignedOrdersInDegreeMajorOrder(testCase)
            path = testCase.File;
            ulmo.nc.writeShCoordinate(path, 2);
            testCase.verifyEqual(ncread(path, 'sh_mode'), int32((1:9).'));
            testCase.verifyEqual(ncread(path, 'sh_degree'), int32([0; 1; 1; 1; 2; 2; 2; 2; 2]));
            testCase.verifyEqual(ncread(path, 'sh_order'), int32([0; -1; 0; 1; -2; -1; 0; 1; 2]));
            testCase.verifyEqual(ncread(path, 'max_sh_degree'), int32(2));
            info = ncinfo(path, 'sh_order');
            testCase.verifyEqual({info.Dimensions.Name}, {'sh_mode'});
        end

        function preservesBlockSortedHarmonicModes(testCase)
            % A block-sorted polar cap groups modes by signed order, then by degree.
            path = testCase.File;
            shDegree = [0; 1; 2; 1; 2; 1; 2; 2; 2];
            shOrder = [0; 0; 0; -1; -1; 1; 1; -2; 2];
            ulmo.nc.writeShCoordinate(path, shDegree, shOrder);

            testCase.verifyEqual(ncread(path, 'sh_mode'), int32((1:9).'));
            testCase.verifyEqual(ncread(path, 'sh_degree'), int32(shDegree));
            testCase.verifyEqual(ncread(path, 'sh_order'), int32(shOrder));
            testCase.verifyEqual(ncread(path, 'max_sh_degree'), int32(2));
        end

        function writesExplicitDegreeZeroAsOneMode(testCase)
            path = testCase.File;
            ulmo.nc.writeShCoordinate(path, 0, 0);
            for name = ["sh_mode", "sh_degree", "sh_order"]
                testCase.verifyEqual({ncinfo(path, name).Dimensions.Name}, {'sh_mode'});
            end
            testCase.verifyEqual(ncread(path, 'sh_mode'), int32(1));
            testCase.verifyEqual(ncread(path, 'sh_degree'), int32(0));
            testCase.verifyEqual(ncread(path, 'sh_order'), int32(0));
            testCase.verifyEmpty(ncinfo(path, 'max_sh_degree').Dimensions);
            testCase.verifyEqual(ncread(path, 'max_sh_degree'), int32(0));
        end

        function sharesMaximumDegreeAcrossKernelAxes(testCase)
            % Write the columns first to check that either alias can define the scalar.
            path = testCase.File;
            shDegree = [0, 1, 1, 1, 2, 2, 2, 2, 2];
            shOrder = [0, 0, -1, 1, 0, -1, 1, -2, 2];
            ulmo.nc.writeShCoordinate(path, shDegree, shOrder, Alias = 2);
            testCase.verifyEqual(ncread(path, 'max_sh_degree'), int32(2));
            testCase.verifyEqual(ncread(path, 'sh_order_2'), int32(shOrder.'));
            ulmo.nc.writeShCoordinate(path, shDegree, shOrder, Alias = 1);

            info = ncinfo(path);
            testCase.verifyNumElements(info.Variables, 7);
            testCase.verifyEmpty(ncinfo(path, 'max_sh_degree').Dimensions);
            testCase.verifyEqual(ncread(path, 'max_sh_degree'), int32(2));
            for suffix = ["_1", "_2"]
                modeName = "sh_mode" + suffix;
                for name = ["sh_mode", "sh_degree", "sh_order"] + suffix
                    testCase.verifyEqual({ncinfo(path, name).Dimensions.Name}, {char(modeName)});
                end
                testCase.verifyEqual(ncread(path, modeName), int32((1:9).'));
                testCase.verifyEqual(ncread(path, "sh_degree" + suffix), int32(shDegree.'));
                testCase.verifyEqual(ncread(path, "sh_order" + suffix), int32(shOrder.'));
            end
        end

        function rejectsInvalidHarmonicCoordinatesBeforeWriting(testCase)
            path = testCase.File;
            testCase.verifyError(@() ulmo.nc.writeShCoordinate(path, [0, 1]), ...
                'ULMO:writeShCoordinate:MissingOrder');
            testCase.verifyError(@() ulmo.nc.writeShCoordinate(path, [0, 1], 0), ...
                'ULMO:writeShCoordinate:InvalidOrder');
            testCase.verifyError(@() ulmo.nc.writeShCoordinate(path, [1, 2], [-2, 0]), ...
                'ULMO:writeShCoordinate:InvalidOrder');
            testCase.verifyError(@() ulmo.nc.writeShCoordinate(path, -1, 0), ...
                'MATLAB:validators:mustBeNonnegative');
            testCase.verifyError(@() ulmo.nc.writeShCoordinate(path, 1, 0.5), ...
                'MATLAB:validators:mustBeInteger');
            testCase.verifyError(@() ulmo.nc.writeShCoordinate(path, 0, 0, Alias = 3), ...
                'MATLAB:validators:mustBeMember');
            testCase.verifyFalse(isfile(path));
        end

        function rejectsInconsistentMaximumDegreeBeforeWriting(testCase)
            path = testCase.File;
            ulmo.nc.writeShCoordinate(path, [0, 1, 1, 1], [0, 0, -1, 1], Alias = 1);
            info = ncinfo(path);
            testCase.verifyError(@() ulmo.nc.writeShCoordinate(path, 0, 0, Alias = 2), ...
                'ULMO:writeShCoordinate:InconsistentMaxDegree');
            testCase.verifyEqual(ncinfo(path), info);
            testCase.verifyEqual(ncread(path, 'max_sh_degree'), int32(1));
        end

        function createsFileWithOnlyCreationMetadata(testCase)
            ulmo.nc.writeCreationTime(testCase.File);
            info = ncinfo(testCase.File);
            testCase.verifyEqual(info.Format, 'netcdf4');
            testCase.verifyEmpty(info.Variables);
            testCase.verifyEqual({info.Attributes.Name}, {'date_created'});
            testCase.verifyFalse(ulmo.nc.hasVariables(testCase.File, "time"));
        end

        function writesDegreeZeroAndCreationTime(testCase)
            path = testCase.File;
            ulmo.nc.writeShCoordinate(path, 0);
            ncwriteatt(path, '/', 'product', 'example');
            before = datetime('now', 'TimeZone', 'UTC');
            ulmo.nc.writeCreationTime(path);
            after = datetime('now', 'TimeZone', 'UTC');
            testCase.verifyEqual(ncread(path, 'sh_mode'), int32(1));
            testCase.verifyEqual(ncread(path, 'sh_order'), int32(0));
            testCase.verifyEqual({ncinfo(path, 'sh_order').Dimensions.Name}, {'sh_mode'});
            testCase.verifyEmpty(ncinfo(path, 'max_sh_degree').Dimensions);
            testCase.verifyEqual(ncreadatt(path, '/', 'product'), 'example');
            stamp = ncreadatt(path, '/', 'date_created');
            testCase.verifyNotEmpty(regexp(stamp, ...
                '^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}\.\d{3}Z$', 'once'));
            created = ulmo.nc.readCreationTime(path);
            testCase.verifyGreaterThanOrEqual(created, before - milliseconds(1));
            testCase.verifyLessThanOrEqual(created, after + milliseconds(1));
        end

        function checksOnlyRequestedVariables(testCase)
            path = testCase.File;
            testCase.verifyFalse(ulmo.nc.hasVariables(path, "time"));
            ulmo.nc.writeTimeCoordinate(path, datetime(2000, 1, 1));
            testCase.verifyTrue(ulmo.nc.hasVariables(path, "time"));
            testCase.verifyFalse(ulmo.nc.hasVariables(path, ["time", "sh_order"]));
            ulmo.nc.writeShCoordinate(path, 2);
            testCase.verifyTrue(ulmo.nc.hasVariables(path, ["time", "sh_order"]));
        end

        function checksOpenFileWithoutClosingIt(testCase)
            % Both input forms check only the root group.
            path = testCase.File;
            ulmo.nc.writeShCoordinate(path, 2);
            nccreate(path, '/nested/time');
            fileId = netcdf.open(path, 'NOWRITE');
            closeFile = onCleanup(@() netcdf.close(fileId));
            for source = {string(path), fileId}
                testCase.verifyTrue(ulmo.nc.hasVariables(source{1}, ["sh_degree", "sh_order"]));
                testCase.verifyFalse(ulmo.nc.hasVariables(source{1}, ["sh_degree", "time"]));
            end

            % The same handle must still support reads after either result.
            varId = netcdf.inqVarID(fileId, 'max_sh_degree');
            testCase.verifyEqual(netcdf.getVar(fileId, varId), int32(2));
        end

        function writesOneColumnPerTime(testCase)
            path = testCase.File;
            ulmo.nc.writeTimeCoordinate(path, datetime(2000, 1, [1; 2]));
            ulmo.nc.writeShCoordinate(path, 2);
            values = reshape(1:18, 9, 2);
            values(4, 2) = NaN;
            ulmo.nc.writeShmodeVariable(path, 'gsm_stokes', values, ...
                LongName = 'GSM Stokes coefficients', Units = '1');
            info = ncinfo(path, 'gsm_stokes');
            testCase.verifyEqual({info.Dimensions.Name}, {'sh_mode', 'time'});
            testCase.verifyEqual(info.Size, [9, 2]);
            testCase.verifyEqual(info.Datatype, 'double');
            testCase.verifyEqual(ncread(path, 'gsm_stokes'), values);
            testCase.verifyEqual(ncreadatt(path, 'gsm_stokes', 'long_name'), 'GSM Stokes coefficients');
            testCase.verifyEqual(ncreadatt(path, 'gsm_stokes', 'units'), '1');
            testCase.verifyEqual(ncreadatt(path, 'gsm_stokes', 'coordinates'), 'sh_degree sh_order');
        end

        function writesOnlySuppliedHarmonicAttributes(testCase)
            path = testCase.File;
            ulmo.nc.writeTimeCoordinate(path, datetime(2000, 1, 1));
            ulmo.nc.writeShCoordinate(path, 2);
            values = (1:9).';

            ulmo.nc.writeShmodeVariable(path, 'gldas_load', values);
            info = ncinfo(path, 'gldas_load');
            testCase.verifyFalse(any(ismember({info.Attributes.Name}, {'long_name', 'units'})));
            testCase.verifyEqual(ncreadatt(path, 'gldas_load', 'coordinates'), 'sh_degree sh_order');
            testCase.verifyEqual(ncread(path, 'gldas_load'), values);

            ulmo.nc.writeShmodeVariable(path, 'gsm_stokes', values, Units = '1');
            info = ncinfo(path, 'gsm_stokes');
            testCase.verifyFalse(ismember('long_name', {info.Attributes.Name}));
            testCase.verifyEqual(ncreadatt(path, 'gsm_stokes', 'units'), '1');

            ulmo.nc.createShmodeVariable(path, 'gad_stokes', LongName = 'GAD Stokes coefficients');
            info = ncinfo(path, 'gad_stokes');
            testCase.verifyFalse(ismember('units', {info.Attributes.Name}));
            testCase.verifyEqual(ncreadatt(path, 'gad_stokes', 'long_name'), 'GAD Stokes coefficients');
        end

        function writesCompressedBatchesAndFillsUnwrittenTimes(testCase)
            path = testCase.File;
            ulmo.nc.writeTimeCoordinate(path, datetime(2000, 1, (1:5).'));
            ulmo.nc.writeShCoordinate(path, 2);
            values = reshape(1:45, 9, 5);
            ulmo.nc.createShmodeVariable(path, 'gsm_stokes', LongName = 'GSM Stokes coefficients', Units = '1', ...
                ChunkSize = [4, 2], DeflateLevel = 4, Shuffle = true);
            ncwrite(path, 'gsm_stokes', values(:, 1:2), [1, 1]);
            testCase.verifyEqual(ncread(path, 'gsm_stokes'), [values(:, 1:2), nan(9, 3)]);
            ncwrite(path, 'gsm_stokes', values(:, 3:4), [1, 3]);
            ncwrite(path, 'gsm_stokes', values(:, 5), [1, 5]);

            ulmo.nc.writeShmodeVariable(path, 'gad_stokes', values, ...
                LongName = 'GAD ocean-bottom pressure Stokes coefficients', Units = '1', ...
                ChunkSize = [4, 2], DeflateLevel = 4, Shuffle = true);
            for name = ["gsm_stokes", "gad_stokes"]
                info = ncinfo(path, name);
                testCase.verifyEqual(info.ChunkSize, [4, 2]);
                testCase.verifyEqual(info.DeflateLevel, 4);
                testCase.verifyTrue(info.Shuffle);
                testCase.verifyTrue(isnan(info.FillValue));
                testCase.verifyEqual(ncread(path, name), values);
            end
        end

        function rejectsInvalidChunksBeforeCreation(testCase)
            path = testCase.File;
            ulmo.nc.writeTimeCoordinate(path, datetime(2000, 1, 1));
            ulmo.nc.writeShCoordinate(path, 2);
            for chunk = {4, [10, 1], [4, 2]}
                testCase.verifyError(@() ulmo.nc.createShmodeVariable(path, 'gsm_stokes', ...
                    ChunkSize = chunk{1}), ...
                    'ULMO:createShmodeVariable:InvalidChunkSize');
            end
            testCase.verifyFalse(ulmo.nc.hasVariables(path, "gsm_stokes"));
        end

        function rejectsTransposedCoefficientsBeforeWriting(testCase)
            path = testCase.File;
            ulmo.nc.writeTimeCoordinate(path, datetime(2000, 1, 1));
            ulmo.nc.writeShCoordinate(path, 2);
            testCase.verifyError(@() ulmo.nc.writeShmodeVariable(path, 'gsm_stokes', ...
                zeros(1, 9)), 'ULMO:writeShmodeVariable:InvalidSize');
            testCase.verifyFalse(ulmo.nc.hasVariables(path, "gsm_stokes"));
        end

    end

end

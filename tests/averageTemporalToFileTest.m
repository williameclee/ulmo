%% AVERAGETEMPORALTOFILETEST - Compares saved grids with in-memory epoch averages.
classdef averageTemporalToFileTest < matlab.unittest.TestCase

    properties
        InPath
        OutPath
    end

    properties (TestParameter)
        method = {"mean", "rms"}
        packedType = {"int16", "uint16", "int32"}
    end

    methods (TestClassSetup)
        function addPaths(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'aux', 'validation')));
        end
    end

    methods (TestMethodSetup)
        function setPaths(testCase)
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.InPath = fullfile(tmp.Folder, 'source.nc');
            testCase.OutPath = fullfile(tmp.Folder, 'destination.nc');
        end
    end

    methods (Test)
        function writesSamplesInTargetOrder(testCase, method)
            % Unsorted samples contribute to overlapping targets with equal starts.
            grids = reshape(single(-12:11), 2, 3, 4);
            grids(1, 1, 2) = NaN;
            grids(2, 3, :) = NaN;
            start = datetime(2020, 1, 1);
            time = start + hours([0, 6, 18, 12]);
            targets = start + hours([0, 18; 0, 12; 6, 18; 18, 24; 24, 36]);
            ulmo.nc.writeVariable(testCase.InPath, 'input', grids, ...
                Dimensions = {'row', 'column', 'sample'});
            path = testCase.OutPath;
            dims = {'x', 2, 'y', 3, 'window', 6};
            ulmo.nc.createVariable(path, 'result', Dimensions = dims, Datatype = 'double', ...
                ChunkSize = [2, 3, 1], DeflateLevel = 2, Attributes = {'units', 'm'});
            ncwrite(path, 'result', ones(2, 3, 6));
            ulmo.nc.writeVariable(path, 'window', (1:6).', Dimensions = {'window'});
            ulmo.nc.writeCreationTime(path);
            created = ncreadatt(path, '/', 'date_created');

            ulmo.time.averageTemporalToFile(testCase.InPath, 'input', path, 'result', ...
                time, targets, Method = method);
            expected = averageGrids(time, grids, targets, method);
            testCase.verifyEqual(ncread(path, 'result'), cat(3, double(expected), ones(2, 3)));
            testCase.verifyEqual(ncread(path, 'window'), (1:6).');
            testCase.verifyEqual(ncreadatt(path, '/', 'date_created'), created);
            testCase.verifyEqual(ncreadatt(path, 'result', 'units'), 'm');
        end

        function writesPackedEpochMeansAtDestinationPrecision(testCase, method)
            % Partial input epochs, incomplete coverage and a missing cell.
            start = datenum(datetime(2020, 1, 1)); %#ok<DATNM>
            bounds = start + [0, 2; 2, 5; 6, 8];
            targets = start + [0, 2; 1, 4; 4, 7; 5, 6; 6, 8];
            raw = reshape(int16([17, -4, -99, 11, 28, 7]), 2, 1, 3);
            path = testCase.InPath;
            ulmo.nc.writeVariable(path, 'packed', raw, Dimensions = {'a', 'b', 't'}, ...
                FillValue = int16(-99), Attributes = {'scale_factor', 0.1, 'add_offset', -0.3});
            ulmo.nc.createVariable(path, 'result', Datatype = 'single', ...
                Dimensions = {'a', 2, 'b', 1, 'epoch', 5}, FillValue = single(NaN));
            grids = double(raw) .* 0.1 - 0.3;
            grids(raw == -99) = NaN;
            ulmo.time.averageTemporalToFile(path, 'packed', path, 'result', ...
                bounds, targets, Method = method);
            expected = averageGrids(bounds, grids, targets, method);
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'result'), single(expected));
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'packed'), grids);
        end

        function repacksSamplesWithMissingCells(testCase, method, packedType)
            % DT2024 stores int32 samples and requests single precision after decoding.
            fill = int32(-2147483647);
            raw = reshape(int32([-3701, fill, fill, 2104, fill, 2755, fill, 291, ...
                1234, -1834, fill, 4900]), 2, 2, 3);
            ulmo.nc.writeVariable(testCase.InPath, 'ssh', raw, Dimensions = {'lat', 'lon', 'time'}, ...
                FillValue = fill, Attributes = {'scale_factor', 1e-4, 'data_type', 'single'});
            time = datetime(2020, 1, [1, 2, 3]);
            targets = datetime(2020, 1, [1, 3; 1, 4; 2, 4; 4, 5]);

            % The destination fill code must survive single-precision packing.
            outFill = intmax(packedType);
            if packedType == "int32", outFill = intmin('int32'); end
            scale = single(0.0003);
            offset = single(-1);
            path = testCase.OutPath;
            ulmo.nc.createVariable(path, 'result', Datatype = packedType, FillValue = outFill, ...
                Dimensions = {'x', 2, 'y', 2, 'epoch', 4}, ...
                Attributes = {'scale_factor', scale, 'add_offset', offset, 'data_type', 'single'});
            ulmo.time.averageTemporalToFile(testCase.InPath, 'ssh', path, 'result', ...
                time, targets, Method = method);

            % Check stored integers independently of the reader, including the empty epoch.
            grids = single(double(raw) .* 1e-4);
            grids(raw == fill) = NaN;
            expected = averageGrids(time, grids, targets, method);
            codes = cast((expected - offset) ./ scale, packedType);
            codes(isnan(expected)) = outFill;
            fileId = netcdf.open(path, 'NOWRITE');
            cleanup = onCleanup(@() netcdf.close(fileId));
            stored = netcdf.getVar(fileId, netcdf.inqVarID(fileId, 'result'));
            testCase.verifyEqual(stored, codes);
            clear cleanup

            decoded = single(double(codes) .* double(scale) + double(offset));
            decoded(isnan(expected)) = NaN;
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'result'), decoded);
        end

        function checksFillAtPackingPrecision(testCase)
            % The same int32 code changes in single precision and survives in double.
            path = testCase.InPath;
            dims = {'x', 'y', 't'};
            ulmo.nc.writeVariable(path, 'input', single([1, NaN]), Dimensions = dims);
            fill = int32(-2147483647);
            initial = int32([7, 8]);
            time = datetime(2020, 1, 1);
            target = time + days([0, 1]);
            ulmo.nc.writeVariable(path, 'result', initial, Dimensions = dims, ...
                FillValue = fill, Attributes = {'scale_factor', single(0.5)});
            testCase.verifyError(@() ulmo.time.averageTemporalToFile( ...
                path, 'input', path, 'result', time, target), ...
                'ULMO:averageTemporalToFile:IncompatibleFillValue');
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'result'), double(initial) .* 0.5);

            % A double scale factor makes ncwrite pack the single input in double.
            ncwriteatt(path, 'result', 'scale_factor', 0.5);
            ulmo.time.averageTemporalToFile(path, 'input', path, 'result', time, target);
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'result'), [1, NaN]);
        end

        function checksOnlyGridsThatNeedTheFillCode(testCase, method)
            % An empty double grid can use the code. A finite single grid needs
            % no fill. Only the third target has a missing single-precision cell.
            path = testCase.InPath;
            samples = reshape(single([2, NaN]), 1, 1, 2);
            ulmo.nc.writeVariable(path, 'input', samples, Dimensions = {'x', 'y', 't'});
            initial = reshape(int32([7, 8, 9]), 1, 1, 3);
            ulmo.nc.writeVariable(path, 'result', initial, Dimensions = {'x', 'y', 'epoch'}, ...
                FillValue = int32(-2147483647));
            time = datetime(2020, 1, [3, 4]);
            targets = datetime(2020, 1, [1, 2; 3, 4; 4, 5]);
            testCase.verifyError(@() ulmo.time.averageTemporalToFile( ...
                path, 'input', path, 'result', time, targets, Method = method), ...
                'ULMO:averageTemporalToFile:IncompatibleFillValue');
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'result'), reshape([NaN, 2, 9], 1, 1, 3));
        end

        function packsWeightedMeansInGroup(testCase, method)
            % Negative codes, a missing contributor and a gap in epoch coverage.
            path = testCase.InPath;
            bounds = datetime(2020, 1, [1, 2; 2, 5; 6, 7]);
            targets = datetime(2020, 1, [1, 4; 2, 5; 4, 7]);
            grids = reshape([-0.8, NaN, -0.2, 0.6, 0.1, 0.3], 1, 2, 3);
            ulmo.nc.writeVariable(path, 'input', grids, Dimensions = {'x', 'y', 't'});
            name = '/results/height';
            fill = intmin('int16');
            ulmo.nc.createVariable(path, name, Datatype = 'int16', FillValue = fill, ...
                Dimensions = {'x', 1, 'y', 2, 'epoch', 3}, Attributes = {'scale_factor', 0.01});
            ulmo.time.averageTemporalToFile(path, 'input', path, name, bounds, targets, Method = method);
            expected = averageGrids(bounds, grids, targets, method);
            decoded = double(int16(expected ./ 0.01)) .* 0.01;
            decoded(isnan(expected)) = NaN;
            testCase.verifyEqual(ulmo.nc.readVariable(path, name), decoded);
        end

        function requiresFillOnlyForMissingIntegerResults(testCase)
            % A gap cannot silently become the integer code zero.
            path = testCase.InPath;
            dims = {'x', 'y', 't'};
            ulmo.nc.writeVariable(path, 'input', single(3), Dimensions = dims);
            ulmo.nc.writeVariable(path, 'result', int16(0), Dimensions = dims);
            time = datetime(2020, 1, 1);
            ulmo.time.averageTemporalToFile(path, 'input', path, 'result', time, time + days([0, 1]));
            testCase.verifyError(@() ulmo.time.averageTemporalToFile( ...
                path, 'input', path, 'result', time, time + days([1, 2])), ...
                'ULMO:averageTemporalToFile:MissingFillValue');
            testCase.verifyEqual(ncread(path, 'result'), int16(3));
        end

        function writesSingletonGrids(testCase)
            % The default mean extends the time dimension. RMS must not saturate.
            path = testCase.InPath;
            ulmo.nc.writeVariable(path, 'input', reshape(int16([-32000, 30000]), 1, 1, 2), ...
                Dimensions = {'x', 'y', 't'});
            nccreate(path, 'result', 'Dimensions', {'x', 1, 'y', 1, 'epoch', Inf});
            time = datetime(2020, 1, [1, 2]);
            targets = datetime(2020, 1, [1, 3; 2, 3; 3, 4]);
            ulmo.time.averageTemporalToFile(path, 'input', path, 'result', time, targets);
            testCase.verifyEqual(ncread(path, 'result'), reshape([-1000, 30000, NaN], 1, 1, 3));
            ulmo.time.averageTemporalToFile(path, 'input', path, 'result', time, targets, Method = "rms");
            rmsValue = sqrt((32000^2 + 30000^2) / 2);
            testCase.verifyEqual(ncread(path, 'result'), reshape([rmsValue, 30000, NaN], 1, 1, 3));
        end

        function rejectsDecreasingStartsBeforeWriting(testCase)
            % Check the full schedule, including input epochs outside the first target.
            path = testCase.InPath;
            dims = {'x', 'y', 't'};
            ulmo.nc.writeVariable(path, 'input', reshape(1:3, 1, 1, 3), Dimensions = dims);
            ulmo.nc.writeVariable(path, 'result', zeros(1, 1, 3), Dimensions = dims);
            bounds = datetime(2020, 1, [1, 2; 2, 3; 3, 4]);
            unsorted = bounds([1, 3, 2], :);
            invalid = 'ULMO:mustBeTimeBounds:InvalidTimeBounds';
            testCase.verifyError(@() ulmo.time.averageTemporalToFile( ...
                path, 'input', path, 'result', unsorted, bounds(1, :)), invalid);
            testCase.verifyError(@() ulmo.time.averageTemporalToFile( ...
                path, 'input', path, 'result', bounds, unsorted), invalid);
            testCase.verifyEqual(ncread(path, 'result'), zeros(1, 1, 3));
        end

        function preservesDestinationWhenNoGridsCanBeWritten(testCase)
            % Empty schedules validate the destination and leave saved data intact.
            path = testCase.InPath;
            dims = {'x', 'y', 't'};
            ulmo.nc.writeVariable(path, 'input', single([1, 2]), Dimensions = dims);
            ulmo.nc.writeVariable(path, 'result', [3, 4], Dimensions = dims);
            ulmo.nc.writeVariable(path, 'wrongSize', zeros(2, 2), Dimensions = {'x2', 'y2', 't'});
            nccreate(path, 'textVar', 'Datatype', 'char', 'Dimensions', {'x', 1, 'y', 2, 't', 1});
            time = datetime(2020, 1, 1);
            ulmo.time.averageTemporalToFile(path, 'input', path, 'result', time, NaT(0, 2));
            testCase.verifyEqual(ncread(path, 'result'), [3, 4]);
            testCase.verifyError(@() ulmo.time.averageTemporalToFile( ...
                path, 'input', path, 'wrongSize', time, NaT(0, 2)), 'ULMO:Epochs:DimensionMismatch');
            testCase.verifyError(@() ulmo.time.averageTemporalToFile( ...
                path, 'input', path, 'textVar', time, NaT(0, 2)), 'ULMO:averageTemporalToFile:InvalidVariable');
            targets = time + days([0, 1; 1, 2]);
            testCase.verifyError(@() ulmo.time.averageTemporalToFile( ...
                path, 'input', path, 'result', time, targets), 'ULMO:Epochs:DimensionMismatch');
            testCase.verifyEqual(ncread(path, 'result'), [3, 4]);
        end
    end
end

function expected = averageGrids(time, grids, targets, method)
if method == "rms"
    expected = sqrt(ulmo.time.averageTemporal(time, grids .^ 2, targets));
else
    expected = ulmo.time.averageTemporal(time, grids, targets);
end
end

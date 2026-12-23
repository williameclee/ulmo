%% AVERAGETEMPORALTOFILETEST - Compares saved grids with in-memory epoch averages.
classdef averageTemporalToFileTest < matlab.unittest.TestCase

    properties
        InPath
        OutPath
    end

    properties (TestParameter)
        method = {"mean", "rms"}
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
            % Empty schedules and insufficient capacity must leave saved data intact.
            path = testCase.InPath;
            dims = {'x', 'y', 't'};
            ulmo.nc.writeVariable(path, 'input', single([1, 2]), Dimensions = dims);
            ulmo.nc.writeVariable(path, 'result', [3, 4], Dimensions = dims);
            time = datetime(2020, 1, 1);
            ulmo.time.averageTemporalToFile(path, 'input', path, 'result', time, NaT(0, 2));
            testCase.verifyEqual(ncread(path, 'result'), [3, 4]);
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

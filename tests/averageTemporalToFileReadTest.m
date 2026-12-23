%% AVERAGETEMPORALTOFILEREADTEST - Checks the time slices read for each target epoch.
classdef averageTemporalToFileReadTest < matlab.unittest.TestCase

    properties (TestParameter)
        sourceTime = {[1, 3, 8, 5, 9], [0, 1; 2, 4; 2, 2.5; 4, 6; 9, 10]}
    end

    methods (TestClassSetup)
        function addPaths(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'aux', 'validation')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'tests', 'fixtures')));
        end
    end

    methods (Test)
        function readsOneBlockAcrossSeparatedMatches(testCase, sourceTime)
            % The first target selects rows 2 and 4. The second has no candidates.
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            path = fullfile(tmp.Folder, 'grids.nc');
            nccreate(path, 'height', 'Dimensions', {'lon', 2, 'lat', 3, 'time', 5});
            ncwrite(path, 'height', reshape(1:30, 2, 3, 5));
            nccreate(path, 'mean', 'Dimensions', {'lon', 2, 'lat', 3, 'epoch', 2});
            start = datetime(2020, 1, 1);
            time = start + days(sourceTime);
            targets = start + days([3, 5; 12, 13]);
            reads = recordNcReads(testCase);
            ulmo.time.averageTemporalToFile(path, 'height', path, 'mean', time, targets);
            reads.verifySlab('height', [1, 1, 2], [2, 3, 3]);
        end

        function checksOverlapPerTarget(testCase)
            % The first two grids must be written before the third target fails.
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            path = fullfile(tmp.Folder, 'overlap.nc');
            nccreate(path, 'height', 'Dimensions', {'x', 1, 'y', 1, 'sample', 3});
            ncwrite(path, 'height', reshape([2, 8, 4], 1, 1, 3));
            nccreate(path, 'result', 'Dimensions', {'x', 1, 'y', 1, 'epoch', 3});
            bounds = datetime(2020, 1, [1, 2; 2, 4; 3, 5]);
            targets = datetime(2020, 1, [1, 2; 2, 3; 3, 4]);
            for method = ["mean", "rms"]
                ncwrite(path, 'result', zeros(1, 1, 3));
                testCase.verifyError(@() ulmo.time.averageTemporalToFile( ...
                    path, 'height', path, 'result', bounds, targets, Method = method), ...
                    'ULMO:averageTemporal:OverlappingEpochs');
                testCase.verifyEqual(ncread(path, 'result'), reshape([2, 8, 0], 1, 1, 3));
            end
        end

        function treatsTwoEntriesAsTwoTimestamps(testCase)
            % A single source grid needs one timestamp even when the target is a row.
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            path = fullfile(tmp.Folder, 'single.nc');
            nccreate(path, 'height', 'Dimensions', {'lon', 2, 'lat', 3, 'time', 1});
            ncwrite(path, 'height', ones(2, 3));
            nccreate(path, 'mean', 'Dimensions', {'lon', 2, 'lat', 3, 'epoch', 1});
            target = datetime(2020, 1, [1, 2]);
            testCase.verifyError(@() ulmo.time.averageTemporalToFile( ...
                path, 'height', path, 'mean', target, target), 'ULMO:Epochs:DimensionMismatch');
            reads = recordNcReads(testCase);
            ulmo.time.averageTemporalToFile(path, 'height', path, 'mean', target(1), target);
            reads.verifySlab('height', [1, 1, 1], [2, 3, 1]);
            testCase.verifyEqual(ncread(path, 'mean'), ones(2, 3));
        end
    end
end

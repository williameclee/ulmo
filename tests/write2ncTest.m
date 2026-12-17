%% WRITE2NCTEST - Checks the original dimension defaults and steric grid output.

classdef write2ncTest < matlab.unittest.TestCase

    methods (Test)

        function retainsUnnamedMatlabAxes(testCase)
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            for values = {int32(7), single([1 2 3]), (1:3).', ones(2, 3, 4)}
                path = [tempname(tmp.Folder), '.nc'];
                write2nc(path, 'data', values{1});
                info = ncinfo(path, 'data');
                testCase.verifyEqual(string({info.Dimensions.Name}), "dim" + (1:ndims(values{1})));
                testCase.verifyEqual(info.Size, size(values{1}));
                testCase.verifyEqual(ncread(path, 'data'), values{1});
            end
        end

        function aggregatesOneStericEpoch(testCase)
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            data.date = datetime(2020, 1, 15);
            data.lat = [-45; 45];
            data.lon = [60; 180; 300];
            fields = ["stericSl", "shallowStericSl", "deepStericSl", ...
                "thermostericSl", "shallowThermostericSl", "deepThermostericSl", ...
                "halostericSl", "shallowHalostericSl", "deepHalostericSl"];
            for iField = 1:numel(fields)
                data.(fields(iField)) = reshape(1:6, 2, 3) * iField;
            end
            save(fullfile(tmp.Folder, 'month.mat'), '-struct', 'data');
            path = fullfile(tmp.Folder, 'grids.nc');
            aggregateStericSeaLevel(tmp.Folder, {'month.mat'}, path, BeQuiet = true);
            info = ncinfo(path, 'steric');
            testCase.verifyEqual({info.Dimensions.Name}, {'lat', 'lon', 'time'});
            testCase.verifyEqual(info.Size, [2 3 1]);
            testCase.verifyEqual(ncread(path, 'steric'), single(data.stericSl));
            testCase.verifyEqual(ncreadatt(path, 'steric', 'Units'), 'meters');
            testCase.verifyEqual(ncread(path, 'halosteric_deep'), single(data.deepHalostericSl));
        end

    end

end

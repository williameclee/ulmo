%% AGGREGATESTERICSEALEVELTEST - Checks steric grid output for a single epoch.
%
% Last modified
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

classdef aggregateStericSeaLevelTest < matlab.unittest.TestCase

    methods (Test)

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
            % Replace an incomplete aggregate, then reuse it with the source offline.
            ulmo.nc.writeVariable(path, 'steric', single(0));
            aggregateStericSeaLevel(tmp.Folder, {'month.mat'}, path, BeQuiet = true);
            delete(fullfile(tmp.Folder, 'month.mat'));
            aggregateStericSeaLevel(tmp.Folder, {'month.mat'}, path, BeQuiet = true);
            variables = ["steric", "steric_shallow", "steric_deep", ...
                "thermosteric", "thermosteric_shallow", "thermosteric_deep", ...
                "halosteric", "halosteric_shallow", "halosteric_deep"];
            for iField = 1:numel(fields)
                name = variables(iField);
                info = ncinfo(path, name);
                testCase.verifyEqual({info.Dimensions.Name}, {'lat', 'lon', 'time'});
                testCase.verifyEqual(info.Size, [2 3 1]);
                testCase.verifyEqual(ncread(path, name), single(data.(fields(iField))));
                testCase.verifyEqual(ncreadatt(path, name, 'Units'), 'meters');
            end
        end

    end

end

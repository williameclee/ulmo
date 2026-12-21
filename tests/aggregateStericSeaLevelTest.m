%% AGGREGATESTERICSEALEVELTEST - Checks steric grids, coordinates and cache reuse.
%
% Last modified
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

classdef aggregateStericSeaLevelTest < matlab.unittest.TestCase

    properties (TestParameter)
        nTimes = {1, 2}
    end

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            toolbox = fullfile(root, 'toolbox');
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(toolbox));
            folder = fullfile(toolbox, '+ulmo', '+steric', 'private');
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(folder));
        end

    end

    methods (Test)

        function aggregatesStericEpochs(testCase, nTimes)
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            dates = datetime(2020, 1, 15, 12, 0, 0) + calmonths((0:nTimes-1)');
            data.lat = [-45; 45];
            data.lon = [60, 180, 300];
            fields = ["stericSl", "shallowStericSl", "deepStericSl", ...
                "thermostericSl", "shallowThermostericSl", "deepThermostericSl", ...
                "halostericSl", "shallowHalostericSl", "deepHalostericSl"];
            for iField = 1:numel(fields)
                data.(fields(iField)) = reshape(1:6, 2, 3) * iField;
            end
            files = cellstr("month" + (1:nTimes) + ".mat");
            for iTime = 1:nTimes
                data.date = dates(iTime);
                save(fullfile(tmp.Folder, files{iTime}), '-struct', 'data');
            end
            path = fullfile(tmp.Folder, 'grids.nc');
            % Replace an incomplete aggregate, then reuse it with the source offline.
            ulmo.nc.writeVariable(path, 'steric', single(0));
            before = posixtime(datetime('now', 'TimeZone', 'UTC'));
            aggregateStericSeaLevel(tmp.Folder, files, path, BeQuiet = true);
            after = posixtime(datetime('now', 'TimeZone', 'UTC'));
            testCase.verifyEmpty(ncinfo(path, 'creation_time').Dimensions);
            created = ncread(path, 'creation_time');
            testCase.verifyClass(created, 'double');
            testCase.verifyGreaterThanOrEqual(created, before);
            testCase.verifyLessThanOrEqual(created, after);
            testCase.verifyEqual(ncreadatt(path, 'creation_time', 'units'), ...
                'seconds since 1970-01-01 00:00:00 UTC');
            delete(fullfile(tmp.Folder, 'month*.mat'));
            aggregateStericSeaLevel(tmp.Folder, files, path, BeQuiet = true);
            testCase.verifyEqual(ncread(path, 'creation_time'), created);

            coordinates = {'lat', 'lon', 'time'};
            names = {'latitude', 'longitude', 'time'};
            units = {'degrees_north', 'degrees_east', 'days since 1800-01-01'};
            for iCoord = 1:numel(coordinates)
                name = coordinates{iCoord};
                info = ncinfo(path, name);
                testCase.verifyEqual({info.Dimensions.Name}, {name});
                testCase.verifyEqual(info.Datatype, 'single');
                testCase.verifyEqual(ncreadatt(path, name, 'long_name'), names{iCoord});
                testCase.verifyEqual(ncreadatt(path, name, 'standard_name'), names{iCoord});
                testCase.verifyEqual(ncreadatt(path, name, 'units'), units{iCoord});
            end
            testCase.verifyEqual(ncreadatt(path, 'time', 'calendar'), 'proleptic_gregorian');
            testCase.verifyEqual(ncread(path, 'lat'), single(data.lat));
            testCase.verifyEqual(ncread(path, 'lon'), single(data.lon(:)));
            testCase.verifyEqual(ncread(path, 'time'), single(days(dates - datetime(1800, 1, 1))));

            variables = ["steric", "steric_shallow", "steric_deep", ...
                "thermosteric", "thermosteric_shallow", "thermosteric_deep", ...
                "halosteric", "halosteric_shallow", "halosteric_deep"];
            components = ["total steric", "thermosteric", "halosteric"];
            prefixes = [""; "upper-ocean contribution to "; "deep-ocean contribution to "];
            longNames = prefixes + components + " sea level anomaly";
            for iField = 1:numel(fields)
                name = variables(iField);
                info = ncinfo(path, name);
                testCase.verifyEqual({info.Dimensions.Name}, {'lat', 'lon', 'time'});
                testCase.verifyEqual(info.Size, [2 3 nTimes]);
                expected = repmat(single(data.(fields(iField))), 1, 1, nTimes);
                testCase.verifyEqual(ncread(path, name), expected);
                testCase.verifyEqual(ncreadatt(path, name, 'units'), 'm');
                testCase.verifyEqual(ncreadatt(path, name, 'long_name'), char(longNames(iField)));
            end
        end

    end

end

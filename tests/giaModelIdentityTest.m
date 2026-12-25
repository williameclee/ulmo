%% GIAMODELIDENTITYTEST - Checks that the loaders distinguish Peltier and Purcell models.
% Checks canonical aliases, VLM truncation, time scaling, and rejection of
% the ambiguous legacy ICE-6G_D VLM path using isolated model fixtures.
%
% Created by
%   2026/10/26, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/25, En-Chi Lee (williameclee@gmail.com)

classdef giaModelIdentityTest < matlab.unittest.TestCase
    properties
        Folder
    end

    methods (TestMethodSetup)
        function configure(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.Folder = fixture.Folder;
            previous = getenv('GIA');
            testCase.addTeardown(@() setenv('GIA', previous));
            setenv('GIA', fixture.Folder);
            [order, degree] = addmon(4);
            for item = {'ICE6GD', 'Purcell2016'}
                model = item{1}; folder = fullfile(fixture.Folder, model);
                mkdir(folder);
                value = 1 + strcmp(model, 'Purcell2016');
                lmcosiM = [degree, order, value * ones(size(degree)), zeros(size(degree))];
                save(fullfile(folder, [model, '_SD.mat']), 'lmcosiM');
                save(fullfile(folder, [model, '_VLM.mat']), 'lmcosiM');
            end
            mkdir(fullfile(fixture.Folder, 'ICE-6G_D'));
            wSph = [degree, order, 99 * ones(size(degree)), zeros(size(degree))];
            save(fullfile(fixture.Folder, 'ICE-6G_D', 'ICE-6G_D_VLM.mat'), 'wSph');
        end
    end

    methods (Test)
        function gravityAliasesRemainDistinct(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture( ...
                'MATLAB:load:variableNotFound'));

            for alias = {'ICE6GD', 'ice6gd', 'ICE-6G_D', 'ice6g-d'}
                data = ulmo.gia.gia2plmt([], alias{1}, 'L', 2, 'BeQuiet', true);
                testCase.verifyEqual(data(4:6, 3), ones(3, 1));
            end
            for alias = {'Purcell2016', 'purcell2016', 'purcell-2016', 'PURCELL_2016'}
                data = ulmo.gia.gia2plmt([], alias{1}, 'L', 2, 'BeQuiet', true);
                testCase.verifyEqual(data(4:6, 3), 2 * ones(3, 1));
            end
        end

        function vlmAliasesRespectBandwidth(testCase)
            for alias = {'ICE6GD', 'ice6gd', 'ICE-6G_D', 'ice6g-d'}
                data = ulmo.gia.giaz2plmt(alias{1}, 2, 'MakePlot', false);
                testCase.verifySize(data, [6, 4]);
                testCase.verifyEqual(data(:, 3), ones(6, 1));
            end
            for alias = {'Purcell2016', 'purcell2016', 'purcell-2016', 'PURCELL_2016'}
                data = ulmo.gia.giaz2plmt(alias{1}, 2, 'MakePlot', false);
                testCase.verifySize(data, [6, 4]);
                testCase.verifyEqual(data(:, 3), 2 * ones(6, 1));
            end
        end

        function vlmScalesYearsAndPadsMissingDegrees(testCase)
            data = ulmo.gia.giaz2plmt(3, 'purcell2016', 5, 'MakePlot', false);
            testCase.verifySize(data, [21, 4]);
            testCase.verifyEqual(data(1:15, 3), 6 * ones(15, 1));
            testCase.verifyEqual(data(16:21, 3:4), zeros(6, 2));
        end

        function missingCanonicalVlmDoesNotUseLegacy(testCase)
            delete(fullfile(testCase.Folder, 'ICE6GD', 'ICE6GD_VLM.mat'));
            testCase.verifyError(@() ulmo.gia.giaz2plmt('ice6gd', 2, 'MakePlot', false), ...
                'MATLAB:load:couldNotReadFile');
        end
    end
end

%% GRACESOURCEEPOCHTEST - Checks GRACE source epochs across header formats.
%
% Created by
%   2026/11/01, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

classdef graceSourceEpochTest < matlab.unittest.TestCase
    properties (Constant, Access = private)
        YamlHeader = ["header:"; "  earth_gravity_param:"; "    value: 3.986004415e14"; ...
            "  mean_equator_radius:"; "    value: 6378136.3"; "# End of YAML header"]
    end

    properties (TestParameter)
        invalidYaml = struct( ...
            'missingGM', ["  earth_gravity_param:"; "    units: m^3/s^2"; ...
            "  mean_equator_radius:"; "    value: 6378136.3"], ...
            'missingRadius', ["  earth_gravity_param:"; "    value: 3.986004415e14"; ...
            "  mean_equator_radius:"; "  other_attribute:"; "    value: 42"], ...
            'invalidGM', ["  earth_gravity_param:"; "    value: NaN"; ...
            "  mean_equator_radius:"; "    value: 6378136.3"])
        release = {'RL05', 'RL06'}
    end

    methods (TestMethodSetup)
        function isolateGraceFiles(testCase)
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'GRACEDATA', folder.Folder));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'ORIGINALGRACEDATA', fullfile(folder.Folder, 'source')));
        end
    end

    methods (Test)
        function rawFolderOverrideIsSpecificToSourceFiles(testCase)
            % Resolve raw data directly and create that folder only on request.
            source = string(getenv('ORIGINALGRACEDATA'));
            testCase.verifyEqual(getGraceFolderPath("raw"), source);
            testCase.verifyFalse(isfolder(source));
            testCase.verifyEqual(getGraceFolderPath("raw", EnsureExists=true), source);
            testCase.verifyTrue(isfolder(source));
            testCase.verifyEqual(getGraceFolderPath("Degree1"), fullfile(getenv('GRACEDATA'), "Degree1"));
        end

        function rejectsInvalidYamlReferenceParameters(testCase, invalidYaml)
            % Epoch discovery needs no constants, but the gravity reader requires both.
            folder = fullfile(getenv('ORIGINALGRACEDATA'), 'RL06', 'CSR');
            mkdir(folder);
            writelines(["header:"; invalidYaml; "# End of YAML header"; ...
                "GRCOF2 0 0 1 0 0 0 20020404.0000 20020501.0000 nnnn"], ...
                fullfile(folder, 'GSM-2_april_BA01_0600'));
            product = {'CSR', 'RL06', 60};
            testCase.verifyEqual(ulmo.grace.graceepochs(product), [datetime(2002, 4, 4), datetime(2002, 5, 1)]);
            testCase.verifyError(@() ulmo.grace.grace2plmt(product, 'GRAV', Deg1Correction=false, ...
                C2030Correction="none", SaveData=false, BeQuiet=true), 'ULMO:parseGraceHeader:InvalidHeader');
        end

        function onlyFullReaderRequiresCompleteCoefficients(testCase)
            % Degree 1 is missing order 1. The first record still defines the epoch.
            folder = fullfile(getenv('ORIGINALGRACEDATA'), 'RL06', 'CSR');
            mkdir(folder);
            records = ["GRCOF2 0 0 1 0 0 0 20020404.0000 20020501.0000 nnnn"; ...
                "GRCOF2 1 0 0 0 0 0 20020404.0000 20020501.0000 nnnn"];
            writelines([testCase.YamlHeader; records], fullfile(folder, 'GSM-2_april_BA01_0600'));

            product = {'CSR', 'RL06', 60};
            [bounds, synthetic, radius] = ulmo.grace.graceepochs(product);
            testCase.verifyEqual(bounds, [datetime(2002, 4, 4), datetime(2002, 5, 1)]);
            testCase.verifyFalse(synthetic);
            testCase.verifyEqual(radius, 6378136.3);
            testCase.verifyError(@() ulmo.grace.grace2plmt(product, 'GRAV', Deg1Correction=false, ...
                C2030Correction="none", SaveData=false, BeQuiet=true), 'ULMO:readGraceStokes:DataSizeNotMatch');
        end

        function padsJplFullField(testCase)
            % GAC retains the unit C00 inserted for a source starting at degree 2.
            folder = fullfile(getenv('ORIGINALGRACEDATA'), 'RL06', 'JPL');
            mkdir(folder);
            [order, degree] = addmon(180);
            records = compose("GRCOF2 %d %d 0.5 0 0.25 0 20020404.0000 20020501.0000 nnnn", ...
                degree(4:end), order(4:end));
            writelines([testCase.YamlHeader; records], fullfile(folder, 'GAC-2_april_BC01_0600'));

            visible = get(groot, 'DefaultFigureVisible');
            testCase.addTeardown(@() set(groot, 'DefaultFigureVisible', visible));
            set(groot, 'DefaultFigureVisible', 'off');
            [gravity, uncertainty] = ulmo.grace.aod1b2plmt('JPL', 'RL06', 'GAC', 2, 'POT', [], ...
                OutputFormat="traditional", SaveData=false, BeQuiet=true);
            testCase.verifyEqual(gravity(1:3, :), [0 0 1 0; 1 0 0 0; 1 1 0 0]);
            testCase.verifyEqual(uncertainty(1:3, :), [0 0 0 0; 1 0 0 0; 1 1 0 0]);
        end

        function padsJplGsm(testCase)
            % GSM removes C00. Check the padded rows and the first non-zonal coefficient.
            folder = fullfile(getenv('ORIGINALGRACEDATA'), 'RL06', 'JPL');
            mkdir(folder);
            records = compose("GRCOF2 2 %d 0.5 0 0.25 0 20020404.0000 20020501.0000 nnnn", (0:2)');
            writelines([testCase.YamlHeader; records], fullfile(folder, 'GSM-2_april_BA01_0600'));

            [gravity, uncertainty] = ulmo.grace.grace2plmt({'JPL', 'RL06', 60}, 'GRAV', ...
                Deg1Correction=false, C2030Correction="none", OutputFormat="traditional", ...
                SaveData=false, BeQuiet=true);
            padded = [0 0 0 0; 1 0 0 0; 1 1 0 0];
            testCase.verifyEqual(gravity(1:3, :), padded);
            testCase.verifyEqual(uncertainty(1:3, :), padded);
            testCase.verifyEqual(gravity(5, :), [2 1 0.5 0]);
            testCase.verifyEqual(uncertainty(5, :), [2 1 0.25 0]);
        end

        function readsEpochAndReferenceParameters(testCase, release)
            % Both readers must preserve hours and minutes at each endpoint.
            folder = fullfile(getenv('ORIGINALGRACEDATA'), release, 'CSR');
            mkdir(folder);
            if strcmp(release, 'RL05')
                header = ["FIRST GRACE SHM"; "EARTH 3.986004415D+14 6.3781363D+06"; "SHM 0 0"];
                name = 'GSM-2_2002094-2002120_TEST_UTCSR_0060_0005';
            else
                header = testCase.YamlHeader;
                name = 'GSM-2_2002094-2002120_TEST_BA01_0600';
            end
            record = "GRCOF2 0 0 1 0 0.25 0 20020404.1517 20020501.0902 nnnn";
            writelines([header; record], fullfile(folder, name));

            product = {'CSR', release, 60};
            [bounds, synthetic, radius] = ulmo.grace.graceepochs(product);
            expected = [datetime(2002, 4, 4, 15, 17, 0), datetime(2002, 5, 1, 9, 2, 0)];
            testCase.verifyEqual(bounds, expected);
            testCase.verifyFalse(synthetic);
            testCase.verifyEqual(radius, 6378136.3);

            [gravity, uncertainty, midpoint] = ulmo.grace.grace2plmt(product, 'GRAV', ...
                Deg1Correction=false, C2030Correction="none", OutputFormat="traditional", ...
                TimeFormat="datetime", SaveData=true, BeQuiet=true);
            testCase.verifyEqual(midpoint, mean(expected));
            testCase.verifyEqual(gravity(1, :), [0, 0, 0, 0]);
            testCase.verifyEqual(uncertainty(1, :), [0, 0, 0.25, 0]);
            cache = fullfile(getenv('GRACEDATA'), ['CSR', release(3:4), '60.mat']);
            constants = load(cache, 'gravityParam', 'equatorRadius');
            testCase.verifyEqual(constants.gravityParam, 3.986004415e14);
            testCase.verifyEqual(constants.equatorRadius, radius);
        end
    end
end

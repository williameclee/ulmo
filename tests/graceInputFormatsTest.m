%% graceInputFormatsTest - Synthetic input/correction fixtures.
% Created by
%   2026/09/26, En-Chi Lee (williameclee@azirona.edu)
%
% Last modified
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

classdef graceInputFormatsTest < matlab.unittest.TestCase

    properties
        Scratch
    end

    properties (Constant, Access = private)
        CacheName = 'CSR0560.mat'
    end

    properties (TestParameter)
        reader = {@ulmo.grace.gracedeg1, @ulmo.grace.gracedeg2}
        epochCount = {1, 3}
        useCache = {false, true}
        missingVariable = {'gracePlmt', 'graceStdPlmt', 'dates', 'gravityParam', 'equatorRadius'}
        outputRequest = {{'GRAV', 'ISSM'}, {'POT', 'ISSM'}, {'SD', 'ISSM'}, {'SD', 'Wahr'}}
    end

    methods (TestMethodSetup)
        function setup(testCase)
            testCase.Scratch = tempname;
            mkdir(testCase.Scratch);
            testCase.addTeardown(@() rmdir(testCase.Scratch, 's'));

            for name = {'GRACEDATA', 'ORIGINALGRACEDATA', 'IFILES'}
                original = getenv(name{1});
                testCase.addTeardown(@() setenv(name{1}, original));
                setenv(name{1}, testCase.Scratch);
            end

            visible = get(0, 'DefaultFigureVisible');
            testCase.addTeardown(@() set(0, 'DefaultFigureVisible', visible));
            set(0, 'DefaultFigureVisible', 'off');
            constants = fullfile(testCase.Scratch, 'EARTHMODELS', 'CONSTANTS');
            mkdir(constants);
            Earth = struct('GM_EGM96', 3.986004415e14, 'a_EGM96', 6378136.3);
            save(fullfile(constants, 'Earth.mat'), 'Earth');
            mkdir(fullfile(testCase.Scratch, 'LOVENUMS'));
            loadinggravitationalpotential = zeros(721, 1);
            save(fullfile(testCase.Scratch, 'LOVENUMS', 'lovenumbers-ISSM.mat'), ...
                'loadinggravitationalpotential');
        end
    end

    methods (Test)
        function stokesReaderIsPrivate(testCase)
            % Only readers in ulmo.grace can invoke the shared parser.
            testCase.verifyEmpty(which('readGraceStokes'));
            testCase.verifyEmpty(which('ulmo.grace.readGraceStokes'));
        end

        function legacyEarthParameters(testCase)
            % The GFZ header supplies the radius for both C21 and its uncertainty.
            radius = 6378136.46;
            testCase.fixture('GFZ', 'RL05', 90, 1, 'legacy', radius);
            product = {'GFZ', 'RL05', 90};
            [values, sigma, time] = ulmo.grace.grace2plmt(product, 'POT', ...
                TimeFormat="datetime", SaveData=true, BeQuiet=true);
            constants = load(fullfile(testCase.Scratch, 'GFZ0590.mat'), 'gravityParam', 'equatorRadius');
            testCase.verifyEqual(constants.gravityParam, 3.986004415e14);
            testCase.verifyEqual(constants.equatorRadius, radius);
            testCase.verifyEqual(time, mean(ulmo.grace.graceepochs(product), 2));
            testCase.verifySize(values, [1, 4186, 4]);
            testCase.verifySize(sigma, size(values));
            testCase.verifyEqual(values(1, 5, 3), 3e-10 * radius, 'RelTol', 1e-12);
            testCase.verifyEqual(sigma(1, 5, 3), 1e-12 * radius, 'RelTol', 1e-12);
        end

        function readsLegacyRadiusWithInvalidGM(testCase)
            % The second EARTH field is identifiable even if the first is nonnumeric.
            path = testCase.fixture('CSR', 'RL05', 60, 1, 'legacy', 6378136.3);
            lines = readlines(path);
            lines(startsWith(lines, "EARTH ")) = "EARTH invalid 6.3781363D+06";
            writelines(lines, path);

            product = {'CSR', 'RL05', 60};
            [~, ~, radius] = ulmo.grace.graceepochs(product);
            testCase.verifyEqual(radius, 6378136.3);
            testCase.verifyError(@() ulmo.grace.grace2plmt(product, 'GRAV', ...
                SaveData=false, BeQuiet=true), 'ULMO:parseGraceHeader:InvalidHeader');
        end

        function yamlMetadataAndValidation(testCase)
            % Force a fresh read after removing the GM value from the YAML header.
            f = testCase.fixture('CSR', 'RL06', 60, 1, 'yaml', 6378136.3);
            args = {{'CSR', 'RL06', 60}, 'GRAV', 'Deg1Correction', false, ...
                'C2030Correction', 'none', 'ForceNew', true, 'BeQuiet', true};
            ulmo.grace.grace2plmt(args{:}, SaveData=true);
            constants = load(fullfile(testCase.Scratch, 'CSR0660.mat'), 'gravityParam', 'equatorRadius');
            testCase.verifyEqual(constants.gravityParam, 3.986004415e14);
            testCase.verifyEqual(constants.equatorRadius, 6378136.3);
            text = fileread(f);
            % Do not accidentally use the next attribute's value as GM.
            text = strrep(text, 'value: 3.986004415e14', 'missing: 3.986004415e14');
            fid = fopen(f, 'w'); fprintf(fid, '%s', text); fclose(fid);
            [~, ~, radius] = ulmo.grace.graceepochs(args{1});
            testCase.verifyEqual(radius, 6378136.3);
            testCase.verifyError(@() ulmo.grace.grace2plmt(args{:}, SaveData=false), ...
                'ULMO:parseGraceHeader:InvalidHeader');
        end

        function mixedJplDegrees(testCase)
            % Verify ingestion of monthly GRACE solutions with differing maximum degrees (e.g., JPL RL05
            % mixed 60/90), ensuring proper NaN padding in standard format and truncation in traditional format.
            testCase.fixture('JPL', 'RL05', 60, 1, 'legacy', 6378136.3);
            testCase.fixture('JPL', 'RL05', 90, 2, 'legacy', 6378136.3);
            [p, s] = testCase.process('JPL', 'RL05', 90, 'SD');
            testCase.verifySize(p, [2, 4186, 4]);
            testCase.verifyEqual(p(:, :, 1:2), s(:, :, 1:2));
            testCase.verifyTrue(all(isfinite(p(:, :, 1:2)), 'all'));
            testCase.verifyTrue(all(isnan(p(1, 1892:end, 3:4)), 'all'));
            testCase.verifyTrue(all(isnan(s(1, 1892:end, 3:4)), 'all'));
            testCase.verifyTrue(all(isfinite(p(2, :, :)), 'all'));
            [p, s] = testCase.process('JPL', 'RL05', 90, 'SD', 'Loutput', 60, ...
                'OutputFormat', 'traditional');
            testCase.verifySize(p, [1891, 4, 2]);
            testCase.verifyTrue(all(isfinite(p), 'all'));
            testCase.verifyTrue(all(isfinite(s), 'all'));
        end

        function csrBandwidthAndOutputPadding(testCase)
            % CSR RL05 requires source degree 60 but permits padding the output to degree 96.
            testCase.fixture('CSR', 'RL05', 60, 1, 'legacy', 6378136.3);
            testCase.verifyError(@() testCase.process('CSR', 'RL05', 96, 'SD'), ...
                'MATLAB:validation:UnableToConvert');
            [p, s] = testCase.process('CSR', 'RL05', 60, 'SD', 'Loutput', 96);
            testCase.verifySize(p, [1, 4753, 4]);
            testCase.verifySize(s, size(p));
            testCase.verifyTrue(all(isfinite(p(:, :, 1:2)), 'all'));
            testCase.verifyEqual(p(:, :, 1:2), s(:, :, 1:2));
            testCase.verifyTrue(all(isnan(p(:, 1892:end, 3:4)), 'all'));
            testCase.verifyTrue(all(isnan(s(:, 1892:end, 3:4)), 'all'));
        end

        function rl05CorrectionContract(testCase)
            % Verify the correction contract for RL05 data, ensuring default/disabled corrections behave
            % identically and requesting unsupported corrections (Degree 1, C20, C30) raises an error.
            testCase.fixture('CSR', 'RL05', 60, 1, 'legacy', 6378136.3);
            expected = ulmo.grace.grace2plmt({'CSR', 'RL05', 60}, 'GRAV', BeQuiet=true, SaveData=true);
            actual = testCase.process('CSR', 'RL05', 60, 'GRAV', ...
                'Deg1Correction', false, 'C2030Correction', 'none');
            testCase.verifyEqual(actual, expected);
            testCase.verifyError(@() ulmo.grace.grace2plmt({'CSR', 'RL05', 60}, Deg1Correction=[]), ...
                'MATLAB:validation:IncompatibleSize');

            args = {{'CSR', 'RL05', 60}, 'GRAV', 'ForceNew', false};
            testCase.verifyError(@() ulmo.grace.grace2plmt(args{:}, Deg1Correction=true), ...
                'ULMO:grace2plmt:UnsupportedCorrection');
            for series = ["TN14", "TN11e"]
                testCase.verifyError(@() ulmo.grace.grace2plmt(args{:}, C2030Correction=series), ...
                    'ULMO:grace2plmt:UnsupportedCorrection');
            end
            for retired = ["C20Correction", "C30Correction"]
                testCase.verifyError(@() ulmo.grace.grace2plmt(args{:}, retired, false), ...
                    'MATLAB:TooManyInputs');
            end
        end

        function masconReferenceAndCorrections(testCase)
            % Verify processing of CSR RL06 mascon (GSU) solutions with and without external Degree 1
            % (TN-13) and C20/C30 (TN-14) corrections applied to spherical harmonic coefficients and errors.
            testCase.fixture('CSR mascon', 'RL06', 720, 1, 'yaml', 6378136.3);
            [p, s] = testCase.process('CSR mascon', 'RL06', 720, 'GRAV', ...
                'Deg1Correction', false, 'C2030Correction', 'none');
            % The reader removes C00 and preserves all other GSU coefficients.
            [order, degree] = addmon(720);
            expected = [degree, order, (degree + 1) / 1e10, order / 1e11];
            expected(1, 3) = 0;
            testCase.verifyEqual(squeeze(p), expected);
            testCase.corrections();
            product = ulmo.grace.GRACESHProduct({'csr MASCON', 'rl06', 720});
            [p, correctedStd] = ulmo.grace.grace2plmt(product, 'GRAV', BeQuiet=true);
            testCase.verifyTrue(isfile(fullfile(testCase.Scratch, 'CSRmascon06720-TN13_TN14.mat')));
            testCase.verifyEqual(p(1, 4, 3), 2e-10, 'AbsTol', 1e-19);
            testCase.verifyEqual(p(1, 7, 3), 3e-10, 'AbsTol', 1e-19);
            testCase.verifyEqual(p(1, 11, 3), expected(11, 3));
            testCase.verifyEqual(squeeze(p(1, 2:3, 3:4)), [1e-10 0; 2e-10 3e-10]);
            testCase.verifyEqual(correctedStd(1, 4, 3), 4e-12, 'AbsTol', 1e-25);
            testCase.verifyEqual(correctedStd(1, 7, 3), 5e-12, 'AbsTol', 1e-25);
            testCase.verifyEqual(correctedStd(1, 11, :), s(1, 11, :));
        end

        function gsmWgs84C40(testCase)
            % Subtract the degree-4 reference from the coefficient and preserve its formal error.
            testCase.fixture('CSR', 'RL05', 4, 1, 'legacy', 6378136.3);
            [values, sigma] = testCase.process('CSR', 'RL05', 60, 'GRAV');
            testCase.verifyEqual(values(1, 11, 3), 5e-10 - 7.9030373351e-7, 'AbsTol', 1e-21);
            testCase.verifyEqual(sigma(1, 11, 3), 1e-12);
        end

        function rl06DegreesUseSeparateFilesAndCaches(testCase)
            % Keep both source degrees in one folder with distinct observation months.
            testCase.fixture('CSR', 'RL06', 60, 1, 'yaml', 6378136.3);
            testCase.fixture('CSR', 'RL06', 96, 2, 'yaml', 6378136.3);
            opts = {'Deg1Correction', false, 'C2030Correction', 'none', ...
                'TimeFormat', 'datetime', 'BeQuiet', true};
            degrees = [60, 96];
            for iMonth = 1:2
                degree = degrees(iMonth);
                product = {'csr', 'rl06', degree};
                [field, sigma, dates] = ulmo.grace.grace2plmt(product, 'GRAV', opts{:});
                testCase.verifyEqual(month(dates), iMonth);
                testCase.verifySize(field, [1, addmup(degree), 4]);
                testCase.verifyEqual(field(1, end, 3), (degree + 1) * 1e-10, RelTol=1e-14);
                testCase.verifyEqual(sigma(1, end, 3), 1e-12);
                path = fullfile(testCase.Scratch, sprintf('CSR06%d.mat', degree));
                testCase.assertTrue(isfile(path));
                testCase.verifyEqual(load(path, 'dates'), struct('dates', dates));
            end
        end

        function rl06GsmKeepsFullFieldConvention(testCase)
            % Verify that RL06 GSM spherical harmonic fields maintain the full-field gravity convention
            % when applying SLR C20/C30 replacements by including the background static field component.
            testCase.fixture('CSR', 'RL06', 60, 1, 'yaml', 6378136.3);
            testCase.corrections();
            p = testCase.process('CSR', 'RL06', 60, 'GRAV');
            testCase.verifyEqual(p(1, 4, 3), ...
                -4.841694573200e-4 +2e-10 +0.108262982131e-2 / sqrt(5), 'AbsTol', 1e-19);
            testCase.verifyEqual(p(1, 7, 3), 9.571647583412e-7 +3e-10);
        end

        function tn14MatchesEachZonalCoefficient(testCase)
            % January has competing rows, February only C20, and March only boundary rows.
            for month = 1:3
                testCase.fixture('CSR', 'RL06', 60, month, 'yaml', 6378136.3, 2017);
            end
            folder = fullfile(testCase.Scratch, 'Degree2');
            mkdir(folder);
            midpoints = datetime(2017, [1; 1; 1; 2; 3; 4], [8; 16; 20; 3; 1; 1]);
            mjd = convertTo(midpoints, 'modifiedjuliandate');
            c20 = -[1; 2; 3; 4; 5; 6] * 1e-4;
            c30 = [1; NaN; 3; NaN; 5; 6] * 1e-7;
            records = compose("%.0f 0 %.16e 0 %.2f %.16e 0 %.2f %.0f 0", ...
                mjd - 1, c20, (1:6)' / 100, c30, (11:16)' / 100, mjd + 1);
            writelines(["Product:"; records], fullfile(folder, 'TN-14_C30_C20_GSFC_SLR.txt'));

            args = {'CSR', 'RL06', 60, 'GRAV', 'Deg1Correction', false};
            [original, originalStd] = testCase.process(args{:}, 'C2030Correction', 'none');
            [actual, actualStd] = testCase.process(args{:});
            expected = original(:, [4, 7], 3);
            expectedStd = originalStd(:, [4, 7], 3);
            expected(1:2, 1) = c20([2, 4]) + 0.108262982131e-2 / sqrt(5);
            expected(1, 2) = c30(3);
            expectedStd(1:2, 1) = [2; 4] * 1e-12;
            expectedStd(1, 2) = 13e-12;
            testCase.verifyEqual(actual(:, [4, 7], 3), expected, 'AbsTol', 1e-19);
            testCase.verifyEqual(actualStd(:, [4, 7], 3), expectedStd, 'RelTol', 2 * eps);
        end

        function tn11eReplacesC30OnlyForGraceFO(testCase)
            % March 2005 and June 2018 have both SLR coefficients. July 2018 lacks C30.
            starts = datetime([2005; 2018; 2018], [3; 6; 7], 1);
            for iDate = 1:numel(starts)
                testCase.fixture('CSR', 'RL06', 4, month(starts(iDate)), 'yaml', 6378136.3, year(starts(iDate)));
            end
            folder = fullfile(testCase.Scratch, 'Degree2');
            mkdir(folder);
            c20 = [-4.81; -4.82; -4.83] * 1e-4;
            c30 = [8.1e-7; 8.2e-7; NaN];
            records = compose("%.0f 0 %.16e 0 %.2f %.16e 0 %.2f %.0f 0", ...
                convertTo(starts, 'modifiedjuliandate'), c20, [0.11; 0.12; 0.13], ...
                c30, [0.21; 0.22; NaN], convertTo(starts + calmonths(1), 'modifiedjuliandate'));
            writelines(["Product:"; records], fullfile(folder, 'TN11E.txt'));

            args = {'CSR', 'RL06', 60, 'GRAV', 'Deg1Correction', false};
            [raw, rawStd] = testCase.process(args{:}, 'C2030Correction', 'none');
            [actual, actualStd] = testCase.process(args{:}, 'C2030Correction', 'TN11e');
            testCase.verifyEqual(actual(:, 4, 3), c20 + 0.108262982131e-2 / sqrt(5), 'AbsTol', 1e-19);
            testCase.verifyEqual(actualStd(:, 4, 3), [11; 12; 13] * 1e-12, 'RelTol', 2 * eps);
            testCase.verifyEqual(actual(:, 7, 3), [raw(1, 7, 3); c30(2); raw(3, 7, 3)]);
            testCase.verifyEqual(actualStd(:, 7, 3), [rawStd(1, 7, 3); 22e-12; rawStd(3, 7, 3)], 'RelTol', 2 * eps);
        end

        function tn14OutputUnits(testCase, outputRequest)
            % Convert TN14 replacements, ordinary coefficients and their sigmas together.
            [unit, source] = outputRequest{:};
            radius = 6378200;
            january = testCase.fixture('CSR', 'RL06', 4, 1, 'yaml', 6378100);
            february = testCase.fixture('CSR', 'RL06', 5, 2, 'yaml', radius);
            testCase.corrections(2);
            args = {'LoveNumSource', source, ...
                'BeQuiet', true, 'TimeFormat', 'datetime'};
            % Seed the base cache in one unit, then remove all raw input.
            ulmo.grace.grace2plmt({'CSR', 'RL06', 60}, 'GRAV', args{:}, ForceNew=true, SaveData=true);
            delete(january, february);
            [values, sigma, dates] = ulmo.grace.grace2plmt({'CSR', 'RL06', 60}, unit, args{:}, ForceNew=false);

            % Columns are C20 (relative to WGS84), C30, C21 and S21.
            stokes = [-4.841694573200e-4 + 2e-10 + 0.108262982131e-2 / sqrt(5), ...
                9.571647583412e-7 + 3e-10, 3e-10, 1e-11];
            stokesStd = [4e-12, 5e-12, 1e-12, 2e-12];
            scale = ones(size(stokes));
            if strcmp(unit, 'POT')
                scale = radius * scale;
            elseif strcmp(unit, 'SD')
                degree = [2, 3, 2, 2];
                k = zeros(size(degree)); % Synthetic ISSM fixture
                if strcmp(source, 'Wahr')
                    k = [-0.303, -0.194, -0.303, -0.303];
                end
                scale = radius * (5517 / 3) * (2 * degree + 1) ./ (1 + k);
            end
            coefficients = [values(:, 4, 3), values(:, 7, 3), values(:, 5, 3), values(:, 5, 4)];
            deviations = [sigma(:, 4, 3), sigma(:, 7, 3), sigma(:, 5, 3), sigma(:, 5, 4)];
            testCase.verifyEqual(coefficients, repmat(stokes .* scale, 2, 1), 'RelTol', 1e-12);
            testCase.verifyEqual(deviations, repmat(stokesStd .* scale, 2, 1), 'RelTol', 1e-12);
            testCase.verifyEqual(dates, datetime(2020, [1; 2], [16; 15], 12, 0, 0));

            [order, degree] = addmon(60);
            labels = repmat(permute([degree(:), order(:)], [3, 1, 2]), 2, 1, 1);
            testCase.verifyEqual(values(:, :, 1:2), labels);
            testCase.verifyEqual(sigma(:, :, 1:2), labels);
            missing = repmat(degree(:)' > [4; 5], 1, 1, 2);
            testCase.verifyEqual(isnan(values(:, :, 3:4)), missing);
            testCase.verifyEqual(isnan(sigma(:, :, 3:4)), missing);

            cache = dir(fullfile(testCase.Scratch, '*.mat'));
            testCase.assertNumElements(cache, 1);
            constants = load(fullfile(cache.folder, cache.name), 'gravityParam', 'equatorRadius');
            testCase.verifyEqual(constants.gravityParam, 3.986004415e14);
            testCase.verifyEqual(constants.equatorRadius, radius);
            [loaded, loadedStd, loadedDates] = ulmo.grace.grace2plmt({'CSR', 'RL06', 60}, unit, args{:}, ForceNew=false, ...
                Loutput=3, TimeRange=dates([2 2]), OutputFormat="traditional");
            testCase.verifyEqual(loaded, squeeze(values(2, 1:10, :)));
            testCase.verifyEqual(loadedStd, squeeze(sigma(2, 1:10, :)));
            testCase.verifyEqual(loadedDates, dates(2));
        end

        function sixCorrectionCombinations(testCase)
            testCase.fixture('CSR', 'RL06', 4, 1, 'yaml', 6378100);
            testCase.corrections(1);
            % TN11e supplies a distinct C20 and no usable C30 this month.
            writelines(["Product:"; "58849 0 -0.00047 0 0.12 NaN 0 NaN 58880 0"], ...
                fullfile(testCase.Scratch, 'Degree2', 'TN11E.txt'));
            series = ["none", "TN14", "TN11e"];
            names = ["CSR0660", "CSR0660-TN14", "CSR0660-TN11e"
                "CSR0660-TN13", "CSR0660-TN13_TN14", "CSR0660-TN13_TN11e"];
            offset = 0.108262982131e-2 / sqrt(5);
            c20 = [3e-10, -4.841694573200e-4 + 2e-10, -0.00047] + offset;
            c30 = [4e-10, 9.571647583412e-7 + 3e-10, 4e-10];
            c20Std = [1e-12, 4e-12, 1.2e-11];
            c30Std = [1e-12, 5e-12, 1e-12];
            for deg1 = [false, true]
                for iSeries = 1:3
                    ulmo.grace.grace2plmt({'CSR', 'RL06', 60}, 'POT', ForceNew=false, BeQuiet=true, ...
                        Deg1Correction=deg1, C2030Correction=series(iSeries));
                    data = load(fullfile(testCase.Scratch, names(deg1+1, iSeries) + ".mat"));
                    testCase.verifyEqual(data.gracePlmt(1, [4 7], 3), [c20(iSeries), c30(iSeries)], 'AbsTol', 1e-19);
                    testCase.verifyEqual(data.graceStdPlmt(1, [4 7], 3), [c20Std(iSeries), c30Std(iSeries)], 'AbsTol', 1e-25);
                    testCase.verifyEqual(data.gracePlmt(1, 2, 3), (2 - deg1) * 1e-10);
                end
            end
            testCase.verifyNumElements(dir(fullfile(testCase.Scratch, '*.mat')), 6);
        end

        function tn13RecordsByEpochAndOrder(testCase)
            % Associate interleaved records with their midpoint and spherical harmonic order.
            folder = getGraceFolderPath('Degree1', EnsureExists=true);
            path = fullfile(folder, 'TN-13_GEOC_CSR_RL0603.txt');
            writelines(["TN13 test data"
                "end of header ==============================================================================="
                "GRCOF2 1 1 4e-10 -5e-10 4e-12 5e-12 20200201.0030 20200301.0130 0"
                "GRCOF2 1 1 -2e-10 3e-10 2e-12 3e-12 20200101.0000 20200201.0000 0"
                "GRCOF2 1 0 1e-10 0 1e-12 0 20200101.0000 20200201.0000 0"], path);
            [values, sigma, dates] = ulmo.grace.gracedeg1(SaveData=false, BeQuiet=true);

            expected = zeros(2, 2, 4);
            expected(1, 1, :) = [1, 0, 1e-10, 0];
            expected(1, 2, :) = [1, 1, -2e-10, 3e-10];
            expected(2, 2, :) = [1, 1, 4e-10, -5e-10];
            expectedSigma = zeros(2, 2, 4);
            expectedSigma(1, 1, :) = [1, 0, 1e-12, 0];
            expectedSigma(1, 2, :) = [1, 1, 2e-12, 3e-12];
            expectedSigma(2, 2, :) = [1, 1, 4e-12, 5e-12];
            testCase.verifyEqual(values, expected);
            testCase.verifyEqual(sigma, expectedSigma);
            testCase.verifyEqual(dates, [datetime(2020, 1, 16, 12, 0, 0); datetime(2020, 2, 15, 13, 0, 0)]);
        end

        function degree1SourceForms(testCase)
            % Distinct records identify the selected centre in all three outputs.
            folder = fullfile(testCase.Scratch, 'Degree1');
            mkdir(folder);
            centres = ["CSR", "GFZ", "JPL"];
            for iCentre = 1:numel(centres)
                record = compose("GRCOF2 1 0 %d 0 %d 0 2020010%d.0000 2020010%d.0000 0", ...
                    -iCentre, 10 + iCentre, iCentre, iCentre + 2);
                writelines(["end of header ==============================================================================="; record], ...
                    fullfile(folder, "TN-13_GEOC_" + centres(iCentre) + "_RL0603.txt"));
            end

            % Each row contains the positional inputs and the expected centre index.
            cases = {{},                  1
                {"JPL"},             3
                {'GFZ', 'RL06'},     2
                {"JPL", 6.3},        3
                {{'CSR', 'RL06'}},   1
                {{"GFZ", 6.3, 60}},  2};
            for iCase = 1:size(cases, 1)
                args = cases{iCase, 1};
                iCentre = cases{iCase, 2};
                [values, sigma, dates] = ulmo.grace.gracedeg1(args{:}, SaveData=false, BeQuiet=true);
                testCase.verifyEqual(squeeze(values), [1, 0, -iCentre, 0; 0, 0, 0, 0]);
                testCase.verifyEqual(squeeze(sigma), [1, 0, 10 + iCentre, 0; 0, 0, 0, 0]);
                testCase.verifyEqual(dates, datetime(2020, 1, iCentre + 1));
            end
        end

        function correctionOutputs(testCase, reader, epochCount, useCache)
            % Check the three public outputs for text reads and cache hits.
            testCase.corrections(epochCount);
            [values, sigma, dates] = reader(SaveData=useCache, BeQuiet=true);
            starts = datetime(2020, (1:epochCount)', 1);
            testCase.verifyEqual(dates, starts + (starts + calmonths(1) - starts) / 2);
            testCase.verifyClass(values, 'double');
            testCase.verifyClass(sigma, 'double');
            testCase.verifyEqual(nargout(reader), 3);

            if isequal(reader, @ulmo.grace.gracedeg1)
                positional = {'CSR', 6.3};
                source = {'CSR', 'RL06'};
                traditionalSource = {"CSR", 6.3, 60};
                testCase.verifySize(values, [epochCount, 2, 4]);
                order = [2, 3, 1];
                testCase.verifyEqual(reader('CSR', SaveData=false), values);
            else
                positional = {'TN14'};
                source = "TN14";
                traditionalSource = "TN14";
                testCase.verifySize(values, [epochCount, 2]);
                order = [2, 1];
            end

            testCase.verifySize(sigma, size(values));
            oneOutput = reader(positional{:}, 'BeQuiet', uint8(2), 'SaveData', false, 'ForceNew', false);
            testCase.verifyEqual(oneOutput, values);
            [twoOutputs, second] = reader(source, BeQuiet=true, SaveData=false, ForceNew=false);
            testCase.verifyEqual(twoOutputs, values);
            testCase.verifyEqual(second, sigma);
            [traditional, traditionalSigma, serialDates] = reader(traditionalSource, ...
                TimeFormat="datenum", OutputFormat="traditional", ForceNew=false, SaveData=false);
            testCase.verifyEqual(traditional, permute(values, order));
            testCase.verifyEqual(traditionalSigma, permute(sigma, order));
            testCase.verifyEqual(serialDates, datenum(dates)); %#ok<DATNM>
            testCase.verifyNumElements(dir(fullfile(testCase.Scratch, 'Degree*', '*.mat')), double(useCache));
        end

        function correctionCacheModes(testCase, reader)
            % A complete cache is reusable until a timestamp or forced refresh.
            testCase.corrections(1);
            original = reader(BeQuiet=true);
            file = dir(fullfile(testCase.Scratch, 'Degree*', '*.mat'));
            cachePath = fullfile(file.folder, file.name);
            cached = load(cachePath);
            if isequal(reader, @ulmo.grace.gracedeg1)
                name = 'deg1Plmt';
                textPath = fullfile(file.folder, 'TN-13_GEOC_CSR_RL0603.txt');
            else
                name = 'c2030data';
                textPath = fullfile(file.folder, 'TN-14_C30_C20_GSFC_SLR.txt');
            end
            cached.(name) = original + 1;
            save(cachePath, '-struct', 'cached');
            source = java.io.File(textPath);
            stamp = java.io.File(cachePath).lastModified();
            testCase.assertTrue(source.setLastModified(stamp - 60000));
            testCase.verifyEqual(reader(), cached.(name));
            testCase.assertTrue(source.setLastModified(stamp + 60000));
            testCase.verifyEqual(reader(ForceNew=false), cached.(name));
            testCase.verifyEqual(reader(SaveData=false), original);
            testCase.verifyEqual(load(cachePath), cached);

            % Use the local technical note as the remote response for ForceNew=true.
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            writelines(["function websave(destination, ~)", ...
                "copyfile('response.txt', destination);", "end"], 'websave.m');
            copyfile(textPath, 'response.txt');
            writelines("Stale local source", textPath);
            testCase.assertEqual(which('websave'), fullfile(pwd, 'websave.m'));
            testCase.verifyEqual(reader(ForceNew=true, SaveData=false, BeQuiet=true), original);
            testCase.verifyEqual(load(cachePath), cached);
        end

        function invalidCorrectionSource(testCase)
            % Reject malformed and ambiguous source cells before accessing files.
            testCase.verifyError(@() ulmo.grace.gracedeg1({'CSR'}), 'ULMO:gracedeg1:InvalidSource');
            testCase.verifyError(@() ulmo.grace.gracedeg1({'CSR', 6}, 5), 'ULMO:gracedeg1:InvalidSource');
        end

        function cacheReuseAndForcedRefresh(testCase)
            % Reuse the saved field, then force a refresh at the same path.
            testCase.fixture('CSR', 'RL05', 60, 1, 'legacy', 6378136.3);
            gracePlmt = -999; graceStdPlmt = -999; dates = NaT;
            cachePath = fullfile(testCase.Scratch, testCase.CacheName);
            gravityParam = 3.986004415e14; equatorRadius = 6378136.3;
            save(cachePath, 'gracePlmt', 'graceStdPlmt', 'dates', 'gravityParam', 'equatorRadius');
            cached = ulmo.grace.grace2plmt({'CSR', 'RL05', 60}, 'GRAV', ...
                'ForceNew', false, 'TimeFormat', 'datetime', 'BeQuiet', true);
            testCase.verifyEqual(cached, gracePlmt);
            before = datetime('now', 'TimeZone', 'UTC');
            [p, sigma, dates] = ulmo.grace.grace2plmt({'CSR', 'RL05', 60}, 'GRAV', ...
                'ForceNew', true, 'SaveData', true, 'TimeFormat', 'datetime', 'BeQuiet', true);
            testCase.verifySize(p, [1, 1891, 4]);
            stored = load(cachePath);
            testCase.verifyGreaterThanOrEqual(stored.creationDate, before);
            testCase.verifyLessThanOrEqual(stored.creationDate, datetime('now', 'TimeZone', 'UTC'));
            testCase.verifyEqual(stored.gracePlmt, p);
            testCase.verifyEqual(stored.graceStdPlmt, sigma);
            testCase.verifyEqual(stored.dates, dates);
            testCase.verifyNumElements(dir(fullfile(testCase.Scratch, '*.mat')), 1);
            rmdir(fullfile(testCase.Scratch, 'RL05'), 's');
            [loaded, loadedStd, loadedDates] = ulmo.grace.grace2plmt({'CSR', 'RL05', 60}, 'GRAV', ...
                'ForceNew', false, 'TimeFormat', 'datetime', 'BeQuiet', true);
            testCase.verifyEqual(loaded, p);
            testCase.verifyEqual(loadedStd, sigma);
            testCase.verifyEqual(loadedDates, dates);
        end

        function rebuildsIncompleteCache(testCase, missingVariable)
            % Omitting any required variable triggers a rebuild from source.
            testCase.fixture('CSR', 'RL05', 60, 1, 'legacy', 6378136.3);
            [expected.gracePlmt, expected.graceStdPlmt, expected.dates] = ...
                testCase.process('CSR', 'RL05', 60, 'GRAV', 'TimeFormat', 'datetime');

            cachePath = fullfile(testCase.Scratch, testCase.CacheName);
            testCase.verifyFalse(isfile(cachePath));
            complete = expected;
            complete.gravityParam = 3.986004415e14;
            complete.equatorRadius = 6378136.3;
            partial = rmfield(complete, missingVariable);
            save(cachePath, '-struct', 'partial');
            ulmo.grace.grace2plmt({'CSR', 'RL05', 60}, 'GRAV', ForceNew=false, SaveData=false, BeQuiet=true);
            testCase.verifyEqual(load(cachePath), partial);
            [actual.gracePlmt, actual.graceStdPlmt, actual.dates] = ...
                ulmo.grace.grace2plmt({'CSR', 'RL05', 60}, 'GRAV', ...
                'ForceNew', false, 'SaveData', true, 'TimeFormat', 'datetime', 'BeQuiet', true);

            testCase.verifyEqual(actual, expected);
            saved = load(cachePath);
            testCase.verifyEqual(rmfield(saved, 'creationDate'), complete);
        end
    end

    methods
        function varargout = process(~, center, release, L, unit, varargin)
            [varargout{1:nargout}] = ulmo.grace.grace2plmt({center, release, L}, unit, ...
                'ForceNew', true, 'SaveData', false, 'BeQuiet', true, varargin{:});
        end

        function f = fixture(testCase, center, release, L, month, format, radius, epochYear)
            if nargin < 8
                epochYear = 2020;
            end
            folder = fullfile(testCase.Scratch, release, center);
            if ~isfolder(folder), mkdir(folder); end

            if strcmp(release, 'RL05')

                switch center
                    case 'CSR', suffix = 'UTCSR_0060_0005.txt';
                    case 'GFZ', suffix = 'EIGEN_G---_005a';
                    case 'JPL', suffix = 'JPLEM_0000_0005.txt';
                end

                prefix = 'GSM';
            elseif strcmp(center, 'CSR mascon')
                prefix = 'GSU'; suffix = 'UTCSR_B---_0600.txt';
            elseif L == 96
                prefix = 'GSM'; suffix = 'UTCSR_BB01_0600.txt';
            else
                prefix = 'GSM'; suffix = 'UTCSR_BA01_0600.txt';
            end

            startDate = datetime(epochYear, month, 1, 'Format', 'yyyyMMdd');
            endDate = startDate + calmonths(1);
            f = fullfile(folder, sprintf('%s-2_%d%03d-%d%03d_TEST_%s', prefix, ...
                year(startDate), day(startDate, 'dayofyear'), year(endDate - days(1)), day(endDate - days(1), 'dayofyear'), suffix));
            fid = fopen(f, 'w'); cleanup = onCleanup(@() fclose(fid));

            if strcmp(format, 'legacy')
                fprintf(fid, 'FIRST synthetic GRACE fixture\nEARTH 3.986004415D+14 %.10E\nSHM %d %d\n', radius, L, L);
            else
                fprintf(fid, ['header:\n  non-standard_attributes:\n' ...
                    '    earth_gravity_param:\n      value: 3.986004415e14\n' ...
                    '    mean_equator_radius:\n      value: %.10E\n# End of YAML header\n'], radius);
            end

            [order, degree] = addmon(L);
            first = 1;
            if strcmp(center, 'JPL'), first = 4; end
            records = [degree(first:end), order(first:end), ...
                1e-10 * (degree(first:end) + 1), 1e-11 * order(first:end), ...
                repmat([1e-12 2e-12], numel(order) - first + 1, 1)]';
            fmt = sprintf('GRCOF2 %%d %%d %%.14e %%.14e %%.14e %%.14e %s.0000 %s.0000 nnnn\n', ...
                string(startDate), string(endDate));
            fprintf(fid, fmt, records);
        end

        function corrections(testCase, epochCount)
            arguments
                testCase
                epochCount = 4
            end
            mkdir(fullfile(testCase.Scratch, 'Degree1'));
            mkdir(fullfile(testCase.Scratch, 'Degree2'));
            fid = fopen(fullfile(testCase.Scratch, 'Degree1', 'TN-13_GEOC_CSR_RL0603.txt'), 'w');
            fprintf(fid, 'end of header ===============================================================================\n');

            for month = 1:epochCount
                first = string(datetime(2020, month, 1, 'Format', 'yyyyMMdd'));
                last = string(datetime(2020, month + 1, 1, 'Format', 'yyyyMMdd'));
                fprintf(fid, 'GRCOF2 1 0 1e-10 0 1e-12 0 %s.0000 %s.0000 0\n', first, last);
                fprintf(fid, 'GRCOF2 1 1 2e-10 3e-10 2e-12 3e-12 %s.0000 %s.0000 0\n', first, last);
            end

            fclose(fid);
            fid = fopen(fullfile(testCase.Scratch, 'Degree2', 'TN-14_C30_C20_GSFC_SLR.txt'), 'w');
            fprintf(fid, 'Product:\n');

            for month = 1:epochCount
                first = convertTo(datetime(2020, month, 1), 'modifiedjuliandate');
                last = convertTo(datetime(2020, month + 1, 1), 'modifiedjuliandate');
                fprintf(fid, '%.0f 0 %.16e 0 0.04 %.16e 0 0.05 %.0f 0\n', ...
                    first, -4.841694573200e-4 +2e-10, 9.571647583412e-7 +3e-10, last);
            end

            fclose(fid);
        end
    end
end

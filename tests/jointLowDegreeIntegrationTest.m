%% jointLowDegreeIntegrationTest - Checks joint coefficients across reader and solver boundaries.
% Uses isolated caches and synthetic GRACE fields with signal through degree 3.
%
% Created by
%   2026/10/26, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

classdef jointLowDegreeIntegrationTest < matlab.unittest.TestCase
    properties
        Folder
        Repo
    end

    properties (TestParameter)
        includeC2030 = {false, true}
        unit = {'SD', 'POT', 'GRAV'}
        filtered = {false, true}
        dateCase = {'reordered', 'extra'}
        missingDateCase = {'shifted', 'shorter'}
    end

    methods (TestMethodSetup)
        function configure(testCase)
            import matlab.unittest.fixtures.PathFixture
            import matlab.unittest.fixtures.TemporaryFolderFixture
            testCase.Repo = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(PathFixture(testCase.Repo));
            testCase.applyFixture(PathFixture(fullfile(testCase.Repo, 'toolbox')));
            testCase.applyFixture(PathFixture(fullfile(testCase.Repo, 'tests', 'fixtures')));
            testCase.applyFixture(PathFixture(fullfile(testCase.Repo, 'aux')));
            temp = testCase.applyFixture(TemporaryFolderFixture);
            testCase.Folder = temp.Folder;

            for name = {'GRACEDATA', 'ORIGINALGRACEDATA', 'IFILES', 'GRACE'}
                original = getenv(name{1});
                testCase.addTeardown(@() setenv(name{1}, original));
                setenv(name{1}, temp.Folder);
            end

            testCase.addTeardown(@() clearFixture());

            % The real reader's default freshness check must prefer the seeded cache.
            inputFolder = fullfile(temp.Folder, 'RL06', 'CSR');
            mkdir(inputFolder);
            inputDirectory = java.io.File(inputFolder);
            testCase.assertTrue(inputDirectory.setLastModified(946684800000));

            mkdir(fullfile(temp.Folder, 'EARTHMODELS', 'CONSTANTS'));
            Earth = struct('GM_EGM96', 3.986004415e14, 'a_EGM96', 6378136.3);
            save(fullfile(temp.Folder, 'EARTHMODELS', 'CONSTANTS', 'Earth.mat'), 'Earth');
            mkdir(fullfile(temp.Folder, 'LOVENUMS'));
            loadinggravitationalpotential = fixtureLoveNumbers();
            save(fullfile(temp.Folder, 'LOVENUMS', 'lovenumbers-ISSM.mat'), ...
                'loadinggravitationalpotential');
            mkdir(fullfile(temp.Folder, 'Degree1', 'new'));

            global JOINT_LOW_DEGREE_FIXTURE
            % Only the source fields extend to degree 60. The solver uses degree 3.
            p = zeros(3, 10, 4);
            p(:, :, 1) = repmat([0, 1, 1, 2, 2, 2, 3, 3, 3, 3], 3, 1);
            p(:, :, 2) = repmat([0, 0, 1, 0, 1, 2, 0, 1, 2, 3], 3, 1);
            p(:, :, 3:4) = reshape(1:60, 3, 10, 2) / 10;
            s = p;
            s(:, :, 3:4) = reshape(1:60, 3, 10, 2) / 1000;
            JOINT_LOW_DEGREE_FIXTURE = struct('p', ensureplmdegree(p, 60), ...
                's', ensureplmdegree(s, 60), ...
                'dates', datetime(2003, (1:3)', 15), 'gia', zeros(size(p)), ...
                'coeffs', reshape(1:21, 3, 7), 'coeffStds', reshape(1:21, 3, 7) / 100, ...
                'solverDates', datetime(2003, (1:3)', 15), ...
                'locs', [2, 1; 3, 1; 3, 2; 4, 1; 7, 1; 5, 1; 5, 2]);
        end
    end

    methods (Test)
        function rejectsNoncanonicalTextOptions(testCase)
            id = 'MATLAB:validators:mustBeMember';
            testCase.verifyError(@() ulmo.grace.grace2plmt(TimeFormat="DATENUM"), id);
            testCase.verifyError(@() ulmo.grace.grace2plmt(OutputFormat="trad"), id);
            testCase.verifyError(@() grace2slept_new(TimeFormat="DATENUM"), id);
            testCase.verifyError(@() grace2slept_new(OutputFormat="trad"), id);
            testCase.verifyError(@() ulmo.sle.solveDegree1(Method="uni"), id);
            testCase.verifyError(@() ulmo.sle.solveDegree1(Unit="grav"), id);
        end

        function rejectsEmptyInputs(testCase)
            sizeError = 'MATLAB:validation:IncompatibleSize';
            emptyError = 'MATLAB:validators:mustBeNonempty';
            testCase.verifyError(@() ulmo.sle.solveDegree1({'CSR', 'RL06', 60}, []), sizeError);
            testCase.verifyError(@() ulmo.sle.solveDegree1(OceanKernel=[]), emptyError);
            testCase.verifyError(@() ulmo.grace.grace2plmt({'CSR', 'RL06', 60}, []), sizeError);
            testCase.verifyError(@() ulmo.grace.grace2plmt(TimeRange=[]), emptyError);
            testCase.verifyError(@() grace2slept_new(SaveData=[]), sizeError);
            testCase.verifyError(@() grace2slept_new(RecomputeDegree1=[]), 'ULMO:mustBeGraceRecomputation:InvalidInput');
            testCase.verifyError(@() grace2trend('greenland', 3, datetime(2003, [1 2], 15), []), emptyError);
        end

        function rejectsOtherProductForms(testCase)
            % Product validation must precede reads and writes to the GRACE cache.
            product = {'CSR', 'RL06', 60};
            domain = ulmo.GeoRegion('alloceans');
            dates = datetime(2003, [1 2], 15);
            badProduct = 'ULMO:mustBeGraceSHProduct:InvalidProduct';
            unsupported = 'ULMO:resolveGraceSHProduct:UnsupportedProduct';
            testCase.verifyError(@() ulmo.grace.grace2plmt(product{:}), 'MATLAB:TooManyInputs');
            testCase.verifyError(@() ulmo.sle.solveDegree1(product{:}), 'MATLAB:TooManyInputs');
            testCase.verifyError(@() grace2slept_new(product{:}), badProduct);
            testCase.verifyError(@() grace2trend(domain, 3, dates, 1, product{:}), 'MATLAB:TooManyInputs');
            invalidCases = {
                {'CSR', 6, 60},       'MATLAB:validators:mustBeTextScalar'
                {'CSR', 6.3, 60},     'MATLAB:validators:mustBeTextScalar'
                {'CSR', 'RL06'},      badProduct
                {'CSR', 'RL07', 60},  unsupported
                {'CSR', 'RL04', 60},  unsupported
                {'CSR mascon', 'RL05', 720}, unsupported
                {'CSR', 'RL06', -1},  'MATLAB:expectedPositive'
                {'unknown','RL06',60}, 'MATLAB:unrecognizedStringChoice'};
            for iProduct = 1:size(invalidCases, 1)
                invalid = invalidCases{iProduct, 1};
                testCase.verifyError(@() ulmo.grace.grace2plmt(invalid), 'MATLAB:validation:UnableToConvert');
                testCase.verifyError(@() ulmo.sle.solveDegree1(invalid), 'MATLAB:validation:UnableToConvert');
                calls = {@() grace2slept_new(invalid), @() grace2trend(domain, 3, dates, 1, invalid)};
                for iCall = 1:numel(calls)
                    testCase.verifyError(calls{iCall}, invalidCases{iProduct, 2});
                end
            end
            testCase.verifyEmpty(dir(fullfile(testCase.Folder, '*.mat')));
        end

        function rejectsUnsupportedDegreeBeforeCacheLookup(testCase)
            % Seed complete caches for a degree that CSR RL06 does not supply.
            product = {'CSR', 'RL06', 90};
            domain = ulmo.GeoRegion('alloceans');
            dates = datetime(2005, 1, [1; 31]);
            gracePlmt = zeros(2, addmup(90), 4);
            graceStdPlmt = gracePlmt;
            gravityParam = 3.986004415e14;
            equatorRadius = 6378136.3;
            save(fullfile(testCase.Folder, 'CSR0690.mat'), ...
                'gracePlmt', 'graceStdPlmt', 'dates', 'gravityParam', 'equatorRadius');

            coeffs = ones(2, 3);
            coeffStds = coeffs / 10;
            name = sprintf('CSR0690-ICE6GD-Ld90_Ls3-%s-uniform-SD.mat', domain.Id);
            save(fullfile(testCase.Folder, 'Degree1', 'new', name), 'coeffs', 'coeffStds', 'dates');

            folder = fullfile(testCase.Folder, 'SlepianExpansions');
            mkdir(folder);
            slept = [1; 2];
            stdSlept = slept / 10;
            name = sprintf('grace2slept-CSR0690-%s-3-1-GRAV.mat', domain.Id);
            save(fullfile(folder, name), 'slept', 'stdSlept', 'dates');

            folder = fullfile(testCase.Folder, 'GRACE2TREND');
            mkdir(folder);
            G2T = struct('Region', domain, 'L', 3, 'TimeRange', dates.', ...
                'Product', {product}, 'Corrections', {{false, false, "none"}}, ...
                'Date', dates.', 'Total', slept.', 'TotalError', 0, 'TotalFit', [], ...
                'FitParams', [], 'FitParamErrors', []);
            save(fullfile(folder, 'grace2trend-alloceans.mat'), 'G2T');

            id = 'MATLAB:validation:UnableToConvert';
            opts = {'Deg1Correction', false, 'C2030Correction', "none"};
            testCase.verifyError(@() ulmo.grace.grace2plmt(product, 'GRAV', opts{:}, ForceNew=false), id);
            testCase.verifyError(@() ulmo.sle.solveDegree1(product, Lsle=3, OceanDomain=domain, ...
                Method="uniform", C2030Correction="none"), id);
            id = 'ULMO:resolveGraceSHProduct:UnsupportedProduct';
            testCase.verifyError(@() grace2slept_new(product, domain, 3, opts{:}, Truncation=1, Unit="GRAV"), id);
            testCase.verifyError(@() grace2trend(domain, 3, dates.', 1, product, opts{:}, GIACorrection=false), id);
        end

        function rl05ProductAcrossFunctions(testCase)
            % Use text release labels, the effective source degree and release defaults on cache hits.
            domain = ulmo.GeoRegion('alloceans');
            requested = {"JPL", "RL05", 90};
            product = {'JPL', 'RL05', 90};
            dates = datetime(2005, 1, [1 31]);
            folder = fullfile(testCase.Folder, 'GRACE2TREND');
            mkdir(folder);
            G2T = struct('Region', domain, 'L', 3, 'TimeRange', dates, ...
                'Product', {product}, 'Corrections', {{false, false, "none"}}, ...
                'Date', dates, 'Total', [1 2], 'TotalError', 0, 'TotalFit', [], ...
                'FitParams', [], 'FitParamErrors', []);
            save(fullfile(folder, 'grace2trend-alloceans.mat'), 'G2T');
            options = {'GIACorrection', false, 'Normalisation', false};
            [~, total] = grace2trend(domain, 3, dates, 1, requested, options{:});
            testCase.verifyEqual(total, G2T.Total);
            [~, total] = grace2trend(domain, 3, dates, 1, requested, options{:}, ...
                Deg1Correction=false, C2030Correction="none");
            testCase.verifyEqual(total, G2T.Total);

            folder = fullfile(testCase.Folder, 'SlepianExpansions');
            mkdir(folder);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('GRACE', testCase.Folder));
            dates = dates(:);
            slept = [1; 2];
            stdSlept = slept / 10;
            name = sprintf('grace2slept-JPL0590-%s-3-1-GRAV.mat', domain.Id);
            save(fullfile(folder, name), 'slept', 'stdSlept', 'dates');
            actual = grace2slept_new(requested, domain, 3, Truncation=1, Unit="GRAV");
            testCase.verifyEqual(actual, slept);

            dates = dates(1);
            coeffs = ones(1, 3);
            coeffStds = coeffs / 10;
            name = sprintf('JPL0590-ICE6GD-Ld90_Ls3-%s-uniform-SD.mat', domain.Id);
            save(fullfile(testCase.Folder, 'Degree1', 'new', name), 'coeffs', 'coeffStds', 'dates');
            actual = ulmo.sle.solveDegree1(requested, Lsle=3, OceanDomain=domain, Method="uniform");
            testCase.verifyEqual(actual, coeffs);

            id = 'ULMO:grace2plmt:UnsupportedCorrection';
            testCase.verifyError(@() ulmo.grace.grace2plmt(product, Deg1Correction=true), id);
            testCase.verifyError(@() grace2slept_new(product, domain, 3, Deg1Correction=true), id);
            testCase.verifyError(@() grace2trend(domain, 3, G2T.TimeRange, 1, product, Deg1Correction=true), id);
        end

        function trendAcceptsProductCell(testCase)
            % The cached record identifies the product passed in the fifth position.
            domain = ulmo.GeoRegion('alloceans');
            dates = datetime(2003, [1 2], 15);
            product = {'GFZ', 'RL06', 60};
            folder = fullfile(testCase.Folder, 'GRACE2TREND');
            mkdir(folder);
            G2T = struct('Region', domain, 'L', 3, 'TimeRange', dates, ...
                'Product', {product}, 'Corrections', {{false, true, "TN14"}}, ...
                'Date', dates, 'Total', [1 2], 'TotalError', 0, 'TotalFit', [], ...
                'FitParams', [], 'FitParamErrors', []);
            save(fullfile(folder, 'grace2trend-alloceans.mat'), 'G2T');
            opts = {'GIACorrection', false, 'Normalisation', false, 'SaveData', false};
            [~, positional] = grace2trend(domain, 3, dates, 1, product, opts{:});
            testCase.verifyEqual(positional, G2T.Total);
            testCase.verifyError(@() grace2trend(domain, 3, dates, 1, product, opts{:}, ...
                DataProduct=product), 'MATLAB:TooManyInputs');
        end

        function forwardsRecomputationPreset(testCase)
            % The preset supplies the selected product once and uses Lsle=180.
            global JOINT_LOW_DEGREE_FIXTURE
            testCase.seedGraceCache();
            domain = ulmo.GeoRegion('alloceans', 'Buffer', 0.5);
            dates = JOINT_LOW_DEGREE_FIXTURE.dates;
            coeffStds = JOINT_LOW_DEGREE_FIXTURE.coeffStds(:, 1:3);
            presets = {true, 'Caron'};
            models = ["ICE6GD", "Caron"];
            for iModel = 1:2
                coeffs = iModel * JOINT_LOW_DEGREE_FIXTURE.coeffs(:, 1:3);
                name = sprintf('CSR0660_TN14-%s-Ld60_Ls180-%s-SLFrot-SD.mat', models(iModel), domain.Id);
                save(fullfile(testCase.Folder, 'Degree1', 'new', name), 'coeffs', 'coeffStds', 'dates');
                field = ulmo.grace.grace2plmt({"CSR", "RL06", 60}, RecomputeDegree1=presets{iModel}, ...
                    ForceNew=false, SaveData=false, BeQuiet=true);
                testCase.verifyEqual(field(:, 2, 3), coeffs(:, 1));
                testCase.verifyEqual(field(:, 3, 3:4), reshape(coeffs(:, 2:3), [], 1, 2));
            end
        end

        function realSolverPreservesDates(testCase, dateCase)
            % Exercise date matching without replacing either reader or solver.
            global JOINT_LOW_DEGREE_FIXTURE
            testCase.seedGraceCache();
            f = JOINT_LOW_DEGREE_FIXTURE;
            coeffs = f.coeffs;
            coeffStds = f.coeffStds;
            dates = f.dates;
            order = [3, 1, 2];

            if strcmp(dateCase, 'extra')
                coeffs(4, :) = 100 + (1:7);
                coeffStds(4, :) = 1 + (1:7) / 100;
                dates(4) = datetime(2003, 4, 15);
                order = [4, 3, 1, 2];
            end

            coeffs = coeffs(order, :);
            coeffStds = coeffStds(order, :);
            dates = dates(order);
            testCase.seedJointCache(coeffs, coeffStds, dates);
            opts = solverOptions(true);
            [actual, actualStd, actualDates, field, locs] = ...
                ulmo.sle.solveDegree1({'CSR', 'RL06', 60}, opts{:});
            testCase.verifyEqual(actual, coeffs);
            testCase.verifyEqual(actualStd, coeffStds);
            testCase.verifyEqual(actualDates, dates);
            testCase.verifyEqual(locs, f.locs);
            expectedField = f.p;
            expectedStd = f.s;

            for k = 1:7
                expectedField(:, f.locs(k, 1), 2 + f.locs(k, 2)) = f.coeffs(:, k);
                expectedStd(:, f.locs(k, 1), 2 + f.locs(k, 2)) = f.coeffStds(:, k);
            end

            testCase.verifyEqual(field, expectedField, 'RelTol', 1e-13);
            [readerField, readerStd, readerDates] = readJoint();
            testCase.verifyEqual(readerField, expectedField, 'RelTol', 1e-13);
            testCase.verifyEqual(readerStd, expectedStd, 'RelTol', 1e-13);
            testCase.verifyEqual(readerDates, f.dates);
        end

        function realSolverRejectsMissingDates(testCase, missingDateCase)
            % Detect missing coverage even when both caches have the same row count.
            global JOINT_LOW_DEGREE_FIXTURE
            testCase.seedGraceCache();
            f = JOINT_LOW_DEGREE_FIXTURE;
            coeffs = f.coeffs;
            coeffStds = f.coeffStds;
            dates = f.dates;

            if strcmp(missingDateCase, 'shifted')
                dates = dates + calmonths(1);
            else
                dates(2) = [];
                coeffs(2, :) = [];
                coeffStds(2, :) = [];
            end

            testCase.seedJointCache(coeffs, coeffStds, dates);
            testCase.verifyError(@() readJoint(), 'ULMO:MissingLowDegreeDates');
        end

        function insertsCoefficientsByDate(testCase, dateCase)
            global JOINT_LOW_DEGREE_FIXTURE
            testCase.installFixtures('jointlowdegreereader');
            testCase.assertEqual(which('ulmo.grace.grace2plmt'), ...
                fullfile(testCase.Repo, 'toolbox', '+ulmo', '+grace', 'grace2plmt.m'));
            testCase.seedGraceCache();
            f = JOINT_LOW_DEGREE_FIXTURE;

            if strcmp(dateCase, 'reordered')
                order = [3, 1, 2];
            else
                order = [4, 3, 1, 2];
                f.coeffs(4, :) = 100 + (1:7);
                f.coeffStds(4, :) = 1 + (1:7) / 100;
            end

            allDates = datetime(2003, (1:4)', 15);
            JOINT_LOW_DEGREE_FIXTURE.coeffs = f.coeffs(order, :);
            JOINT_LOW_DEGREE_FIXTURE.coeffStds = f.coeffStds(order, :);
            JOINT_LOW_DEGREE_FIXTURE.solverDates = allDates(order);
            [actual, actualStd, dates] = readJoint();
            expected = f.p;
            expectedStd = f.s;

            for k = 1:7
                expected(:, f.locs(k, 1), 2 + f.locs(k, 2)) = f.coeffs(1:3, k);
                expectedStd(:, f.locs(k, 1), 2 + f.locs(k, 2)) = f.coeffStds(1:3, k);
            end

            % Whole-array comparison also checks that unrelated fields are untouched.
            testCase.verifyEqual(actual, expected, 'RelTol', 1e-13);
            testCase.verifyEqual(actualStd, expectedStd, 'RelTol', 1e-13);
            testCase.verifyEqual(dates, f.dates);
        end

        function rejectsMissingSolverDates(testCase)
            global JOINT_LOW_DEGREE_FIXTURE
            testCase.installFixtures('jointlowdegreereader');
            testCase.seedGraceCache();
            JOINT_LOW_DEGREE_FIXTURE.solverDates(2) = [];
            JOINT_LOW_DEGREE_FIXTURE.coeffs(2, :) = [];
            JOINT_LOW_DEGREE_FIXTURE.coeffStds(2, :) = [];
            testCase.verifyError(@() readJoint(), 'ULMO:MissingLowDegreeDates');
        end

        function solverUsesSelectedInput(testCase)
            % Both GRACE reads use the caller's series. Each solve has its own cache.
            global JOINT_LOW_DEGREE_FIXTURE
            testCase.installFixtures('jointlowdegreesolver');
            opts = solverOptions(false);
            product = {'CSR', 'RL06', 60};
            for series = ["TN14", "TN11e", "none"]
                JOINT_LOW_DEGREE_FIXTURE.readSelections = {};
                [value, sigma, ~, field] = ulmo.sle.solveDegree1(product, opts{:}, ...
                    C2030Correction=series);
                selection = {false, series};
                testCase.verifyEqual(JOINT_LOW_DEGREE_FIXTURE.readSelections, {selection, selection});
                JOINT_LOW_DEGREE_FIXTURE.readSelections = {};
                [cached, cachedStd, ~, cachedField] = ulmo.sle.solveDegree1(product, opts{:}, ...
                    C2030Correction=series);
                testCase.verifyEqual(JOINT_LOW_DEGREE_FIXTURE.readSelections, {selection});
                testCase.verifyEqual(cached, value);
                testCase.verifyEqual(cachedStd, sigma);
                testCase.verifyEqual(cachedField, field);
            end
            files = dir(fullfile(testCase.Folder, 'Degree1', 'new', '*.mat'));
            domain = ulmo.GeoRegion('alloceans');
            suffix = "-ICE6GD-WC21S21-Ld3_Ls3-" + domain.Id + "-uniform-SD.mat";
            testCase.verifyEqual(sort(string({files.name})), ...
                sort(["CSR0660_TN14", "CSR0660_TN11e", "CSR0660"] + suffix));
        end

        function pairedSolverReusesOneCache(testCase)
            % Supply the original GRACE field without any SLR files.
            testCase.seedGraceCache();
            delete(fullfile(testCase.Folder, 'CSR0660-TN14.mat'), ...
                fullfile(testCase.Folder, 'CSR0660-TN13_TN14.mat'));
            testCase.installFixtures('jointlowdegreesolver', {'ulmo.gia.gia2plmt', 'ulmo.slepian.kernelcp'});
            product = {'CSR', 'RL06', 60};
            domain = ulmo.GeoRegion('alloceans');
            args = {product, 3, 'Lsle', 3, 'OceanDomain', domain, 'Method', 'uniform', ...
                'IncludeC2030', true, 'BeQuiet', true};
            folder = fullfile(testCase.Folder, 'Degree1', 'new');
            suffix = "-Ld3_Ls3-" + domain.Id + "-uniform-SD.mat";
            % Old single-coefficient caches contain different columns.
            coeffs = NaN; coeffStds = NaN; dates = NaT;
            for oldFlag = ["C20", "C30"]
                save(fullfile(folder, "CSRRL0660_ICE6GD-W" + oldFlag + suffix), ...
                    'coeffs', 'coeffStds', 'dates');
            end

            [values, sigma, dates, field, locations] = ulmo.sle.solveDegree1(args{:}, C2030Correction="TN11e");
            testCase.verifyEqual(locations, [2 1; 3 1; 3 2; 4 1; 7 1]);
            testCase.verifyTrue(all(isfinite(values), 'all'));
            testCase.verifyTrue(all(isfinite(sigma), 'all'));
            path = fullfile(folder, "CSR0660-ICE6GD-WC2030" + suffix);
            before = load(path, 'creationDate');
            for selection = ["TN14", "none"]
                [cached, cachedStd, cachedDates, cachedField] = ulmo.sle.solveDegree1(args{:}, C2030Correction=selection);
                testCase.verifyEqual(cached, values);
                testCase.verifyEqual(cachedStd, sigma);
                testCase.verifyEqual(cachedDates, dates);
                testCase.verifyEqual(cachedField, field);
            end
            testCase.verifyEqual(load(path, 'creationDate'), before);
            testCase.verifyNumElements(dir(fullfile(folder, '*.mat')), 3);
        end

        function masconSourceDegreeAndUncertainty(testCase)
            % Only C30 contributes. Its formal standard deviation varies by epoch.
            global JOINT_LOW_DEGREE_FIXTURE %#ok<GVMIS>
            testCase.installFixtures('jointlowdegreesolver');
            field = ensureplmdegree(JOINT_LOW_DEGREE_FIXTURE.p, 720);
            field(:, :, 3:4) = 0;
            JOINT_LOW_DEGREE_FIXTURE.p = field;
            JOINT_LOW_DEGREE_FIXTURE.s = field;
            JOINT_LOW_DEGREE_FIXTURE.p(:, 7, 3) = [2; -2; 2];
            JOINT_LOW_DEGREE_FIXTURE.s(:, 7, 3) = [0; 0.5; 1];
            JOINT_LOW_DEGREE_FIXTURE.readSelections = {};

            domain = ulmo.GeoRegion('alloceans');
            opts = {'Lsle', 3, 'OceanDomain', domain, 'Method', 'uniform', ...
                'C2030Correction', 'none', 'BeQuiet', true};
            testCase.verifyError(@() ulmo.sle.solveDegree1({'CSR mascon', 'RL06', 60}, opts{:}), ...
                'MATLAB:validation:UnableToConvert');
            [values, sigma, dates] = ulmo.sle.solveDegree1({'csr mascon', 'rl06', 720}, opts{:});
            testCase.verifyEqual(dates, JOINT_LOW_DEGREE_FIXTURE.dates);
            testCase.verifyGreaterThan(abs(values(1, :)), zeros(1, 3));
            testCase.verifyEqual(values(2, :), -values(1, :));
            testCase.verifyEqual(sigma, [0; 0.25; 0.5] .* abs(values), RelTol=1e-13);

            % Explicit degree 720 must reuse the same solution without a second read.
            product = ulmo.grace.GRACESHProduct({'CSR mascon', 'RL06', 720});
            [cached, cachedStd, cachedDates] = ulmo.sle.solveDegree1(product, 720, opts{:});
            testCase.verifyEqual(cached, values);
            testCase.verifyEqual(cachedStd, sigma);
            testCase.verifyEqual(cachedDates, dates);
            testCase.verifyEqual(JOINT_LOW_DEGREE_FIXTURE.readSelections, {{false, "none"}});
            [fresh, freshStd] = ulmo.sle.solveDegree1(product, 720, opts{:}, ForceNew=true, SaveData=false);
            testCase.verifyEqual(fresh, values);
            testCase.verifyEqual(freshStd, sigma);

            % Truncation at degree 2 removes C30 while Lsle stays at degree 3.
            [truncated, truncatedStd] = ulmo.sle.solveDegree1(product, 2, opts{:});
            testCase.verifyEqual(truncated, zeros(3, 3));
            testCase.verifyEqual(truncatedStd, zeros(3, 3));
            files = dir(fullfile(testCase.Folder, 'Degree1', 'new', '*.mat'));
            names = "CSRmascon06720-ICE6GD-Ld" + [2, 720] + "_Ls3-" + domain.Id + "-uniform-SD.mat";
            testCase.verifyEqual(sort(string({files.name})), sort(names));
        end

        function usesRl05SourceBandwidth(testCase)
            % JPL RL05 uses a degree-90 source even when the solve uses degree 3.
            domain = ulmo.GeoRegion('alloceans');
            coeffs = ones(1, 3);
            coeffStds = coeffs / 10;
            dates = datetime(2005, 1, 15);
            filename = sprintf('JPL0590-ICE6GD-Ld3_Ls3-%s-uniform-SD.mat', domain.Id);
            save(fullfile(testCase.Folder, 'Degree1', 'new', filename), 'coeffs', 'coeffStds', 'dates');
            args = {{'JPL', 'RL05', 90}, 3, 'Lsle', 3, 'OceanDomain', domain, 'Method', 'uniform', 'BeQuiet', true};
            [actual, sigma] = ulmo.sle.solveDegree1(args{:});
            testCase.verifyEqual(actual, coeffs);
            testCase.verifyEqual(sigma, coeffStds);
        end

        function solverIgnoresInputDegreeOne(testCase)
            global JOINT_LOW_DEGREE_FIXTURE
            testCase.installFixtures('jointlowdegreesolver');
            opts = solverOptions(false);
            args = [{{'CSR', 'RL06', 60}}, opts, {'ForceNew', true, 'SaveData', false}];
            [value, sigma, dates, field] = ulmo.sle.solveDegree1(args{:});
            % Missing C10, C11, S11 and their uncertainties cannot affect a fresh solve.
            JOINT_LOW_DEGREE_FIXTURE.p(:, 2:3, 3) = NaN;
            JOINT_LOW_DEGREE_FIXTURE.p(:, 3, 4) = NaN;
            JOINT_LOW_DEGREE_FIXTURE.s(:, 2:3, 3) = NaN;
            JOINT_LOW_DEGREE_FIXTURE.s(:, 3, 4) = NaN;
            [actual, actualStd, actualDates, actualField] = ulmo.sle.solveDegree1(args{:});
            testCase.verifyEqual(actual, value);
            testCase.verifyEqual(actualStd, sigma);
            testCase.verifyEqual(actualDates, dates);
            testCase.verifyEqual(actualField, field);
        end

        function projectionKeepsSelectionsSeparate(testCase)
            testCase.installFixtures('jointlowdegreereader');
            testCase.seedGraceCache();
            defaultPath = fullfile(testCase.Folder, 'CSR0660-TN13_TN14.mat');
            other = load(defaultPath);
            other.gracePlmt(:, 4, 3) = 2 * other.gracePlmt(:, 4, 3);
            other.graceStdPlmt(:, 4, 3) = 3 * other.graceStdPlmt(:, 4, 3);
            otherPath = fullfile(testCase.Folder, 'CSR0660-TN13_TN11e.mat');
            save(otherPath, '-struct', 'other');

            % An identity basis exposes the two fields directly in harmonic order.
            domain = ulmo.GeoRegion('alloceans');
            folder = fullfile(testCase.Folder, 'GLMALPHA');
            mkdir(folder);
            writeBasisFixture(folder, domain.Id, eye(16), (16:-1:1)', 16);
            args = {{'CSR', 'RL06', 60}, domain, 3, 0, 0, 0, 'BeQuiet', true};
            [ordinary, sigma] = grace2slept_new(args{:});
            [otherField, otherStd] = grace2slept_new(args{:}, C2030Correction="TN11e");
            testCase.verifyNotEqual(otherField, ordinary);
            testCase.verifyNotEqual(otherStd, sigma);
            global JOINT_LOW_DEGREE_FIXTURE
            JOINT_LOW_DEGREE_FIXTURE.solverSeries = "";
            recomputed = grace2slept_new(args{:}, C2030Correction="TN11e", RecomputeDegree1=true);
            testCase.verifyEqual(JOINT_LOW_DEGREE_FIXTURE.solverSeries, "TN11e");
            testCase.verifyNotEqual(recomputed, otherField);
            testCase.verifyEqual(load(otherPath), other);
            delete(defaultPath, otherPath);
            testCase.verifyError(@() grace2slept_new(args{:}, C2030Correction=[]), ...
                'MATLAB:validation:IncompatibleSize');
            [cached, cachedStd] = grace2slept_new(args{:}, C2030Correction="TN11e");
            testCase.verifyEqual(cached, otherField);
            testCase.verifyEqual(cachedStd, otherStd);
        end

        function trendLooksUpRequestedSeries(testCase)
            % A legacy Boolean record can coexist with records for both named series.
            folder = fullfile(testCase.Folder, 'GRACE2TREND');
            mkdir(folder);
            domain = ulmo.GeoRegion('alloceans');
            dates = datetime(2003, [1 2], 15);
            product = {'CSR', 'RL06', 60};
            selections = {{false, true, true, true}, {false, true, "TN14"}, {false, true, "TN11e"}};
            for iRecord = 1:3
                G2T(iRecord) = struct('Region', domain, 'L', 3, 'TimeRange', dates, ...
                    'Product', {product}, 'Corrections', {selections{iRecord}}, 'Date', dates, ...
                    'Total', iRecord, 'TotalError', 0, 'TotalFit', [], 'FitParams', [], 'FitParamErrors', []);
            end
            save(fullfile(folder, 'grace2trend-alloceans.mat'), 'G2T');
            args = {domain, 3, dates, 1, product, 'GIACorrection', false, 'Normalisation', false};
            [~, defaultValue] = grace2trend(args{:});
            [~, csrValue] = grace2trend(args{:}, C2030Correction="TN11e");
            testCase.verifyEqual([defaultValue csrValue], [2 3]);
        end

        function restoresNonzeroGia(testCase, includeC2030)
            global JOINT_LOW_DEGREE_FIXTURE
            testCase.installFixtures('jointlowdegreesolver');
            testCase.assertEqual(which('ulmo.sle.solveDegree1'), ...
                fullfile(testCase.Repo, 'toolbox', '+ulmo', '+sle', 'solveDegree1.m'));
            opts = solverOptions(includeC2030);
            [baseline, baselineStd, dates] = ulmo.sle.solveDegree1({'CSR', 'RL06', 60}, ...
                opts{:}, 'ForceNew', true, 'SaveData', false);
            gia = JOINT_LOW_DEGREE_FIXTURE.gia;
            gia(:, :, 3:4) = reshape(1:60, 3, 10, 2) / 20;
            JOINT_LOW_DEGREE_FIXTURE.gia = gia;
            % Keep the corrected forcing identical to baseline. Nonzero GIA at
            % degrees 0/1 must be ignored, while estimated higher degrees return.
            rows = 4:addmup(3);
            JOINT_LOW_DEGREE_FIXTURE.p(:, rows, 3:4) = ...
                JOINT_LOW_DEGREE_FIXTURE.p(:, rows, 3:4) + gia(:, rows, 3:4);
            [actual, actualStd, actualDates] = ulmo.sle.solveDegree1({'CSR', 'RL06', 60}, ...
                opts{:}, 'ForceNew', true, 'SaveData', false);
            locs = expectedLocations(includeC2030);
            expected = baseline;

            for k = 4:size(locs, 1)
                expected(:, k) = expected(:, k) + gia(:, locs(k, 1), 2 + locs(k, 2));
            end

            testCase.verifyEqual(actual, expected, 'AbsTol', 1e-12);
            testCase.verifyEqual(actualStd, baselineStd, 'AbsTol', 1e-12);
            testCase.verifyEqual(actualDates, dates);
        end

        function formatsMixedDegreeOutputs(testCase, includeC2030, unit, filtered)
            global JOINT_LOW_DEGREE_FIXTURE
            % Use the real reader and solver together, backed only by synthetic caches.
            testCase.assertEqual(which('ulmo.sle.solveDegree1'), ...
                fullfile(testCase.Repo, 'toolbox', '+ulmo', '+sle', 'solveDegree1.m'));
            testCase.assertEqual(which('ulmo.grace.grace2plmt'), ...
                fullfile(testCase.Repo, 'toolbox', '+ulmo', '+grace', 'grace2plmt.m'));
            testCase.seedGraceCache();
            [locs, degrees] = expectedLocations(includeC2030);
            n = size(locs, 1);
            coeffs = reshape(1:3 * n, 3, n) .* (-1) .^ (1:n);
            coeffStds = reshape(1:3 * n, 3, n) / 100;
            dates = JOINT_LOW_DEGREE_FIXTURE.dates;
            domain = ulmo.GeoRegion('alloceans');
            if includeC2030
                prefix = 'CSR0660-ICE6GD-WC2030C21S21';
            else
                prefix = 'CSR0660_TN14-ICE6GD-WC21S21';
            end
            filename = sprintf('%s-Ld3_Ls3-%s-uniform-SD.mat', prefix, domain.Id);
            save(fullfile(testCase.Folder, 'Degree1', 'new', filename), 'coeffs', 'coeffStds', 'dates');
            opts = solverOptions(includeC2030);
            keep = 1:3;

            if filtered
                keep = 2:3;
                opts = [opts, {'TimeRange', dates([2, 3])}];
            end

            [actual, actualStd, actualDates, actualPlmt, actualLocs] = ...
                ulmo.sle.solveDegree1({'CSR', 'RL06', 60}, opts{:}, 'Unit', unit);
            factors = densityFactors(degrees, unit);
            expected = coeffs(keep, :) .* factors;
            expectedStd = coeffStds(keep, :) .* abs(factors);
            expectedPlmt = convertField(JOINT_LOW_DEGREE_FIXTURE.p, unit);
            expectedPlmt = expectedPlmt(keep, :, :);

            for k = 1:n
                expectedPlmt(:, locs(k, 1), 2 + locs(k, 2)) = expected(:, k);
            end

            testCase.verifyEqual(actual, expected, 'RelTol', 1e-13);
            testCase.verifyEqual(actualStd, expectedStd, 'RelTol', 1e-13);
            testCase.verifyEqual(actualDates, dates(keep));
            testCase.verifyEqual(actualLocs, locs);
            testCase.verifyEqual(actualPlmt, expectedPlmt, 'RelTol', 1e-13);
            [fourC, fourS, fourDates, fourPlmt] = ...
                ulmo.sle.solveDegree1({'CSR', 'RL06', 60}, opts{:}, 'Unit', unit);
            testCase.verifyEqual(fourC, actual);
            testCase.verifyEqual(fourS, actualStd);
            testCase.verifyEqual(fourDates, actualDates);
            testCase.verifyEqual(fourPlmt, actualPlmt);
        end
    end

    methods (Access = private)
        function seedJointCache(testCase, coeffs, coeffStds, dates)
            domain = ulmo.GeoRegion('alloceans');
            filename = sprintf('CSR0660-ICE6GD-WC2030C21S21-Ld3_Ls3-%s-uniform-SD.mat', domain.Id);
            save(fullfile(testCase.Folder, 'Degree1', 'new', filename), ...
                'coeffs', 'coeffStds', 'dates');
        end

        function installFixtures(testCase, group, varargin)
            folder = fullfile(testCase.Folder, group);
            mkdir(folder);
            installSolverFixtures(testCase, folder, string(group), varargin{:});
        end

        function seedGraceCache(testCase)
            global JOINT_LOW_DEGREE_FIXTURE
            gracePlmt = convertField(JOINT_LOW_DEGREE_FIXTURE.p, 'GRAV');
            graceStdPlmt = convertField(JOINT_LOW_DEGREE_FIXTURE.s, 'GRAV');
            dates = JOINT_LOW_DEGREE_FIXTURE.dates;
            gravityParam = 3.986004415e14;
            equatorRadius = 6378136.3;
            for name = ["CSR0660-TN13_TN14.mat", "CSR0660-TN14.mat", "CSR0660.mat"]
                save(fullfile(testCase.Folder, name), ...
                    'gracePlmt', 'graceStdPlmt', 'dates', 'gravityParam', 'equatorRadius');
            end
        end
    end
end

function opts = solverOptions(c2030)
    opts = {3, 'Lsle', 3, 'OceanDomain', ulmo.GeoRegion('alloceans'), 'Method', 'uniform', ...
        'IncludeC2030', double(c2030), 'IncludeC21S21', 1, 'BeQuiet', true};
end

function varargout = readJoint()
    opts = solverOptions(true);
    [varargout{1:nargout}] = ulmo.grace.grace2plmt({'CSR', 'RL06', 60}, 'SD', ...
        'RecomputeDegree1', opts, 'TimeFormat', 'datetime', ...
        'ForceNew', false, 'SaveData', false, 'BeQuiet', true);
end

function [locs, degrees] = expectedLocations(c2030)
    % Explicit harmonic locations, independent of ulmo.sle.locateLowDegreeCoefficients.
    locs = [2, 1; 3, 1; 3, 2];
    degrees = [1, 1, 1];

    if c2030
        locs = [locs; 4, 1; 7, 1];
        degrees = [degrees, 2, 3];
    end

    locs = [locs; 5, 1; 5, 2];
    degrees = [degrees, 2, 2];
end

function love = fixtureLoveNumbers()
    love = zeros(61, 1);
    love(1:4) = [0; .021; - .2; - .3];
end

function factors = densityFactors(degrees, unit)
    % Analytic SD conversion for the fixture's Love numbers and Earth constants.
    love = fixtureLoveNumbers().';
    factors = ones(size(degrees));

    if ~strcmp(unit, 'SD')
        factors = 3/5517 .* (1 + love(degrees + 1)) ./ (2 * degrees + 1);

        if strcmp(unit, 'GRAV')
            factors = factors / 6378136.3;
        end
    end
end

function p = convertField(p, unit)
    factors = densityFactors(p(1, :, 1), unit);
    p(:, :, 3:4) = p(:, :, 3:4) .* factors;
end

function clearFixture()
    clear global JOINT_LOW_DEGREE_FIXTURE
end

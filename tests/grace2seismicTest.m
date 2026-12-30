%% GRACE2SEISMICTEST - Checks independent fits, earthquake identities and NetCDF caches.
% Uses synthetic GRACE harmonics and real source-window parsing, cap bases,
% temporal fits and NetCDF I/O. A loader fixture records refresh/save options.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

classdef grace2seismicTest < matlab.unittest.TestCase
    properties (TestParameter)
        quantity = {"GRAV", "POT", "SD"}
        dimOrder = {"timefirst", "timelast"}
        invalidCoefficient = {NaN, Inf}
    end

    properties
        Root
        Scratch
        CacheFolder
        TimeBound
        Time
        Origins = [datetime(2004, 12, 26); datetime(2010, 2, 27)]
        Product = {'CSR', 'RL06', 60}
        Lmax = 4
    end

    methods (TestMethodSetup)
        function setup(testCase)
            testCase.Root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(testCase.Root, IncludingSubfolders = true));
            fixture = testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            testCase.Scratch = fixture.Folder;

            for name = ["IFILES", "GRACEDATA", "ORIGINALGRACEDATA", "GLDASDATA"]
                old = getenv(name);
                testCase.addTeardown(@() setenv(name, old));
            end

            setenv('IFILES', testCase.Scratch);
            isolateWorkerIfiles(testCase, testCase.Scratch);
            testCase.CacheFolder = fullfile(testCase.Scratch, 'Seismic');
            setenv('GRACEDATA', fullfile(testCase.Scratch, 'GRACE'));
            setenv('ORIGINALGRACEDATA', fullfile(testCase.Scratch, 'raw'));
            setenv('GLDASDATA', fullfile(testCase.Scratch, 'noah'));
            mkdir(fullfile(testCase.Scratch, 'DLMB'));
            % Use a different default radius to detect incorrect use of the GRACE reference.
            constants = fullfile(testCase.Scratch, 'EARTHMODELS', 'CONSTANTS');
            mkdir(constants);
            Earth = struct('GM_EGM96', 3.986004415e14, 'a_EGM96', 6371000);
            save(fullfile(constants, 'Earth.mat'), 'Earth');
            mkdir(fullfile(testCase.Scratch, 'LOVENUMS'));
            loadinggravitationalpotential = -0.01 * (0:testCase.Product{3}).';
            save(fullfile(testCase.Scratch, 'LOVENUMS', 'lovenumbers-ISSM.mat'), 'loadinggravitationalpotential');
            raw = fullfile(getenv('ORIGINALGRACEDATA'), 'RL06', 'CSR');
            mkdir(raw);
            starts = datetime(2002, 1, 1) + calmonths((0:143).');
            starts(80) = []; % The missing month must never become an observation.
            testCase.TimeBound = [starts, starts + calmonths(1)];
            testCase.Time = mean(testCase.TimeBound, 2);
            [~, ~, ~, template, ~, ~, ~, ~, ~, mapping] = addmon(testCase.Lmax);
            nModes = (testCase.Lmax + 1) ^ 2;
            elapsedYears = years(testCase.Time - testCase.Time(1));
            values = 1 + elapsedYears * (1:nModes) / 30 + ...
                sin(elapsedYears * (1:nModes) * 3.17) / 40 + ...
                (testCase.Time >= testCase.Origins(1)) * cos(1:nModes) + ...
                (testCase.Time >= testCase.Origins(2)) * sin(1:nModes);
            coefficients = zeros(numel(starts), 2 * size(template, 1));
            coefficients(:, mapping) = 1e-11 * values;
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            ULMO_SEISMIC_FIXTURE = struct('calls', 0, 'time', testCase.Time);
            ULMO_SEISMIC_FIXTURE.plmt = cat(3, ...
                repmat(reshape(template(:, 1:2), 1, [], 2), numel(starts), 1, 1), ...
                reshape(coefficients, numel(starts), [], 2));
            ULMO_SEISMIC_FIXTURE.sigma = ULMO_SEISMIC_FIXTURE.plmt;
            ULMO_SEISMIC_FIXTURE.sigma(:, :, 3:4) = 1e-13;
            testCase.addTeardown(@() clearfixture());
            installSolverFixtures(testCase, fullfile(testCase.Scratch, 'loader'), ...
                "seismic", "ulmo.grace.grace2plmt");

            for iDate = 1:numel(starts)
                path = fullfile(raw, sprintf('GSM-2_%03d_BA01_0600', iDate));
                fid = fopen(path, 'w');
                fprintf(fid, 'EARTH 3.986004415e14 6378136.3\n');

                for iRow = 1:size(template, 1)
                    fprintf(fid, 'GRCOF2 %d %d 0 0 1e-12 1e-12 %s %s 0\n', ...
                        template(iRow, 1:2), ...
                        string(testCase.TimeBound(iDate, 1), 'yyyyMMdd.HHmm'), ...
                        string(testCase.TimeBound(iDate, 2), 'yyyyMMdd.HHmm'));
                end

                fclose(fid);
            end
        end
    end

    methods (Test)
        function excludedDegreesCannotAffectFitOrUncertainty(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            [seis, seisStd, ~, step] = testCase.call('Sumatra', 60, testCase.Origins(1), SaveData = false);
            ULMO_SEISMIC_FIXTURE.plmt(:, 1:3, 3:4) = NaN;
            [modified, modifiedStd, ~, modifiedStep] = testCase.call('Sumatra', 60, testCase.Origins(1), SaveData = false);
            testCase.verifyEqual(modified, seis);
            testCase.verifyEqual(modifiedStd, seisStd);
            testCase.verifyEqual(modifiedStep, step);
            testCase.verifyEqual(seis(:, 1:3, 3:4), zeros(numel(testCase.Time), 3, 2));
            testCase.verifyEqual(seisStd(:, 1:3, 3:4), zeros(numel(testCase.Time), 3, 2));
            testCase.verifyEqual(step(:, 1:3, 3:4), zeros(1, 3, 2));
        end

        function maximumDegreeMustBeAtLeastTwo(testCase)
            for degree = [0, 1]
                testCase.verifyError(@() ulmo.seismic.grace2seismic(testCase.Product, 'Sumatra', 60, ...
                    testCase.Origins(1), degree), 'MATLAB:validators:mustBeGreaterThanOrEqual');
            end

            [seis, seisStd] = ulmo.seismic.grace2seismic(testCase.Product, 'Sumatra', 60, ...
                testCase.Origins(1), 2, SaveData = false, BeQuiet = true);
            testCase.verifySize(seis, [numel(testCase.Time), 6, 4]);
            testCase.verifyEqual(seisStd(:, 1:3, 3:4), zeros(numel(testCase.Time), 3, 2));
        end

        function matchingProductDegreeOmitsCacheSuffix(testCase)
            % Seed a degree-60 cache to test naming/reuse without a large cap solve.
            [~, ~, ~, field] = addmon(60);
            field(:, 3:4) = 0;
            field(end, 3) = 2;
            field(end, 4) = -3;
            folder = testCase.CacheFolder;
            mkdir(folder);
            path = fullfile(folder, 'GRACE2SEISMIC-CSR0660-Sumatra-R60.nc');
            % The first and last modes of degree 60 are C60,60 and S60,60.
            values = zeros(61^2, 1);
            values([60^2 + 1, end]) = [2; -3];
            writeStepFixture(path, testCase.Origins(1), 60, values, zeros(size(values)));
            [seis, seisStd, ~, step] = ulmo.seismic.grace2seismic(testCase.Product, 'Sumatra', 60, ...
                testCase.Origins(1), 60, Quantity = "GRAV", BeQuiet = true);
            % Omitting both origins and degree must reuse the same catalogue cache.
            implicit = ulmo.seismic.grace2seismic(testCase.Product, 'Sumatra', 60, Quantity = "GRAV", BeQuiet = true);
            testCase.verifyEqual(implicit, seis);
            testCase.verifyEqual(squeeze(step), field);
            testCase.verifyEqual(seis(end, :, 3:4), reshape(field(:, 3:4), 1, [], 2));
            testCase.verifyEqual(seisStd(:, :, 3:4), zeros(numel(testCase.Time), size(field, 1), 2));
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 0);
            testCase.verifyNumElements(dir(fullfile(folder, '*.nc')), 1);
        end

        function rejectsBandwidthAboveProductDegree(testCase)
            % Reject the request in grace2seismic before calling the loader.
            L = testCase.Product{3} + 1;
            testCase.verifyError(@() ulmo.seismic.grace2seismic( ...
                testCase.Product, 'Sumatra', 60, testCase.Origins(1), L), ...
                'ULMO:grace2seismic:InvalidBandwidth');
        end

        function sourceDegreeSetsDefaultBandwidth(testCase)
            % JPL RL05 requires source degree 90 even for an analysis at degree 60.
            raw = fullfile(getenv('ORIGINALGRACEDATA'), 'RL05', 'JPL');
            mkdir(raw);
            writelines(["EARTH 3.986004415e14 6378136.3"; ...
                "GRCOF2 0 0 0 0 0 0 20050101.0000 20050201.0000 0"], ...
                fullfile(raw, 'GSM-2_2005001-2005031_TEST_JPLEM_0000_0005'));

            % Only explicit truncation selects the cache with the -L60 suffix.
            folder = testCase.CacheFolder;
            mkdir(folder);
            stem = "GRACE2SEISMIC-JPL0590-Sumatra-R60";
            for degree = [90, 60]
                suffix = "";
                if degree == 60
                    suffix = "-L60";
                end
                values = zeros((degree + 1)^2, 1);
                values(end) = degree;
                writeStepFixture(fullfile(folder, stem + suffix + ".nc"), ...
                    testCase.Origins(1), degree, values, values / 100);
            end

            opts = {'Quantity', 'GRAV', 'BeQuiet', true};
            testCase.verifyError(@() ulmo.seismic.grace2seismic({'JPL', 'RL05', 60}, ...
                'Sumatra', 60, opts{:}), 'MATLAB:validation:UnableToConvert');
            source = {'jpl', 'rl05', 90};
            [full, sigma] = ulmo.seismic.grace2seismic(source, 'Sumatra', 60, opts{:});
            testCase.verifySize(full, [1, addmup(90), 4]);
            testCase.verifyEqual(full(1, end, 4), 90);
            testCase.verifyEqual(sigma(1, end, 4), 0.9, AbsTol=1e-14);
            truncated = ulmo.seismic.grace2seismic(ulmo.grace.GRACESHProduct(source), ...
                'Sumatra', 60, NaT(0, 1), 60, opts{:});
            testCase.verifySize(truncated, [1, addmup(60), 4]);
            testCase.verifyEqual(truncated(1, end, 4), 60);
        end

        function uncachedFitsRemainIndependent(testCase)
            [seis, seisStd, ~, steps] = ulmo.seismic.grace2seismic(testCase.Product, {'Sumatra', 'Chile'}, ...
                60, testCase.Origins, testCase.Lmax, ForceNew = true, SaveData = false, BeQuiet = true);
            [first, firstStd, ~, firstStep] = testCase.call('Sumatra', 60, testCase.Origins(1), ...
                ForceNew = true, SaveData = false);
            [second, secondStd, ~, secondStep] = testCase.call('Chile', 60, testCase.Origins(2), ...
                ForceNew = true, SaveData = false);
            testCase.verifyEqual(seis(:, :, 3:4), first(:, :, 3:4) + second(:, :, 3:4), AbsTol = 1e-13);
            testCase.verifyEqual(seisStd(:, :, 3:4) .^ 2, firstStd(:, :, 3:4) .^ 2 + secondStd(:, :, 3:4) .^ 2, AbsTol = 1e-13);
            testCase.verifyEqual(steps, cat(1, firstStep, secondStep), AbsTol = 1e-13);
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 3);
        end

        function outputUnitsShareOneStokesFit(testCase)
            % A default SD request must save the unconverted steps and errors.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            args = {'Sumatra', 60, testCase.Origins(1)};
            [sd, sdStd, ~, sdStep] = testCase.call(args{:});
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.unit, "GRAV");
            path = testCase.cache('Sumatra-R60-L4');
            testCase.verifyEqual(ncreadatt(path, 'seismic_step_stokes', 'units'), '1');
            [grav, gravStd, ~, gravStep] = testCase.call(args{:}, Quantity = "GRAV");
            [~, ~, ~, ~, ~, ~, ~, ~, ~, mapping] = addmon(testCase.Lmax);
            field = squeeze(gravStep(1, :, 3:4));
            stepStd = squeeze(gravStd(end, :, 3:4));
            testCase.verifyEqual(field(mapping), ncread(path, 'seismic_step_stokes'));
            testCase.verifyEqual(stepStd(mapping), ncread(path, 'seismic_step_stokes_std'));
            [pot, potStd, ~, potStep] = testCase.call(args{:}, Quantity = "POT");
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 1);
            testCase.verifyNumElements(dir(fullfile(fileparts(path), '*.nc')), 1);

            % Compare the fresh and cached outputs with conversion after assembly.
            radius = 6378136.3;
            testCase.verifyEqual(sd, convertgravity(grav, 'GRAV', 'SD', EquatorRadius = radius), RelTol = 1e-13);
            testCase.verifyEqual(sdStd, convertgravity(gravStd, 'GRAV', 'SD', EquatorRadius = radius), RelTol = 1e-13);
            testCase.verifyEqual(sdStep, convertgravity(gravStep, 'GRAV', 'SD', EquatorRadius = radius));
            testCase.verifyEqual(pot(:, :, 3:4), grav(:, :, 3:4) * radius, RelTol = 1e-13);
            testCase.verifyEqual(potStd(:, :, 3:4), gravStd(:, :, 3:4) * radius, RelTol = 1e-13);
            testCase.verifyEqual(potStep(:, :, 3:4), gravStep(:, :, 3:4) * radius);
        end

        function realLoaderConsumesSyntheticSourceFiles(testCase)
            % Remove the substitute namespace so MATLAB resolves the production reader.
            rmpath(fullfile(testCase.Scratch, 'loader'));
            testCase.assertEqual(which('ulmo.grace.grace2plmt'), ...
                fullfile(testCase.Root, 'toolbox', '+ulmo', '+grace', 'grace2plmt.m'));
            mkdir(getenv('GRACEDATA'));
            [seis, seisStd, time] = testCase.call('Sumatra', 60, testCase.Origins(1), ...
                Quantity = 'GRAV', Deg1Correction = false, C2030Correction = "none", ...
                ForceNew = true, SaveData = false);
            testCase.verifyEqual(time, testCase.Time);
            testCase.verifyLessThan(max(abs(seis(:, :, 3:4)), [], 'all'), 1e-14);
            testCase.verifyTrue(all(isfinite(seisStd), 'all'));
            testCase.verifyFalse(isfolder(testCase.CacheFolder));
        end

        function gldasIsSubtractedBeforeFittingAndCachedSeparately(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            % The CSR schedule includes a synthetic epoch in the gap.
            [timeBound, synthetic] = fillgraceepochs(testCase.TimeBound);
            gldas = repmat(ULMO_SEISMIC_FIXTURE.plmt(1, :, :), size(timeBound, 1), 1, 1);
            gldas(synthetic, :, 3:4) = NaN;
            gldas(~synthetic, :, :) = ULMO_SEISMIC_FIXTURE.plmt;
            gldas(:, :, 3:4) = 0.25 * gldas(:, :, 3:4);
            gldas(~synthetic, 1, 3) = 1;
            gldas(:, 2:3, 3:4) = NaN;
            gldasPath = testCase.writeGldasCache(timeBound, gldas);
            [original, originalStd, ~, originalStep] = testCase.call('Sumatra', 60, testCase.Origins(1));
            [corrected, correctedStd, ~, correctedStep] = testCase.call('Sumatra', 60, ...
                testCase.Origins(1), RemoveGLDAS = true);
            testCase.verifyEqual(corrected(:, :, 3:4), 0.75 * original(:, :, 3:4), AbsTol = 1e-12);
            testCase.verifyEqual(correctedStd(:, :, 3:4), 0.75 * originalStd(:, :, 3:4), AbsTol = 1e-12);
            testCase.verifyEqual(correctedStep(:, :, 3:4), 0.75 * originalStep(:, :, 3:4), AbsTol = 1e-12);
            path = fullfile(testCase.CacheFolder, ...
                'GRACE2SEISMIC-CSR0660_NOAH21-Sumatra-R60-L4.nc');
            testCase.assertTrue(isfile(path));
            testCase.verifyEqual(ncreadatt(path, '/', 'love_number_source'), 'ISSM');
            testCase.verifyTrue(contains(ncreadatt(path, '/', 'gldas_product'), 'GLDAS_NOAH10_M.2.1'));
            testCase.verifyTrue(contains(ncreadatt(path, '/', 'gldas_product'), 'CSR RL06 degree-60'));
            % Only the GLDAS cache is available. A seismic refit must reuse it.
            contents = readbytes(gldasPath);
            fresh = testCase.call('Sumatra', 60, testCase.Origins(1), ...
                RemoveGLDAS = true, ForceNew = true);
            testCase.verifyEqual(fresh, corrected);
            testCase.verifyEqual(readbytes(gldasPath), contents);
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 3);
            delete(gldasPath);
            cached = testCase.call('Sumatra', 60, testCase.Origins(1), RemoveGLDAS = true);
            testCase.verifyEqual(cached, corrected);
        end

        function gldasUsesNearestCsrEpochAndKeepsProductDates(testCase)
            % Shift a GFZ window by four days across the month boundary.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            iFeb = find(testCase.TimeBound(:, 1) == datetime(2004, 2, 1));
            raw = fullfile(getenv('ORIGINALGRACEDATA'), 'RL06');
            movefile(fullfile(raw, 'CSR'), fullfile(raw, 'GFZ'));
            testCase.Product{1} = 'GFZ';
            path = fullfile(raw, 'GFZ', sprintf('GSM-2_%03d_BA01_0600', iFeb));
            lines = replace(readlines(path), "20040201.0000 20040301.0000", "20040205.0000 20040305.0000");
            writelines(lines, path);
            ULMO_SEISMIC_FIXTURE.time(iFeb) = testCase.Time(iFeb) + days(4);

            gldas = ULMO_SEISMIC_FIXTURE.plmt;
            gldas(:, :, 3:4) = 0;
            gldas(iFeb:iFeb + 1, 4, 3) = [1; 8] * 1e-10;
            testCase.writeGldasCache(testCase.TimeBound, gldas);
            args = {'Sumatra', 60, testCase.Origins(1), 'SaveData', false, 'Quantity', "GRAV"};
            [actual, seisStd, time] = testCase.call(args{:}, RemoveGLDAS = true);
            testCase.verifyEqual(time, ULMO_SEISMIC_FIXTURE.time);
            % Each observation uses its nearest CSR mean without reaveraging.
            ULMO_SEISMIC_FIXTURE.plmt(iFeb:iFeb + 1, 4, 3) = ...
                ULMO_SEISMIC_FIXTURE.plmt(iFeb:iFeb + 1, 4, 3) - [1; 8] * 1e-10;
            [expected, expectedStd] = testCase.call(args{:});
            testCase.verifyEqual(actual, expected, AbsTol = 1e-23);
            testCase.verifyEqual(seisStd, expectedStd, AbsTol = 1e-23);
        end

        function missingGldasEpochRejectsFit(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.writeGldasCache(testCase.TimeBound(2:end, :), ULMO_SEISMIC_FIXTURE.plmt(2:end, :, :));
            testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Origins(1), RemoveGLDAS = true), ...
                'ULMO:loadCorrectedGraceData:InvalidGldasCoverage');
            testCase.verifyFalse(isfile(fullfile(testCase.CacheFolder, ...
                'GRACE2SEISMIC-CSR0660_NOAH21-Sumatra-R60-L4.nc')));
        end

        function repeatedGldasMidpointRejectsFit(testCase)
            % Two overlapping GRACE windows both contain the January CSR midpoint.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.writeGldasCache(testCase.TimeBound, ULMO_SEISMIC_FIXTURE.plmt);
            path = fullfile(getenv('ORIGINALGRACEDATA'), 'RL06', 'CSR', 'GSM-2_002_BA01_0600');
            lines = replace(readlines(path), "20020201.0000 20020301.0000", "20020105.0000 20020205.0000");
            writelines(lines, path);
            ULMO_SEISMIC_FIXTURE.time(2) = testCase.Time(1) + days(4);
            testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Origins(1), RemoveGLDAS = true), ...
                'ULMO:loadCorrectedGraceData:InvalidGldasCoverage');
        end

        function invalidGraceRejectsFitBeforeGldasRemoval(testCase, invalidCoefficient)
            % Missing GLDAS coverage must not conceal an invalid GRACE C20.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            gldas = ULMO_SEISMIC_FIXTURE.plmt;
            gldas(2, :, 3:4) = NaN;
            testCase.writeGldasCache(testCase.TimeBound, gldas);
            ULMO_SEISMIC_FIXTURE.plmt(2, 4, 3) = invalidCoefficient;
            for removeGLDAS = [false, true]
                testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Origins(1), ...
                    RemoveGLDAS = removeGLDAS), 'ULMO:loadCorrectedGraceData:MissingCoefficients');
            end
        end

        function invalidGldasCoefficientRejectsFit(testCase, invalidCoefficient)
            % A single invalid C20 does not represent an unavailable epoch.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            gldas = ULMO_SEISMIC_FIXTURE.plmt;
            gldas(2, 4, 3) = invalidCoefficient;
            testCase.writeGldasCache(testCase.TimeBound, gldas);
            testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Origins(1), RemoveGLDAS = true), ...
                'ULMO:loadCorrectedGraceData:InvalidGldasCoverage');
        end

        function missingGldasFieldsExcludeObservationsOnlyFromFit(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            origin = testCase.Origins(1);
            timescale = years(1.5);
            keep = true(size(testCase.Time));
            keep([60, end - 1, end]) = false;
            gldas = ULMO_SEISMIC_FIXTURE.plmt;
            gldas(:, :, 3:4) = 0.25 * gldas(:, :, 3:4);
            gldas(~keep, 4:end, 3:4) = NaN;
            gldas(end, 1:3, 3:4) = NaN;
            testCase.writeGldasCache(testCase.TimeBound, gldas);
            fit = @() testCase.call('Sumatra', 60, origin, RemoveGLDAS = true, ...
                RelaxationTimescales = timescale, Quantity = "GRAV");
            [seis, seisStd, time, steps, relaxs] = testCase.verifyWarning(fit, 'ULMO:grace2seismic:MissingGldas');
            testCase.verifyEqual(time, testCase.Time);
            testCase.verifyWarningFree(fit); % Reusing cached amplitudes does not repeat the warning.

            % Fit only the observations with GLDAS, then reconstruct every GRACE window.
            G = ulmo.slepian.glmalpha(60, [2, testCase.Lmax], CapCentre = [95.982, 3.295], ...
                Truncation = "Shannon+ties", SaveData = false, BeQuiet = true);
            gsm = 0.75 * ulmo.sh.shlmcs2shmode(ULMO_SEISMIC_FIXTURE.plmt(keep, :, :));
            [step, stepStd, relax, relaxStd, stepRelaxCov] = ulmo.seismic.slept2seismic( ...
                gsm.' * G, testCase.Time(keep), origin, [], TimeBounds = testCase.TimeBound(keep, :), ...
                RelaxationTimescales = timescale);
            testCase.verifyEqual(ulmo.sh.shlmcs2shmode(steps), G * step.', AbsTol = 1e-23);
            testCase.verifyEqual(ulmo.sh.shlmcs2shmode(relaxs), G * relax.', AbsTol = 1e-23);
            [stepFun, relaxFun] = ulmo.seismic.evaluateFitFunctions(testCase.Time, StepTimes = origin, ...
                RelaxationTimes = origin, RelaxationTimescales = timescale, TimeBounds = testCase.TimeBound);
            expected = (stepFun * step + relaxFun * relax) * G.';
            variance = stepFun .^ 2 * stepStd .^ 2 + relaxFun .^ 2 * relaxStd .^ 2 ...
                + 2 * (stepFun .* relaxFun) * stepRelaxCov;
            testCase.verifyEqual(ulmo.sh.shlmcs2shmode(seis), expected.', AbsTol = 1e-23);
            testCase.verifyEqual(ulmo.sh.shlmcs2shmode(seisStd), sqrt((G .^ 2) * variance.'), AbsTol = 1e-24);
        end

        function missingGldasWarningCountsOnlyEpochsInFitRange(testCase)
            % Missing observations outside the inclusive interval must be silent.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            gldas = ULMO_SEISMIC_FIXTURE.plmt;
            gldas(:, :, 3:4) = 0;
            gldas([1, 9, 118, end], :, 3:4) = NaN;
            testCase.writeGldasCache(testCase.TimeBound, gldas);
            args = {["Sumatra", "Chile"], 60, testCase.Origins, 'RemoveGLDAS', true, ...
                'TimeRange', testCase.Time(end - 1:end).'};

            % Both earthquakes share one warning. TimeRange only limits reconstruction.
            [seis, seisStd, time] = testCase.verifyGldasWarning(4, args{:});
            testCase.verifyEqual(time, testCase.Time(end - 1:end));
            testCase.verifyTrue(all(isfinite(seis), 'all'));
            testCase.verifyTrue(all(isfinite(seisStd), 'all'));

            path = fullfile(testCase.CacheFolder, 'GRACE2SEISMIC-CSR0660_NOAH21-Sumatra-R60-L4.nc');
            verifyFitDates(testCase, path, testCase.Time(2), testCase.Time(end - 1));

            % The two requested midpoints are missing. Both fits start and end
            % at the adjacent available observations, independently of TimeRange.
            fitRange = [datetime(2002, 9, 16), datetime(2011, 11, 16)];
            testCase.verifyGldasWarning(2, args{:}, FitRange = fitRange);
            for name = ["Sumatra", "Chile"]
                path = fullfile(testCase.CacheFolder, ...
                    "GRACE2SEISMIC-CSR0660_NOAH21-" + name + "-R60-L4-F20020916_20111116.nc");
                verifyFitDates(testCase, path, testCase.Time(10), testCase.Time(117));
            end
            testCase.verifyGldasWarning(0, args{:}, FitRange = fitRange);
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 2);
            testCase.verifyGldasWarning(0, args{:}, FitRange = fitRange + days([1, -1]));
        end

        function insufficientGldasCoverageRejectsFit(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            gldas = ULMO_SEISMIC_FIXTURE.plmt;
            gldas(6:end, :, 3:4) = NaN;
            testCase.writeGldasCache(testCase.TimeBound, gldas);
            testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Origins(1), ...
                RemoveGLDAS = true, SaveData = false), 'ULMO:fittimeseries:InsufficientData');
        end

        function mixedEarthquakesAreIndependentAndAdditive(testCase)
            [seis, seisStd, time, steps] = ulmo.seismic.grace2seismic(testCase.Product, ...
                {'Sumatra', [-72.733, -35.909]}, [60, 70], testCase.Origins, testCase.Lmax, BeQuiet = true);
            [first, firstStd, ~, firstStep] = testCase.call('Sumatra', 60, testCase.Origins(1));
            [second, secondStd, ~, secondStep] = testCase.call('Chile', 70, testCase.Origins(2));
            testCase.verifyEqual(seis(:, :, 3:4), first(:, :, 3:4) + second(:, :, 3:4), AbsTol = 1e-13);
            testCase.verifyEqual(seisStd(:, :, 3:4) .^ 2, ...
                firstStd(:, :, 3:4) .^ 2 + secondStd(:, :, 3:4) .^ 2, AbsTol = 1e-13);
            testCase.verifyEqual(steps, cat(1, firstStep, secondStep));
            testCase.verifyEqual(time, testCase.Time);
            [reversed, ~, ~, reversedSteps] = ulmo.seismic.grace2seismic(testCase.Product, ...
                {'Chile', 'Sumatra'}, [70, 60], flip(testCase.Origins), testCase.Lmax, BeQuiet = true);
            testCase.verifyEqual(reversed, seis, AbsTol = 1e-13);
            testCase.verifyEqual(reversedSteps, flip(steps, 1));
        end

        function publicInputsMatchBothCaps(testCase)
            % Recover a step alone for Sumatra and a step and relaxation for Chile.
            testCase.useTwoEarthquakeCatalogue();
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            eqs = ["Sumatra", "Chile"];
            radii = [50, 70]; % The Sumatra cap has tied modes at the Shannon cutoff.
            fitRange = [datetime(2003, 1, 1), datetime(2012, 12, 31)];
            [coords, ~, origins, timescales] = ulmo.seismic.processing.resolveEarthquakeSpecs(eqs);
            testCase.assertEqual(timescales, years([NaN; 1.5]));
            [timeBound, ~, earthRadius] = ulmo.grace.graceepochs(testCase.Product, FillGaps = false);
            time = mean(timeBound, 2);
            [gsm, isAvailable] = ulmo.seismic.processing.loadCorrectedGraceData( ...
                testCase.Product, testCase.Lmax, time, timeBound, earthRadius, SaveData = false);
            testCase.verifyTrue(all(isAvailable));

            % Fit each cap independently before production can cache either basis.
            expectedSteps = zeros(size(gsm, 1), numel(eqs));
            expectedRelaxs = zeros(size(expectedSteps));
            for iEq = 1:numel(eqs)
                G = ulmo.slepian.glmalpha(radii(iEq), [2, testCase.Lmax], ...
                    CapCentre = coords(iEq, :), Truncation = "Shannon+ties", ...
                    SaveData = false, BeQuiet = true);
                timescale = timescales(iEq);
                if ismissing(timescale), timescale = []; end
                [step, ~, relax] = ulmo.seismic.slept2seismic(gsm.' * G, time, origins(iEq), [], ...
                    TimeBounds = timeBound, FitRange = fitRange, RelaxationTimescales = timescale);
                expectedSteps(:, iEq) = G * step.';
                expectedRelaxs(:, iEq) = G * relax.';
            end

            % Cache Sumatra alone, then request both caps outside the fitting interval.
            outputTime = time(end-2:end-1);
            args = {'FitRange', fitRange, 'Quantity', "GRAV", 'TimeRange', outputTime.'};
            testCase.call(eqs(1), radii(1), NaT, args{:});
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 2);
            firstCache = testCase.cache('Sumatra-R50-L4-F20030101_20121231');
            firstFit = readbytes(firstCache);
            [~, ~, returnedTime, steps, relaxs] = testCase.call(eqs, radii, NaT(0, 1), args{:});
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 3);
            testCase.verifyEqual(readbytes(firstCache), firstFit);
            testCase.verifyEqual(returnedTime, outputTime);
            testCase.verifyEqual(ulmo.sh.shlmcs2shmode(steps), expectedSteps, AbsTol = 1e-23);
            testCase.verifyEqual(ulmo.sh.shlmcs2shmode(relaxs), expectedRelaxs, AbsTol = 1e-23);

            % With both fits cached, reconstruction must not reload the observations.
            [~, ~, cachedTime, cachedSteps, cachedRelaxs] = testCase.call(eqs, radii, NaT(0, 1), args{:});
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 3);
            testCase.verifyEqual(cachedTime, outputTime);
            testCase.verifyEqual(cachedSteps, steps);
            testCase.verifyEqual(cachedRelaxs, relaxs);
        end

        function onlyShannonWithTiesUsesFitCache(testCase)
            % The fourth and fifth modes of this cap have equal concentration.
            args = {'Sumatra', 50, testCase.Origins(1), 'Quantity', "GRAV"};
            [~, V, N] = ulmo.slepian.glmalpha(50, [2, 4], SaveData = false, BeQuiet = true);
            testCase.assertEqual(round(N), 4);
            testCase.assertEqual(V(4), V(5));
            testCase.assertGreaterThan(V(5), V(6));

            tied = testCase.call(args{:});
            path = testCase.cache('Sumatra-R50-L4');
            contents = readbytes(path);
            testCase.verifyEqual(ncread(path, 'max_slep_mode'), int32(5));
            testCase.verifyEqual(ncread(path, 'shannon_number'), N);

            % Either flag alone would permit reading or overwriting the default fit.
            for flags = {{'ForceNew', true}, {'SaveData', false}}
                testCase.verifyError(@() testCase.call(args{:}, flags{1}{:}, Truncation = "Shannon"), ...
                    'ULMO:grace2seismic:NondefaultCache');
            end
            uncached = {'ForceNew', true, 'SaveData', false};
            original = testCase.call(args{:}, uncached{:}, Truncation = "sHaNnOn");
            testCase.verifyEqual(original, testCase.call(args{:}, uncached{:}, Truncation = 4));
            testCase.verifyNotEqual(tied, original);
            testCase.verifyEqual(testCase.call(args{:}, Truncation = "Shannon+ties"), tied);
            testCase.verifyEqual(readbytes(path), contents);
            testCase.verifyNumElements(dir(fullfile(testCase.CacheFolder, '*.nc')), 1);
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 3);
        end

        function defaultFitMatchesDirectBasisCalculation(testCase)
            [~, ~, ~, step] = testCase.call('Sumatra', 60, testCase.Origins(1), Quantity = "GRAV");
            [G, ~, N] = ulmo.slepian.glmalpha(60, [2, testCase.Lmax], CapCentre = [95.982, 3.295], ...
                Truncation = "Shannon+ties", SaveData = false, BeQuiet = true);
            [~, ~, ~, ~, ~, ~, ~, ~, ~, mapping] = addmon(testCase.Lmax);
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            values = reshape(ULMO_SEISMIC_FIXTURE.plmt(:, :, 3:4), numel(testCase.Time), []);
            [stepSlep, stepStdSlep] = ulmo.seismic.slept2seismic(values(:, mapping) * G, ...
                testCase.Time, testCase.Origins(1), [], TimeBounds = testCase.TimeBound);
            actual = reshape(step(1, :, 3:4), [], 2);
            testCase.verifyEqual(actual(mapping), G * stepSlep.', AbsTol = 1e-23);
            path = testCase.cache('Sumatra-R60-L4');
            testCase.verifyEqual(ncread(path, 'seismic_step_stokes'), actual(mapping));
            testCase.verifyEqual(ncread(path, 'seismic_step_stokes_std'), sqrt((G .^ 2) * stepStdSlep.' .^ 2), AbsTol = 1e-23);
            testCase.verifyEqual(ncread(path, 'max_slep_mode'), int32(size(G, 2)));
            testCase.verifyEqual(ncread(path, 'shannon_number'), N);
            testCase.verifyEmpty(ncinfo(path, 'max_slep_mode').Dimensions);
            testCase.verifyEmpty(ncinfo(path, 'shannon_number').Dimensions);
            testCase.verifyEqual(ncreadatt(path, 'max_slep_mode', 'long_name'), 'maximum retained Slepian mode index');
            testCase.verifyEqual(ncreadatt(path, 'shannon_number', 'long_name'), 'Shannon number');
            testCase.verifyEqual(ncread(path, 'max_sh_degree'), int32(testCase.Lmax));
            verifyOriginTime(testCase, path, testCase.Origins(1));
            testCase.verifyTrue(ulmo.nc.hasVariables(path, ["sh_mode", "sh_degree", "sh_order"]));
            testCase.verifyNotEmpty(ncreadatt(path, '/', 'date_created'));
            testCase.verifyEqual(ncreadatt(path, '/', 'love_number_source'), 'ISSM');
            testCase.verifyFalse(ulmo.nc.hasVariables(path, "time_bounds"));
            testCase.verifyEqual(ncreadatt(path, 'seismic_step_stokes', 'ancillary_variables'), 'seismic_step_stokes_std');
            for name = ["seismic_relaxation_stokes", "seismic_relaxation_stokes_std", ...
                    "seismic_step_relaxation_covariance", "relaxation_timescale"]
                testCase.verifyFalse(ulmo.nc.hasVariables(path, name));
            end
            for name = ["seismic_step_stokes", "seismic_step_stokes_std"]
                info = ncinfo(path, name);
                testCase.verifyEqual({info.Dimensions.Name}, {'sh_mode', 'origin_time'});
                testCase.verifyEqual(info.Size, [(testCase.Lmax + 1)^2, 1]);
                testCase.verifyEqual(ncreadatt(path, name, 'coordinates'), 'sh_degree sh_order');
                testCase.verifyEqual(ncreadatt(path, name, 'units'), '1');
                testCase.verifyFalse(ismember('cell_methods', {info.Attributes.Name}));
            end
        end

        function relaxationMatchesDirectModeCalculation(testCase, quantity, dimOrder)
            % Combine amplitudes and their covariance in each Slepian mode
            % before projecting to harmonic coefficients.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            origin = testCase.Origins(1);
            timescale = years(1.5);
            [seis, seisStd, time, steps, relaxs] = testCase.call('Sumatra', 60, origin, ...
                Quantity = quantity, DimensionOrder = dimOrder, RelaxationTimescales = timescale);
            testCase.verifyEqual(time, testCase.Time);
            G = ulmo.slepian.glmalpha(60, [2, testCase.Lmax], CapCentre = [95.982, 3.295], ...
                Truncation = "Shannon+ties", SaveData = false, BeQuiet = true);
            [~, ~, ~, ~, ~, ~, ~, ~, ~, mapping] = addmon(testCase.Lmax);
            values = reshape(ULMO_SEISMIC_FIXTURE.plmt(:, :, 3:4), numel(time), []);
            [stepSlep, stepStdSlep, relaxSlep, relaxStdSlep, stepRelaxCovSlep] = ulmo.seismic.slept2seismic( ...
                values(:, mapping) * G, time, origin, [], ...
                RelaxationTimescales = timescale, TimeBounds = testCase.TimeBound);

            % Integrate the exponential directly over the part after the earthquake origin time.
            width = days(diff(testCase.TimeBound, 1, 2));
            startLag = max(0, days(testCase.TimeBound(:, 1) - origin));
            endLag = max(0, days(testCase.TimeBound(:, 2) - origin));
            stepFun = (endLag - startLag) ./ width;
            timescaleDays = days(timescale);
            relaxFun = stepFun + timescaleDays * ...
                (exp(-endLag / timescaleDays) - exp(-startLag / timescaleDays)) ./ width;
            expected = (stepFun * stepSlep + relaxFun * relaxSlep) * G.';
            variance = stepFun .^ 2 * stepStdSlep .^ 2 + relaxFun .^ 2 * relaxStdSlep .^ 2 ...
                + 2 * (stepFun .* relaxFun) * stepRelaxCovSlep;
            expectedStd = sqrt(variance * (G .^ 2).');
            testCase.verifyTrue(any(stepRelaxCovSlep < 0));
            testCase.verifyEqual(stepFun(stepFun > 0 & stepFun < 1), 6 / 31);
            toStokes = @(field) outputStokes(field, quantity, dimOrder);
            testCase.verifyEqual(toStokes(steps), G * stepSlep.', AbsTol = 1e-23);
            testCase.verifyEqual(toStokes(relaxs), G * relaxSlep.', AbsTol = 1e-23);
            testCase.verifyEqual(toStokes(seis), expected.', AbsTol = 1e-23);
            testCase.verifyEqual(toStokes(seisStd), expectedStd.', AbsTol = 1e-24);

            % The cache stores the signed covariance in the same harmonic basis.
            path = testCase.cache('Sumatra_T1p5-R60-L4');
            testCase.assertTrue(isfile(path));
            testCase.verifyEqual(ncread(path, 'seismic_step_stokes'), G * stepSlep.', AbsTol = 1e-23);
            testCase.verifyEqual(ncread(path, 'seismic_relaxation_stokes'), G * relaxSlep.', AbsTol = 1e-23);
            testCase.verifyEqual(ncread(path, 'seismic_step_stokes_std'), ...
                sqrt((G .^ 2) * (stepStdSlep.' .^ 2)), AbsTol = 1e-23);
            testCase.verifyEqual(ncread(path, 'seismic_relaxation_stokes_std'), ...
                sqrt((G .^ 2) * (relaxStdSlep.' .^ 2)), AbsTol = 1e-23);
            testCase.verifyEqual(ncread(path, 'seismic_step_relaxation_covariance'), ...
                (G .^ 2) * stepRelaxCovSlep.', AbsTol = 1e-35);
            verifyOriginTime(testCase, path, origin);
            testCase.verifyEqual(ncread(path, 'relaxation_timescale'), seconds(timescale));
            testCase.verifyEmpty(ncinfo(path, 'relaxation_timescale').Dimensions);
            testCase.verifyEqual(ncreadatt(path, 'relaxation_timescale', 'units'), 's');
            testCase.verifyEqual(ncreadatt(path, 'seismic_relaxation_stokes', 'ancillary_variables'), ...
                'seismic_relaxation_stokes_std');
            testCase.verifyNotEmpty(ncreadatt(path, '/', 'date_created'));
            for name = ["seismic_relaxation_stokes", "seismic_relaxation_stokes_std", ...
                    "seismic_step_relaxation_covariance"]
                info = ncinfo(path, name);
                testCase.verifyEqual({info.Dimensions.Name}, {'sh_mode', 'origin_time'});
                testCase.verifyEqual(info.Size, [(testCase.Lmax + 1)^2, 1]);
                testCase.verifyEqual(ncreadatt(path, name, 'coordinates'), 'sh_degree sh_order');
                testCase.verifyEqual(ncreadatt(path, name, 'units'), '1');
            end

            % Reconstruct the partial epoch and its uncertainty from the cache.
            [cached, cachedStd, cachedTime, cachedSteps, cachedRelax] = testCase.call( ...
                'Indian Ocean', 60, NaT, Quantity = quantity, DimensionOrder = dimOrder, ...
                RelaxationTimescales = timescale, SaveData = false);
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 1);
            testCase.verifyEqual(cachedTime, time);
            testCase.verifyEqual(cached, seis);
            testCase.verifyEqual(cachedStd, seisStd);
            testCase.verifyEqual(cachedSteps, steps);
            testCase.verifyEqual(cachedRelax, relaxs);
        end

        function catalogueAndExplicitTimescalesShareCache(testCase)
            testCase.useTwoEarthquakeCatalogue();
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            [seis, seisStd, time, steps, relaxs] = testCase.call(["Sumatra", "Maule"], [60, 70], NaT(0, 1));
            testCase.verifyTrue(isfile(testCase.cache('Sumatra-R60-L4')));
            testCase.verifyTrue(isfile(testCase.cache('Chile_T1p5-R70-L4')));
            testCase.verifyTrue(any(relaxs(2, :, 3:4) ~= 0, 'all'));

            [cached, cachedStd, cachedTime, cachedSteps, cachedRelax] = testCase.call( ...
                ["Sumatra", "Chile"], [60, 70], testCase.Origins, RelaxationTimescales = years([NaN, 1.5]));
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 1);
            testCase.verifyEqual(cached, seis);
            testCase.verifyEqual(cachedStd, seisStd);
            testCase.verifyEqual(cachedTime, time);
            testCase.verifyEqual(cachedSteps, steps);
            testCase.verifyEqual(cachedRelax, relaxs);

            % Disabling the catalogue relaxation selects a separate step fit.
            [~, ~, ~, ~, disabled] = testCase.call('Chile', 70, NaT, RelaxationTimescales = []);
            testCase.verifyEqual(disabled(:, :, 3:4), zeros(1, 15, 2));
            testCase.verifyTrue(isfile(testCase.cache('Chile-R70-L4')));
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 2);
        end

        function mixedRelaxationUsesTheMatchingStep(testCase)
            % Only the second cap has a relaxation. Select its partial epoch
            % and the following month after fitting the entire record.
            timescale = years(2);
            range = testCase.Time(testCase.Time >= datetime(2010, 2, 1) & ...
                testCase.Time < datetime(2010, 4, 1));
            args = {'TimeRange', range.'};
            [seis, seisStd, time, steps, relaxs] = testCase.call( ...
                ["Sumatra", "Chile"], [60, 70], NaT(0, 1), args{:}, ...
                RelaxationTimescales = [years(NaN), timescale], DimensionOrder = "timelast");
            [first, firstStd, ~, firstStep, firstRelax] = testCase.call( ...
                'Sumatra', 60, NaT, args{:}, RelaxationTimescales = []);
            [second, secondStd, ~, secondStep, secondRelax] = testCase.call( ...
                'Chile', 70, NaT, args{:}, RelaxationTimescales = timescale);
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 1);
            testCase.verifyTrue(isfile(testCase.cache('Sumatra-R60-L4')));
            testCase.verifyTrue(isfile(testCase.cache('Chile_T2-R70-L4')));
            testCase.verifyEqual(time, range);
            testCase.verifyEqual(firstRelax(:, :, 3:4), zeros(1, 15, 2));
            testCase.verifyTrue(any(secondRelax(:, :, 3:4) ~= 0, 'all'));
            testCase.verifyEqual(steps, permute([firstStep; secondStep], [2, 3, 1]), AbsTol = 1e-13);
            testCase.verifyEqual(relaxs, permute([firstRelax; secondRelax], [2, 3, 1]), AbsTol = 1e-13);
            testCase.verifyEqual(seis(:, 3:4, :), ...
                permute(first(:, :, 3:4) + second(:, :, 3:4), [2, 3, 1]), AbsTol = 1e-13);
            testCase.verifyEqual(seisStd(:, 3:4, :), ...
                permute(hypot(firstStd(:, :, 3:4), secondStd(:, :, 3:4)), [2, 3, 1]), AbsTol = 1e-13);
        end

        function invalidTimescalesFailBeforeLoadingObservations(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyError(@() testCase.call(["Sumatra", "Chile"], 60, NaT(0, 1), ...
                RelaxationTimescales = years(NaN)), 'ULMO:grace2seismic:EventCount');
            testCase.verifyError(@() testCase.call("Chile", 60, NaT, RelaxationTimescales = years(0)), ...
                'ULMO:grace2seismic:InvalidRelaxationTimescales');
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 0);
            testCase.verifyFalse(isfolder(testCase.CacheFolder));
        end

        function requestedFitDatesIdentifyCaches(testCase)
            % Only the requested dates enter the filename. The attributes
            % record the actual GRACE midpoints used in the regression.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            args = {'Sumatra', 60, testCase.Origins(1)};
            fitRange = [datetime(2003, 1, 1), datetime(2012, 12, 31)];
            [seis, seisStd] = testCase.call(args{:}, FitRange = fitRange);
            path = testCase.cache('Sumatra-R60-L4-F20030101_20121231');
            verifyFitDates(testCase, path, testCase.Time(13), testCase.Time(end - 12));
            created = ulmo.nc.readCreationTime(path);
            contents = readbytes(path);

            % Moving the start by a day selects the same observations.
            same = testCase.call(args{:}, FitRange = fitRange + days([1, 0]));
            testCase.verifyEqual(same, seis);
            testCase.verifyTrue(isfile(testCase.cache('Sumatra-R60-L4-F20030102_20121231')));
            shorter = testCase.call(args{:}, FitRange = [fitRange(1), datetime(2009, 12, 31)]);
            testCase.verifyNotEqual(shorter, seis);
            testCase.verifyTrue(isfile(testCase.cache('Sumatra-R60-L4-F20030101_20091231')));
            testCase.call(args{:});
            testCase.verifyTrue(isfile(testCase.cache('Sumatra-R60-L4')));

            % Reconstruct outside the fitting interval without repeating the fit.
            [part, partStd, time] = testCase.call(args{:}, FitRange = fitRange, ...
                TimeRange = testCase.Time([end - 2, end]).', SaveData = false);
            testCase.verifyEqual(part, seis(end - 2:end, :, :));
            testCase.verifyEqual(partStd, seisStd(end - 2:end, :, :));
            testCase.verifyEqual(time, testCase.Time(end - 2:end));
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 4);
            testCase.verifyEqual(ulmo.nc.readCreationTime(path), created);
            testCase.verifyEqual(readbytes(path), contents);
        end

        function outputSelectionAndLayoutsReuseStaticCache(testCase)
            [all, allStd, ~, allSteps] = testCase.call('Sumatra', 60, testCase.Origins(1));
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            calls = ULMO_SEISMIC_FIXTURE.calls;
            selected = [20, 30];
            [part, partStd, time, steps] = testCase.call('Sumatra', 60, testCase.Origins(1), ...
                Truncation = "sHaNnOn+TiEs", TimeRange = testCase.Time(selected).', DimensionOrder = 'timelast');
            testCase.verifyEqual(part, permute(all(20:30, :, :), [2, 3, 1]));
            testCase.verifyEqual(partStd, permute(allStd(20:30, :, :), [2, 3, 1]));
            testCase.verifyEqual(steps, permute(allSteps, [2, 3, 1]));
            testCase.verifyEqual(time, testCase.Time(20:30));
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, calls);
            [empty, emptyStd, time] = testCase.call('Sumatra', 60, testCase.Origins(1), ...
                TimeRange = [datetime(1990, 1, 1), datetime(1991, 1, 1)]);
            testCase.verifySize(empty, [0, 15, 4]);
            testCase.verifySize(emptyStd, [0, 15, 4]);
            testCase.verifyEmpty(time);
        end

        function namesAliasesAndCoordinatesShareCache(testCase)
            expected = testCase.call('Sumatra', 60, testCase.Origins(1));
            actual = testCase.call([95.982, 3.295], 60, testCase.Origins(1));
            alias = testCase.call('Indian Ocean', 60, NaT(0, 1));
            testCase.verifyEqual(actual, expected);
            testCase.verifyEqual(alias, expected);
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 1);
            testCase.verifyNumElements(dir(fullfile(testCase.CacheFolder, '*.nc')), 1);
        end

        function emptyOriginsUseCatalogueForAliasesAndCoordinates(testCase)
            % Catalogue lookup must give the same fits and step functions as explicit origins.
            eqs = {'Indian Ocean', [-72.733, -35.909]};
            [actual, seisStd, ~, steps] = testCase.call(eqs, 60, NaT(0, 1), SaveData = false);
            [expected, expectedStd, ~, expectedSteps] = testCase.call( ...
                ["Sumatra", "Chile"], 60, testCase.Origins, SaveData = false);
            testCase.verifyEqual(actual, expected, AbsTol = 1e-13);
            testCase.verifyEqual(seisStd, expectedStd, AbsTol = 1e-13);
            testCase.verifyEqual(steps, expectedSteps, AbsTol = 1e-13);
        end

        function missingOriginsPreserveExplicitOverrides(testCase)
            % Resolve only the NaT entry and retain the explicit override.
            eqs = ["Sumatra", "Chile"];
            origins = [NaT, datetime(2010, 2, 28, 8, 0, 0)];
            actual = testCase.call(eqs, 60, origins);
            expected = testCase.call(eqs, 60, [testCase.Origins(1); datetime(2010, 2, 28)]);
            testCase.verifyEqual(actual, expected);
            testCase.verifyTrue(isfile(testCase.cache('Sumatra-R60-L4')));
            testCase.verifyTrue(isfile(testCase.cache('Chile20100228-R60-L4')));
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 1);
        end

        function unmatchedEpicentresRequireExplicitOrigins(testCase)
            % Fail before loading GRACE when a catalogue date is unavailable.
            xy = [121.48, -30.72];
            testCase.verifyError(@() testCase.call(xy, 60, NaT(0, 1)), ...
                'ULMO:resolveEarthquakeSpecs:MissingOriginTime');
            testCase.verifyError(@() testCase.call({'Sumatra', xy}, 60, [testCase.Origins(1), NaT]), ...
                'ULMO:resolveEarthquakeSpecs:MissingOriginTime');
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 0);
        end

        function namedOverrideAndCoordinateFilenames(testCase)
            testCase.call([121.48, -30.72], 20, datetime(2009, 10, 27, 12, 0, 0));
            path = testCase.cache('X121p48Yn30p72O20091028-R20-L4');
            testCase.assertTrue(isfile(path));

            % Earlier filenames must neither supply a fit nor be overwritten.
            legacy = fullfile(fileparts(path), ["grace2seismic-CSR0660-Sumatra_20-L4.nc", ...
                "grace2seismic-CSR0660-Sumatra-20-L4.nc"]);
            contents = readbytes(path);
            for oldPath = legacy
                copyfile(path, oldPath);
            end
            testCase.call('Sumatra', 20, datetime(2004, 12, 26, 11, 59, 59));
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 2);
            for oldPath = legacy
                testCase.verifyEqual(readbytes(oldPath), contents);
            end
            testCase.verifyTrue(isfile(testCase.cache('Sumatra-R20-L4')));
            testCase.call('Sumatra', 20, datetime(2004, 12, 26, 12, 0, 0));
            testCase.verifyTrue(isfile(testCase.cache('Sumatra20041227-R20-L4')));
        end

        function combinesCachedCosineAndSineStepsForOneEpoch(testCase)
            % Rows 5 and 9 are C22 and S22. Each column is one earthquake.
            mkdir(testCase.CacheFolder);
            paths = [testCase.cache('Sumatra-R60-L4'), testCase.cache('Chile-R60-L4')];
            expectedSteps = [3, -7; -2, 5];
            expectedStepStds = [1, 4; 3, 2];
            for iEq = 1:2
                path = paths(iEq);
                values = zeros((testCase.Lmax + 1)^2, 1);
                stds = zeros(size(values));
                values([5, 9]) = expectedSteps(:, iEq);
                stds([5, 9]) = expectedStepStds(:, iEq);
                writeStepFixture(path, testCase.Origins(iEq), testCase.Lmax, values, stds);
            end

            % The February 2010 solution contains the last two days after the Chile earthquake.
            midpoint = datetime(2010, 2, 15);
            [seis, seisStd, time, steps] = testCase.call({'Sumatra', 'Chile'}, 60, testCase.Origins, ...
                Quantity = "GRAV", TimeRange = [midpoint, midpoint], SaveData = false);
            testCase.verifyEqual(time, midpoint);
            testCase.verifyEqual(squeeze(steps(:, 6, 3:4)), expectedSteps.');
            testCase.verifyEqual(squeeze(seis(1, 6, 3:4)), ...
                expectedSteps(:, 1) + (2/28) * expectedSteps(:, 2), AbsTol = 1e-14);
            testCase.verifyEqual(squeeze(seisStd(1, 6, 3:4)), ...
                hypot(expectedStepStds(:, 1), (2/28) * expectedStepStds(:, 2)), AbsTol = 1e-14);
        end

        function stepFunctionIncludesExactBoundaries(testCase)
            origin = datetime(2004, 12, 26);
            [seis, seisStd, ~, step] = testCase.call('Sumatra', 60, origin);
            index = find(testCase.TimeBound(:, 1) == datetime(2004, 12, 1));
            stepFun = 6/31;
            testCase.verifyEqual(seis(index, :, 3:4), stepFun * step(:, :, 3:4), AbsTol = 1e-13);
            testCase.verifyEqual(seis(index - 1, :, 3:4), zeros(1, 15, 2));
            testCase.verifyEqual(seis(index + 1, :, 3:4), step(:, :, 3:4));
            testCase.verifyEqual(seisStd(index, :, 3:4), stepFun * seisStd(index + 1, :, 3:4), AbsTol = 1e-13);
            [boundary, ~, ~, stepAmp] = testCase.call([121, 20], 60, datetime(2005, 1, 1));
            testCase.verifyEqual(boundary(index, :, 3:4), zeros(1, 15, 2));
            testCase.verifyEqual(boundary(index + 1, :, 3:4), stepAmp(:, :, 3:4));
        end

        function incompleteCacheRegeneratesInPlace(testCase)
            mkdir(testCase.CacheFolder);
            args = {'Sumatra', 60, testCase.Origins(1), ...
                'FitRange', [datetime(2003, 1, 1), datetime(2012, 12, 31)]};
            path = testCase.cache('Sumatra-R60-L4-F20030101_20121231');
            writeStepFixture(path, testCase.Origins(1), testCase.Lmax, zeros((testCase.Lmax + 1)^2, 1));
            contents = readbytes(path);
            expected = testCase.call(args{:}, SaveData = false);
            testCase.verifyEqual(readbytes(path), contents);
            actual = testCase.call(args{:});
            testCase.verifyEqual(actual, expected, AbsTol = 1e-13);
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 2);
            testCase.verifyTrue(ulmo.nc.hasVariables(path, ["seismic_step_stokes", "seismic_step_stokes_std"]));
            testCase.verifyGreaterThan(norm(ncread(path, 'seismic_step_stokes')), 0);
            testCase.verifyNumElements(dir(fullfile(testCase.CacheFolder, '*.nc')), 1);
        end

        function incompleteRelaxationCacheRequiresEveryField(testCase)
            % Remove one variable at a time without changing the other fields.
            args = {'Sumatra', 60, NaT, 'RelaxationTimescales', years(2)};
            expected = testCase.call(args{:});
            path = testCase.cache('Sumatra_T2-R60-L4');
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            for name = ["seismic_step_stokes", "seismic_step_stokes_std", ...
                    "seismic_relaxation_stokes", "seismic_relaxation_stokes_std", ...
                    "seismic_step_relaxation_covariance", "relaxation_timescale"]
                hideVariable(path, name);
                contents = readbytes(path);
                calls = ULMO_SEISMIC_FIXTURE.calls;
                actual = testCase.call(args{:}, SaveData = false);
                testCase.verifyEqual(actual, expected, AbsTol = 1e-13);
                testCase.verifyEqual(readbytes(path), contents);
                actual = testCase.call(args{:});
                testCase.verifyEqual(actual, expected, AbsTol = 1e-13);
                testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, calls + 2);
                testCase.verifyTrue(ulmo.nc.hasVariables(path, name));
            end
            testCase.verifyNumElements(dir(fullfile(fileparts(path), '*.nc')), 1);
        end

        function changingTimescaleOnlyRefitsOneEarthquake(testCase)
            % Change the input signal so an unnecessary refit is observable.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            args = {["Sumatra", "Chile"], 60, NaT(0, 1), 'Quantity', "GRAV", ...
                'FitRange', [datetime(2003, 1, 1), datetime(2012, 12, 31)]};
            [~, ~, ~, steps, relaxs] = testCase.call(args{:}, RelaxationTimescales = years([1, 2]));
            first = testCase.cache('Sumatra_T1-R60-L4-F20030101_20121231');
            second = testCase.cache('Chile_T2-R60-L4-F20030101_20121231');
            savedFirst = readbytes(first);
            savedSecond = readbytes(second);
            ULMO_SEISMIC_FIXTURE.plmt(:, :, 3:4) = 2 * ULMO_SEISMIC_FIXTURE.plmt(:, :, 3:4);
            [~, ~, ~, newSteps, newRelaxs] = testCase.call(args{:}, RelaxationTimescales = years([1, 3]));
            testCase.verifyEqual(newSteps(1, :, :), steps(1, :, :));
            testCase.verifyEqual(newRelaxs(1, :, :), relaxs(1, :, :));
            testCase.verifyNotEqual(newRelaxs(2, :, :), relaxs(2, :, :));
            testCase.verifyEqual(readbytes(first), savedFirst);
            testCase.verifyEqual(readbytes(second), savedSecond);
            testCase.verifyTrue(isfile(testCase.cache('Chile_T3-R60-L4-F20030101_20121231')));
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 2);
        end

        function relaxationRefreshRespectsSaveData(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            args = {'Chile', 60, NaT, 'RelaxationTimescales', years(2)};
            path = testCase.cache('Chile_T2-R60-L4');
            testCase.call(args{:}, SaveData = false);
            testCase.verifyFalse(isfile(path));
            [original, ~, ~, ~, relax] = testCase.call(args{:});
            contents = readbytes(path);
            ULMO_SEISMIC_FIXTURE.plmt(:, :, 3:4) = 2 * ULMO_SEISMIC_FIXTURE.plmt(:, :, 3:4);
            [fresh, ~, ~, ~, freshRelax] = testCase.call(args{:}, ForceNew = true, SaveData = false);
            testCase.verifyEqual(fresh(:, :, 3:4), 2 * original(:, :, 3:4), AbsTol = 1e-12);
            testCase.verifyEqual(freshRelax(:, :, 3:4), 2 * relax(:, :, 3:4), AbsTol = 1e-12);
            testCase.verifyEqual(readbytes(path), contents);
            testCase.verifyEqual(testCase.call(args{:}), original);
            testCase.call(args{:}, ForceNew = true);
            testCase.verifyEqual(testCase.call(args{:}), fresh, AbsTol = 1e-12);
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 4);
        end

        function forcedRefitReusesUpstreamCaches(testCase)
            % ForceNew applies only to the seismic fit. SaveData reaches both readers.
            installSolverFixtures(testCase, fullfile(testCase.Scratch, 'hydrology'), ...
                "seismic", "ulmo.hydrology.gldas2plmt");
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            ULMO_SEISMIC_FIXTURE.gldas = ULMO_SEISMIC_FIXTURE.plmt;
            ULMO_SEISMIC_FIXTURE.gldas(:, :, 3:4) = 0;
            args = {'Sumatra', 60, testCase.Origins(1), 'RemoveGLDAS', true};
            original = testCase.call(args{:});
            path = fullfile(testCase.CacheFolder, 'GRACE2SEISMIC-CSR0660_NOAH21-Sumatra-R60-L4.nc');
            contents = readbytes(path);
            ULMO_SEISMIC_FIXTURE.plmt(:, :, 3:4) = 2 * ULMO_SEISMIC_FIXTURE.plmt(:, :, 3:4);
            fresh = testCase.call(args{:}, ForceNew = true, SaveData = false);
            verifyUpstreamOptions(testCase, false);
            testCase.verifyEqual(fresh(:, :, 3:4), 2 * original(:, :, 3:4), AbsTol = 1e-12);
            testCase.verifyEqual(readbytes(path), contents);
            testCase.verifyEqual(testCase.call(args{:}), original);
            testCase.call(args{:}, ForceNew = true);
            verifyUpstreamOptions(testCase, true);
            testCase.verifyEqual(testCase.call(args{:}), fresh, AbsTol = 1e-12);
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 3);
        end

        function noSaveDoesNotCreateEarthquakeOrBasisCache(testCase)
            testCase.call('Sumatra', 60, testCase.Origins(1), SaveData = false, ...
                FitRange = [datetime(2003, 1, 1), datetime(2012, 12, 31)]);
            testCase.verifyFalse(isfolder(testCase.CacheFolder));
            testCase.verifyEmpty(dir(fullfile(testCase.Scratch, 'GLMALPHA', '*.nc')));
            testCase.verifyFalse(isfolder(fullfile(testCase.Scratch, 'SDWCAP')));
        end

        function emptyRangesAndTruncationAreRejected(testCase)
            % An empty array cannot select the default range or mode count.
            args = {'Sumatra', 60, testCase.Origins(1)};
            testCase.verifyError(@() testCase.call(args{:}, TimeRange = datetime.empty), ...
                'MATLAB:validation:IncompatibleSize');
            testCase.verifyError(@() testCase.call(args{:}, FitRange = datetime.empty), ...
                'MATLAB:validation:IncompatibleSize');
            testCase.verifyError(@() testCase.call(args{:}, Truncation = []), ...
                'ULMO:resolveSlepianModeCount:InvalidTruncation');
        end

        function originsAndRangesRejectSerialDates(testCase)
            % Supply datetimes for earthquake origins and both ranges.
            bounds = datenum(testCase.Time([1, end])); %#ok<DATNM>
            testCase.verifyError(@() testCase.call('Sumatra', 60, bounds(1)), ...
                'MATLAB:validation:UnableToConvert');
            testCase.verifyError(@() testCase.call('Sumatra', 60, NaT(0, 1), TimeRange = bounds), ...
                'MATLAB:validation:UnableToConvert');
            testCase.verifyError(@() testCase.call('Sumatra', 60, NaT(0, 1), FitRange = bounds), ...
                'MATLAB:validation:UnableToConvert');
        end

        function explicitFitRangeAndTruncationReachFit(testCase)
            % Fit a subset of epochs and modes while returning every epoch.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            selected = 10:90;
            fitRange = testCase.Time(selected([1, end]));
            [~, ~, time, step] = testCase.call([0, 90], 60, testCase.Origins(1), ...
                FitRange = fitRange, Truncation = 2, Quantity = "GRAV", ...
                ForceNew = true, SaveData = false);
            testCase.verifyEqual(time, testCase.Time);

            G = ulmo.slepian.glmalpha(60, [2, testCase.Lmax], ...
                Truncation = 2, SaveData = false, BeQuiet = true);
            [~, ~, ~, ~, ~, ~, ~, ~, ~, mapping] = addmon(testCase.Lmax);
            values = reshape(ULMO_SEISMIC_FIXTURE.plmt(selected, :, 3:4), numel(selected), []);
            stepSlep = ulmo.seismic.slept2seismic(values(:, mapping) * G, ...
                time(selected), testCase.Origins(1), [], TimeBounds = testCase.TimeBound(selected, :));
            actual = reshape(step(1, :, 3:4), [], 2);
            testCase.verifyEqual(actual(mapping), G * stepSlep.', AbsTol = 1e-23);
        end

        function periodsAcceptConvertibleValues(testCase)
            % Equivalent text and duration vectors must give the same fit.
            args = {[0, 90], 60, testCase.Origins(1)};
            expected = testCase.call(args{:}, Periods = days([365, 180]), ForceNew = true, SaveData = false);
            actual = testCase.call(args{:}, Periods = ["8760:00:00", "4320:00:00"], ...
                ForceNew = true, SaveData = false);
            testCase.verifyEqual(actual, expected, AbsTol = 1e-13);
        end

        function periodsRejectNumericYears(testCase)
            % MATLAB cannot convert numeric years or [] to durations.
            for value = {[1, 0.5], []}
                testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Origins(1), ...
                    Periods = value{1}), 'MATLAB:validation:UnableToConvert');
            end
        end

        function loveNumberSourceIsFixed(testCase)
            % The source is fixed even for uncached fits.
            testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Origins(1), ...
                LoveNumSource = "Wahr", ForceNew = true, SaveData = false), 'MATLAB:TooManyInputs');
        end

        function nondefaultSettingsRequireUncachedMode(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            alternatives = {{'PolynomialDegree', 1}, {'Periods', years([])}, {'Truncation', 3}, ...
                {'Truncation', "all"}, {'Truncation', "Shannon"}, ...
                {'Deg1Correction', false}, {'C2030Correction', "TN11e"}};

            for iOption = 1:numel(alternatives)
                args = alternatives{iOption};
                testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Origins(1), args{:}), ...
                    'ULMO:grace2seismic:NondefaultCache');
            end

            actual = testCase.call('Sumatra', 60, testCase.Origins(1), ...
                PolynomialDegree = 1, Periods = years([]), Truncation = 3, C2030Correction = "TN11e", ...
                ForceNew = true, SaveData = false);
            args = struct(ULMO_SEISMIC_FIXTURE.arguments{:});
            testCase.verifyEqual(args.C2030Correction, "TN11e");
            testCase.verifyTrue(all(isfinite(actual), 'all'));
            testCase.verifyFalse(isfolder(testCase.CacheFolder));
        end

        function earthquakePairingAndInvalidCells(testCase)
            testCase.verifyError(@() testCase.call({'Sumatra', [1, 2]}, 60, testCase.Origins(1)), ...
                'ULMO:grace2seismic:EventCount');
            testCase.verifyError(@() testCase.call('Sumatra', [10, 20], testCase.Origins(1)), ...
                'ULMO:grace2seismic:EventCount');
            testCase.verifyError(@() testCase.call({[1; 2]}, 60, testCase.Origins(1)), ...
                'ULMO:resolveEarthquakeSpecs:InvalidInput');
            testCase.verifyError(@() testCase.call([1, 100], 60, testCase.Origins(1)), ...
                'ULMO:resolveEarthquakeSpecs:InvalidInput');
            testCase.verifyError(@() testCase.call('unknown', 60, testCase.Origins(1)), ...
                'ULMO:resolveEarthquakeSpecs:UnknownName');
        end

        function previousCacheFolderIsIgnored(testCase)
            % A complete file in the previous location must remain untouched.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            folder = fullfile(getenv('GRACEDATA'), 'Seismic');
            mkdir(folder);
            oldPath = fullfile(folder, 'GRACE2SEISMIC-CSR0660-Sumatra-R60-L4.nc');
            values = zeros((testCase.Lmax + 1)^2, 1);
            writeStepFixture(oldPath, testCase.Origins(1), testCase.Lmax, values, values);
            contents = readbytes(oldPath);
            testCase.call('Sumatra', 60, testCase.Origins(1));
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 1);
            testCase.verifyTrue(isfile(testCase.cache('Sumatra-R60-L4')));
            testCase.verifyEqual(readbytes(oldPath), contents);
        end

        function cacheLocationIsIndependentOfGraceData(testCase)
            setenv('GRACEDATA', '');
            ulmo.seismic.grace2seismic({'csr', "RL06", 60}, 'Sumatra', 60, testCase.Origins(1), 4, BeQuiet = true);
            testCase.verifyTrue(isfile(testCase.cache('Sumatra-R60-L4')));
            testCase.verifyFalse(isfolder(fullfile(testCase.Scratch, 'GRACE', 'Seismic')));
        end

        function sharedProductValidation(testCase)
            % Reject unsupported products before epoch discovery or fitting.
            args = {'Sumatra', 60, testCase.Origins(1), testCase.Lmax};

            for spec = {{'CSR', 'RL04', 60}, {'CSR mascon', 'RL05', 720}, {'CSR', 'RL06', 90}, {'gf', 'RL06', 60}}
                testCase.verifyError(@() ulmo.seismic.grace2seismic(spec{1}, args{:}), ...
                    'MATLAB:validation:UnableToConvert');
            end
        end

        function degreeOneOptionValidation(testCase)
            % Use the same input forms as the GRACE loader.
            args = {'Sumatra', 60, testCase.Origins(1)};
            testCase.verifyError(@() testCase.call(args{:}, Deg1Correction = []), ...
                'MATLAB:validation:IncompatibleSize');

            for value = {[], {}, '', "ice6gd", 42}
                testCase.verifyError(@() testCase.call(args{:}, RecomputeDegree1 = value{1}), ...
                    'ULMO:mustBeGraceRecomputation:InvalidInput');
            end
        end

        function correctionInputsAndProgress(testCase)
            % Omitted options use the release defaults. Cache hits skip the loader.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            args = {{'csr', 'RL06', 60}, 'Sumatra', 60, testCase.Origins(1), testCase.Lmax};
            saved = evalc('ulmo.seismic.grace2seismic(args{:});');
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.product, ulmo.grace.GRACESHProduct(testCase.Product));
            pairs = ULMO_SEISMIC_FIXTURE.arguments;
            forwarded = cell2struct(pairs(2:2:end), pairs(1:2:end), 2);
            testCase.verifyTrue(forwarded.Deg1Correction);
            testCase.verifyEqual(forwarded.C2030Correction, "TN14");
            testCase.verifyFalse(forwarded.RecomputeDegree1);
            testCase.verifyEqual(forwarded.CallChain, {'ulmo.seismic.grace2seismic'});
            loaded = evalc('ulmo.seismic.grace2seismic(args{:});');
            testCase.verifyTrue(contains(saved, 'Saved'));
            testCase.verifyTrue(contains(loaded, 'Loaded'));
            testCase.verifyTrue(contains(loaded, [args{2}, ' correction']));
            testCase.verifyEmpty(evalc('ulmo.seismic.grace2seismic(args{:}, BeQuiet=true);'));
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 1);
        end

        function recomputationModelName(testCase)
            % Forward the model name unchanged for uncached fits.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Origins(1), ...
                RecomputeDegree1 = 'ice6gd'), 'ULMO:grace2seismic:NondefaultCache');
            testCase.call('Sumatra', 60, testCase.Origins(1), RecomputeDegree1 = 'ice6gd', ...
                ForceNew = true, SaveData = false);
            pairs = ULMO_SEISMIC_FIXTURE.arguments;
            forwarded = cell2struct(pairs(2:2:end), pairs(1:2:end), 2);
            testCase.verifyEqual(forwarded.RecomputeDegree1, 'ice6gd');
        end

        function coefficientDatesMustMatchActualWindows(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            ULMO_SEISMIC_FIXTURE.time(1) = ULMO_SEISMIC_FIXTURE.time(1) + days(1);
            testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Origins(1)), ...
                'ULMO:loadCorrectedGraceData:InvalidTime');
        end

        function missingGldasCannotReuseUncorrectedCache(testCase)
            testCase.call('Sumatra', 60, testCase.Origins(1));
            testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Origins(1), RemoveGLDAS = true), ...
                'ULMO:locateGldasInputPaths:MissingData');
        end
    end

    methods
        function useTwoEarthquakeCatalogue(testCase)
            % Use a temporary package so the production catalogue stays unchanged.
            root = fullfile(testCase.Scratch, 'catalogue');
            package = fullfile(root, '+ulmo', '+seismic');
            mkdir(package);
            copyfile(fullfile(testCase.Root, 'toolbox', '+ulmo', '+seismic'), package);
            writelines(["name,time,longitude,latitude,aliases,relaxation_timescale_yr"; ...
                "Sumatra,2004-12-26,95.982,3.295,Indian Ocean,"; ...
                "Chile,2010-02-27,-72.733,-35.909,Maule,1.5"], fullfile(package, 'earthquake_catalogue.csv'));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            testCase.assertEqual(which('ulmo.seismic.grace2seismic'), fullfile(package, 'grace2seismic.m'));
        end

        function varargout = call(testCase, eqs, radius, origins, varargin)
            [varargout{1:nargout}] = ulmo.seismic.grace2seismic(testCase.Product, eqs, radius, origins, ...
                testCase.Lmax, 'BeQuiet', true, varargin{:});
        end

        function [seis, seisStd, time] = verifyGldasWarning(testCase, nMissing, varargin)
            [messages, seis, seisStd, time] = evalc('testCase.call(varargin{:})');
            if nMissing == 0
                testCase.verifyFalse(contains(messages, 'Missing GLDAS data'));
            else
                testCase.verifyEqual(count(messages, 'Missing GLDAS data'), 1);
                testCase.verifyTrue(contains(messages, sprintf('GRACE epochs in the fit by %d.', nMissing)));
            end
        end

        function path = writeGldasCache(testCase, timeBound, gldas)
            % Exercise the public reader with surface load on the GRACE schedule.
            folder = fullfile(testCase.Scratch, 'GLDAS', 'NOAH21', 'SH');
            mkdir(folder);
            path = fullfile(folder, sprintf('NOAH21-total-Tgrace-L%d.nc', testCase.Lmax));
            ulmo.nc.writeTimeCoordinate(path, mean(timeBound, 2), timeBound);
            ulmo.nc.writeShCoordinate(path, testCase.Lmax);
            [~, ~, ~, ~, ~, ~, ~, ~, ~, mapping] = addmon(testCase.Lmax);
            gldas = convertgravity(gldas, 'GRAV', 'SD', EquatorRadius = 6378136.3);
            values = reshape(gldas(:, :, 3:4), size(timeBound, 1), []);
            ulmo.nc.writeShmodeVariable(path, 'gldas_load', values(:, mapping).', ...
                LongName = 'water mass per unit area over land from GLDAS', Units = 'kg m-2');
        end

        function path = cache(testCase, stem)
            path = fullfile(testCase.CacheFolder, "GRACE2SEISMIC-CSR0660-" + stem + ".nc");
        end
    end
end

function clearfixture()
clear global ULMO_SEISMIC_FIXTURE
end

function modes = outputStokes(field, qty, dimOrder)
% Undo the layout and the synthetic fixture's degree-dependent quantity conversion factors.
if dimOrder == "timelast"
    field = permute(field, [3, 1, 2]);
end
modes = ulmo.sh.shlmcs2shmode(field);
if qty ~= "GRAV"
    modes = modes / 6378136.3;
end
if qty == "SD"
    [~, degree] = addmout(max(field(1, :, 1)));
    love = -0.01 * degree;
    modes = modes .* (1 + love) ./ (2 * degree + 1) * (3 / 5517);
end
end

function writeStepFixture(path, origin, Lmax, step, stepStd)
ulmo.nc.writeCoordinate(path, 'origin_time', seconds(origin - datetime(2000, 1, 1)), ...
    'earthquake origin time', 'seconds since 2000-01-01 00:00:00', StandardName = 'time');
ulmo.nc.writeShCoordinate(path, Lmax);
dims = {'sh_mode', 'origin_time'};
ulmo.nc.writeVariable(path, 'seismic_step_stokes', step, Dimensions = dims);
if nargin == 5
    ulmo.nc.writeVariable(path, 'seismic_step_stokes_std', stepStd, Dimensions = dims);
end
end

function verifyUpstreamOptions(testCase, saveData)
global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
for args = {ULMO_SEISMIC_FIXTURE.arguments, ULMO_SEISMIC_FIXTURE.gldasArguments}
    pairs = args{1};
    options = cell2struct(pairs(2:2:end), cellstr(string(pairs(1:2:end))), 2);
    testCase.verifyFalse(options.ForceNew);
    testCase.verifyEqual(options.SaveData, saveData);
end
end

function verifyFitDates(testCase, path, first, last)
testCase.assertTrue(isfile(path));
testCase.verifyEqual(string(ncreadatt(path, '/', 'fit_start')), string(first, 'yyyy-MM-dd HH:mm:ss'));
testCase.verifyEqual(string(ncreadatt(path, '/', 'fit_end')), string(last, 'yyyy-MM-dd HH:mm:ss'));
end

function verifyOriginTime(testCase, path, origin)
info = ncinfo(path, 'origin_time');
testCase.verifyEqual({info.Dimensions.Name}, {'origin_time'});
testCase.verifyEqual(info.Size, 1);
testCase.verifyEqual(ncread(path, 'origin_time'), seconds(origin - datetime(2000, 1, 1)));
testCase.verifyEqual(ncreadatt(path, 'origin_time', 'standard_name'), 'time');
testCase.verifyEqual(ncreadatt(path, 'origin_time', 'units'), 'seconds since 2000-01-01 00:00:00');
testCase.verifyEqual(ncreadatt(path, 'origin_time', 'calendar'), 'proleptic_gregorian');
testCase.verifyFalse(ulmo.nc.hasVariables(path, "time"));
end

function hideVariable(path, name)
ncid = netcdf.open(path, 'WRITE');
cleanup = onCleanup(@() netcdf.close(ncid));
varid = netcdf.inqVarID(ncid, char(name));
netcdf.renameVar(ncid, varid, 'hidden');
end

function data = readbytes(path)
fid = fopen(path, 'r');
cleanup = onCleanup(@() fclose(fid));
data = fread(fid, Inf, '*uint8');
end

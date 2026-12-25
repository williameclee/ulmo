%% GRACE2SEISMICTEST - Checks independent fits, event identities and NetCDF caches.
% Uses synthetic GRACE harmonics and real source-window parsing, cap bases,
% temporal fits and NetCDF I/O. A loader fixture records refresh/save options.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/25, En-Chi Lee (williameclee@gmail.com)

classdef grace2seismicTest < matlab.unittest.TestCase

    properties (TestParameter)
        quantity = {"GRAV", "POT", "SD"}
        outputFormat = {"timefirst", "traditional"}
    end

    properties
        Root
        Scratch
        Epochs
        Dates
        Events = [datetime(2004, 12, 26); datetime(2010, 2, 27)]
        Product = {'CSR', 'RL06', 60}
        L = 4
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
            testCase.Epochs = [starts, starts + calmonths(1)];
            testCase.Dates = mean(testCase.Epochs, 2);
            [~, ~, ~, template, ~, ~, ~, ~, ~, mapping] = addmon(testCase.L);
            nHarmonic = (testCase.L + 1) ^ 2;
            time = years(testCase.Dates - testCase.Dates(1));
            values = 1 + time * (1:nHarmonic) / 30 + ...
                sin(time * (1:nHarmonic) * 3.17) / 40 + ...
                (testCase.Dates >= testCase.Events(1)) * cos(1:nHarmonic) + ...
                (testCase.Dates >= testCase.Events(2)) * sin(1:nHarmonic);
            coefficients = zeros(numel(starts), 2 * size(template, 1));
            coefficients(:, mapping) = 1e-11 * values;
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            ULMO_SEISMIC_FIXTURE = struct('calls', 0, 'dates', testCase.Dates);
            ULMO_SEISMIC_FIXTURE.plmt = cat(3, ...
                repmat(reshape(template(:, 1:2), 1, [], 2), numel(starts), 1, 1), ...
                reshape(coefficients, numel(starts), [], 2));
            ULMO_SEISMIC_FIXTURE.sigma = ULMO_SEISMIC_FIXTURE.plmt;
            ULMO_SEISMIC_FIXTURE.sigma(:, :, 3:4) = 1e-13;
            testCase.addTeardown(@() clearfixture());
            installSolverFixtures(testCase, fullfile(testCase.Scratch, 'loader'), "seismic");

            for iDate = 1:numel(starts)
                path = fullfile(raw, sprintf('GSM-2_%03d_BA01_0600', iDate));
                fid = fopen(path, 'w');
                fprintf(fid, 'EARTH 3.986004415e14 6378136.3\n');

                for iRow = 1:size(template, 1)
                    fprintf(fid, 'GRCOF2 %d %d 0 0 1e-12 1e-12 %s %s 0\n', ...
                        template(iRow, 1:2), ...
                        string(testCase.Epochs(iDate, 1), 'yyyyMMdd.HHmm'), ...
                        string(testCase.Epochs(iDate, 2), 'yyyyMMdd.HHmm'));
                end

                fclose(fid);
            end

        end

    end

    methods (Test)

        function excludedDegreesCannotAffectFitOrUncertainty(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            [a, sa, ~, ea] = testCase.call('Sumatra', 60, testCase.Events(1), SaveData = false);
            ULMO_SEISMIC_FIXTURE.plmt(:, 1:3, 3:4) = NaN;
            [b, sb, ~, eb] = testCase.call('Sumatra', 60, testCase.Events(1), SaveData = false);
            testCase.verifyEqual(b, a);
            testCase.verifyEqual(sb, sa);
            testCase.verifyEqual(eb, ea);
            testCase.verifyEqual(a(:, 1:3, 3:4), zeros(numel(testCase.Dates), 3, 2));
            testCase.verifyEqual(sa(:, 1:3, 3:4), zeros(numel(testCase.Dates), 3, 2));
            testCase.verifyEqual(ea(:, 1:3, 3:4), zeros(1, 3, 2));
        end

        function maximumDegreeMustBeAtLeastTwo(testCase)

            for degree = [0, 1]
                testCase.verifyError(@() ulmo.seismic.grace2seismic(testCase.Product, 'Sumatra', 60, ...
                    testCase.Events(1), degree), 'MATLAB:validators:mustBeGreaterThanOrEqual');
            end

            [p, s] = ulmo.seismic.grace2seismic(testCase.Product, 'Sumatra', 60, ...
                testCase.Events(1), 2, SaveData = false, BeQuiet = true);
            testCase.verifySize(p, [numel(testCase.Dates), 6, 4]);
            testCase.verifyEqual(s(:, 1:3, 3:4), zeros(numel(testCase.Dates), 3, 2));
        end

        function matchingProductDegreeOmitsCacheSuffix(testCase)
            % Seed a degree-60 cache to test naming/reuse without a large cap solve.
            [~, ~, ~, field] = addmon(60);
            field(:, 3:4) = 0;
            field(end, 3) = 2;
            field(end, 4) = -3;
            folder = fullfile(getenv('GRACEDATA'), 'Seismic');
            mkdir(folder);
            path = fullfile(folder, 'GRACE2SEISMIC-CSR0660-Sumatra-R60.nc');
            % The first and last modes of degree 60 are C60,60 and S60,60.
            values = zeros(61^2, 1);
            values([60^2 + 1, end]) = [2; -3];
            writeStepFixture(path, testCase.Events(1), 60, values, zeros(size(values)));
            [p, s, ~, event] = ulmo.seismic.grace2seismic(testCase.Product, 'Sumatra', 60, ...
                testCase.Events(1), 60, Quantity = "GRAV", BeQuiet = true);
            % Omitting both times and degree must reuse the same catalogue cache.
            implicit = ulmo.seismic.grace2seismic(testCase.Product, 'Sumatra', 60, Quantity = "GRAV", BeQuiet = true);
            testCase.verifyEqual(implicit, p);
            testCase.verifyEqual(squeeze(event), field);
            testCase.verifyEqual(p(end, :, 3:4), reshape(field(:, 3:4), 1, [], 2));
            testCase.verifyEqual(s(:, :, 3:4), zeros(numel(testCase.Dates), size(field, 1), 2));
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 0);
            testCase.verifyNumElements(dir(fullfile(folder, '*.nc')), 1);
        end

        function uncachedFitsRemainIndependent(testCase)
            [combined, sigma, ~, events] = ulmo.seismic.grace2seismic(testCase.Product, {'Sumatra', 'Chile'}, ...
                60, testCase.Events, testCase.L, ForceNew = true, SaveData = false, BeQuiet = true);
            [a, sa, ~, ea] = testCase.call('Sumatra', 60, testCase.Events(1), ForceNew = true, SaveData = false);
            [b, sb, ~, eb] = testCase.call('Chile', 60, testCase.Events(2), ForceNew = true, SaveData = false);
            testCase.verifyEqual(combined(:, :, 3:4), a(:, :, 3:4) + b(:, :, 3:4), AbsTol = 1e-13);
            testCase.verifyEqual(sigma(:, :, 3:4) .^ 2, sa(:, :, 3:4) .^ 2 + sb(:, :, 3:4) .^ 2, AbsTol = 1e-13);
            testCase.verifyEqual(events, cat(1, ea, eb), AbsTol = 1e-13);
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 3);
        end

        function outputUnitsShareOneStokesFit(testCase)
            % A default SD request must save the unconverted steps and errors.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            args = {'Sumatra', 60, testCase.Events(1)};
            [sd, sdStd, ~, sdEvent] = testCase.call(args{:});
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.unit, "GRAV");
            path = testCase.cache('Sumatra-R60-L4');
            testCase.verifyEqual(ncreadatt(path, 'seismic_step_stokes', 'units'), '1');
            [grav, gravStd, ~, gravEvent] = testCase.call(args{:}, Quantity = "GRAV");
            [~, ~, ~, ~, ~, ~, ~, ~, ~, mapping] = addmon(testCase.L);
            field = squeeze(gravEvent(1, :, 3:4));
            sigma = squeeze(gravStd(end, :, 3:4));
            testCase.verifyEqual(field(mapping), ncread(path, 'seismic_step_stokes'));
            testCase.verifyEqual(sigma(mapping), ncread(path, 'seismic_step_stokes_std'));
            [pot, potStd, ~, potEvent] = testCase.call(args{:}, Quantity = "POT");
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 1);
            testCase.verifyNumElements(dir(fullfile(fileparts(path), '*.nc')), 1);

            % Compare the fresh and cached outputs with conversion after assembly.
            radius = 6378136.3;
            testCase.verifyEqual(sd, convertgravity(grav, 'GRAV', 'SD', EquatorRadius = radius), RelTol = 1e-13);
            testCase.verifyEqual(sdStd, convertgravity(gravStd, 'GRAV', 'SD', EquatorRadius = radius), RelTol = 1e-13);
            testCase.verifyEqual(sdEvent, convertgravity(gravEvent, 'GRAV', 'SD', EquatorRadius = radius));
            testCase.verifyEqual(pot(:, :, 3:4), grav(:, :, 3:4) * radius, RelTol = 1e-13);
            testCase.verifyEqual(potStd(:, :, 3:4), gravStd(:, :, 3:4) * radius, RelTol = 1e-13);
            testCase.verifyEqual(potEvent(:, :, 3:4), gravEvent(:, :, 3:4) * radius);
        end

        function realLoaderConsumesSyntheticSourceFiles(testCase)
            % Remove the substitute namespace so MATLAB resolves the production reader.
            rmpath(fullfile(testCase.Scratch, 'loader'));
            testCase.assertEqual(which('ulmo.grace.grace2plmt'), ...
                fullfile(testCase.Root, 'toolbox', '+ulmo', '+grace', 'grace2plmt.m'));
            mkdir(getenv('GRACEDATA'));
            [p, sigma, dates] = testCase.call('Sumatra', 60, testCase.Events(1), ...
                Quantity = 'GRAV', Deg1Correction = false, C2030Correction = "none", ...
                ForceNew = true, SaveData = false);
            testCase.verifyEqual(dates, testCase.Dates);
            testCase.verifyLessThan(max(abs(p(:, :, 3:4)), [], 'all'), 1e-14);
            testCase.verifyTrue(all(isfinite(sigma), 'all'));
            testCase.verifyFalse(isfolder(fullfile(getenv('GRACEDATA'), 'Seismic')));
        end

        function gldasIsSubtractedBeforeFittingAndCachedSeparately(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            % The CSR schedule includes a synthetic epoch in the gap.
            [bounds, synthetic] = fillgraceepochs(testCase.Epochs);
            gldas = repmat(ULMO_SEISMIC_FIXTURE.plmt(1, :, :), size(bounds, 1), 1, 1);
            gldas(synthetic, :, 3:4) = NaN;
            gldas(~synthetic, :, :) = ULMO_SEISMIC_FIXTURE.plmt;
            gldas(:, :, 3:4) = 0.25 * gldas(:, :, 3:4);
            gldas(~synthetic, 1, 3) = 1;
            gldas(:, 2:3, 3:4) = NaN;
            gldasPath = testCase.writeGldasCache(bounds, gldas);
            [original, originalStd, ~, originalEvent] = testCase.call('Sumatra', 60, testCase.Events(1));
            [corrected, correctedStd, ~, correctedEvent] = testCase.call('Sumatra', 60, ...
                testCase.Events(1), RemoveGLDAS = true);
            testCase.verifyEqual(corrected(:, :, 3:4), 0.75 * original(:, :, 3:4), AbsTol = 1e-12);
            testCase.verifyEqual(correctedStd(:, :, 3:4), 0.75 * originalStd(:, :, 3:4), AbsTol = 1e-12);
            testCase.verifyEqual(correctedEvent(:, :, 3:4), 0.75 * originalEvent(:, :, 3:4), AbsTol = 1e-12);
            path = fullfile(getenv('GRACEDATA'), 'Seismic', ...
                'GRACE2SEISMIC-CSR0660_NOAH21-Sumatra-R60-L4.nc');
            testCase.assertTrue(isfile(path));
            testCase.verifyEqual(ncreadatt(path, '/', 'love_number_source'), 'ISSM');
            testCase.verifyTrue(contains(ncreadatt(path, '/', 'gldas_product'), 'GLDAS_NOAH10_M.2.1'));
            testCase.verifyTrue(contains(ncreadatt(path, '/', 'gldas_product'), 'CSR RL06 degree-60'));
            % A forced refresh must bypass both the event and the GLDAS cache.
            testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Events(1), ...
                RemoveGLDAS = true, ForceNew = true, SaveData = false), ...
                'ULMO:locateGldasInputPaths:MissingData');
            delete(gldasPath);
            cached = testCase.call('Sumatra', 60, testCase.Events(1), RemoveGLDAS = true);
            testCase.verifyEqual(cached, corrected);
        end

        function gldasUsesNearestCsrEpochAndKeepsProductDates(testCase)
            % Shift a GFZ window by four days across the month boundary.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            iFeb = find(testCase.Epochs(:, 1) == datetime(2004, 2, 1));
            raw = fullfile(getenv('ORIGINALGRACEDATA'), 'RL06');
            movefile(fullfile(raw, 'CSR'), fullfile(raw, 'GFZ'));
            testCase.Product{1} = 'GFZ';
            path = fullfile(raw, 'GFZ', sprintf('GSM-2_%03d_BA01_0600', iFeb));
            lines = replace(readlines(path), "20040201.0000 20040301.0000", "20040205.0000 20040305.0000");
            writelines(lines, path);
            ULMO_SEISMIC_FIXTURE.dates(iFeb) = testCase.Dates(iFeb) + days(4);

            gldas = ULMO_SEISMIC_FIXTURE.plmt;
            gldas(:, :, 3:4) = 0;
            gldas(iFeb:iFeb + 1, 4, 3) = [1; 8] * 1e-10;
            testCase.writeGldasCache(testCase.Epochs, gldas);
            args = {'Sumatra', 60, testCase.Events(1), 'SaveData', false, 'Quantity', "GRAV"};
            [actual, sigma, dates] = testCase.call(args{:}, RemoveGLDAS = true);
            testCase.verifyEqual(dates, ULMO_SEISMIC_FIXTURE.dates);
            % Each observation uses its nearest CSR mean without reaveraging.
            ULMO_SEISMIC_FIXTURE.plmt(iFeb:iFeb + 1, 4, 3) = ...
                ULMO_SEISMIC_FIXTURE.plmt(iFeb:iFeb + 1, 4, 3) - [1; 8] * 1e-10;
            [expected, expectedSigma] = testCase.call(args{:});
            testCase.verifyEqual(actual, expected, AbsTol = 1e-23);
            testCase.verifyEqual(sigma, expectedSigma, AbsTol = 1e-23);
        end

        function missingGldasEpochRejectsFit(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.writeGldasCache(testCase.Epochs(2:end, :), ULMO_SEISMIC_FIXTURE.plmt(2:end, :, :));
            testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Events(1), RemoveGLDAS = true), ...
                'ULMO:grace2seismic:GldasCoverage');
            testCase.verifyFalse(isfile(fullfile(getenv('GRACEDATA'), 'Seismic', ...
                'GRACE2SEISMIC-CSR0660_NOAH21-Sumatra-R60-L4.nc')));
        end

        function unavailableGldasCoefficientsRejectFit(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            gldas = ULMO_SEISMIC_FIXTURE.plmt;
            gldas(2, :, 3:4) = NaN;
            testCase.writeGldasCache(testCase.Epochs, gldas);
            testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Events(1), RemoveGLDAS = true), ...
                'ULMO:grace2seismic:GldasCoverage');
        end

        function mixedEventsAreIndependentAndAdditive(testCase)
            [combined, uncertainty, dates, events] = ulmo.seismic.grace2seismic(testCase.Product, ...
                {'Sumatra', [-72.733, -35.909]}, [60, 70], testCase.Events, testCase.L, BeQuiet = true);
            [first, firstStd, ~, firstEvent] = testCase.call('Sumatra', 60, testCase.Events(1));
            [second, secondStd, ~, secondEvent] = testCase.call('Chile', 70, testCase.Events(2));
            testCase.verifyEqual(combined(:, :, 3:4), first(:, :, 3:4) + second(:, :, 3:4), AbsTol = 1e-13);
            testCase.verifyEqual(uncertainty(:, :, 3:4) .^ 2, ...
                firstStd(:, :, 3:4) .^ 2 + secondStd(:, :, 3:4) .^ 2, AbsTol = 1e-13);
            testCase.verifyEqual(events, cat(1, firstEvent, secondEvent));
            testCase.verifyEqual(dates, testCase.Dates);
            [reversed, ~, ~, reversedEvents] = ulmo.seismic.grace2seismic(testCase.Product, ...
                {'Chile', 'Sumatra'}, [70, 60], flip(testCase.Events), testCase.L, BeQuiet = true);
            testCase.verifyEqual(reversed, combined, AbsTol = 1e-13);
            testCase.verifyEqual(reversedEvents, flip(events, 1));
        end

        function defaultFitMatchesDirectBasisCalculation(testCase)
            [~, ~, ~, event] = testCase.call('Sumatra', 60, testCase.Events(1), Quantity = "GRAV");
            testCase.prepareCapReference();
            GVN = seismiccapbasis([95.982, 3.295], 60, testCase.L, SaveData = false);
            G = GVN{1};
            [~, ~, ~, ~, ~, ~, ~, ~, ~, mapping] = addmon(testCase.L);
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            values = reshape(ULMO_SEISMIC_FIXTURE.plmt(:, :, 3:4), numel(testCase.Dates), []);
            [step, stepStd] = ulmo.seismic.slept2seismic(values(:, mapping) * G, ...
                testCase.Dates, testCase.Events(1), [], TimeBounds = testCase.Epochs);
            actual = reshape(event(1, :, 3:4), [], 2);
            testCase.verifyEqual(actual(mapping), G * step.', AbsTol = 1e-23);
            path = testCase.cache('Sumatra-R60-L4');
            testCase.verifyEqual(ncread(path, 'seismic_step_stokes'), actual(mapping));
            testCase.verifyEqual(ncread(path, 'seismic_step_stokes_std'), sqrt((G .^ 2) * stepStd.' .^ 2), AbsTol = 1e-23);
            testCase.verifyEqual(ncread(path, 'max_slep_mode'), int32(size(G, 2)));
            testCase.verifyEqual(ncread(path, 'shannon_number'), GVN{3});
            testCase.verifyEmpty(ncinfo(path, 'max_slep_mode').Dimensions);
            testCase.verifyEmpty(ncinfo(path, 'shannon_number').Dimensions);
            testCase.verifyEqual(ncreadatt(path, 'max_slep_mode', 'long_name'), 'maximum retained Slepian mode index');
            testCase.verifyEqual(ncreadatt(path, 'shannon_number', 'long_name'), 'Shannon number');
            testCase.verifyEqual(ncread(path, 'max_sh_degree'), int32(testCase.L));
            verifyOriginTime(testCase, path, testCase.Events(1));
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
                testCase.verifyEqual(info.Size, [(testCase.L + 1)^2, 1]);
                testCase.verifyEqual(ncreadatt(path, name, 'coordinates'), 'sh_degree sh_order');
                testCase.verifyEqual(ncreadatt(path, name, 'units'), '1');
                testCase.verifyFalse(ismember('cell_methods', {info.Attributes.Name}));
            end
        end

        function relaxationMatchesDirectModeCalculation(testCase, quantity, outputFormat)
            % Combine amplitudes and their covariance in each Slepian mode
            % before projecting to harmonic coefficients.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            onset = testCase.Events(1);
            tau = years(1.5);
            [seis, sigma, dates, steps, relaxations] = testCase.call('Sumatra', 60, onset, ...
                Quantity = quantity, OutputFormat = outputFormat, RelaxationTimescales = tau);
            testCase.verifyEqual(dates, testCase.Dates);
            testCase.prepareCapReference();
            basis = seismiccapbasis([95.982, 3.295], 60, testCase.L, SaveData = false);
            G = basis{1};
            [~, ~, ~, ~, ~, ~, ~, ~, ~, mapping] = addmon(testCase.L);
            values = reshape(ULMO_SEISMIC_FIXTURE.plmt(:, :, 3:4), numel(dates), []);
            [a, aStd, b, bStd, abCov] = ulmo.seismic.slept2seismic( ...
                values(:, mapping) * G, dates, onset, [], ...
                RelaxationTimescales = tau, TimeBounds = testCase.Epochs);

            % Integrate the exponential directly over the part after onset.
            width = days(diff(testCase.Epochs, 1, 2));
            startLag = max(0, days(testCase.Epochs(:, 1) - onset));
            endLag = max(0, days(testCase.Epochs(:, 2) - onset));
            H = (endLag - startLag) ./ width;
            R = H + days(tau) * (exp(-endLag / days(tau)) - exp(-startLag / days(tau))) ./ width;
            expected = (H * a + R * b) * G.';
            variance = H .^ 2 * aStd .^ 2 + R .^ 2 * bStd .^ 2 + 2 * (H .* R) * abCov;
            expectedStd = sqrt(variance * (G .^ 2).');
            testCase.verifyTrue(any(abCov < 0));
            testCase.verifyEqual(H(H > 0 & H < 1), 6 / 31);
            toStokes = @(field) outputStokes(field, quantity, outputFormat);
            testCase.verifyEqual(toStokes(steps), G * a.', AbsTol = 1e-23);
            testCase.verifyEqual(toStokes(relaxations), G * b.', AbsTol = 1e-23);
            testCase.verifyEqual(toStokes(seis), expected.', AbsTol = 1e-23);
            testCase.verifyEqual(toStokes(sigma), expectedStd.', AbsTol = 1e-24);

            % The cache stores the signed covariance in the same harmonic basis.
            path = testCase.cache('Sumatra_T1p5-R60-L4');
            testCase.assertTrue(isfile(path));
            testCase.verifyEqual(ncread(path, 'seismic_step_stokes'), G * a.', AbsTol = 1e-23);
            testCase.verifyEqual(ncread(path, 'seismic_relaxation_stokes'), G * b.', AbsTol = 1e-23);
            testCase.verifyEqual(ncread(path, 'seismic_step_stokes_std'), ...
                sqrt((G .^ 2) * (aStd.' .^ 2)), AbsTol = 1e-23);
            testCase.verifyEqual(ncread(path, 'seismic_relaxation_stokes_std'), ...
                sqrt((G .^ 2) * (bStd.' .^ 2)), AbsTol = 1e-23);
            testCase.verifyEqual(ncread(path, 'seismic_step_relaxation_covariance'), ...
                (G .^ 2) * abCov.', AbsTol = 1e-35);
            verifyOriginTime(testCase, path, onset);
            testCase.verifyEqual(ncread(path, 'relaxation_timescale'), seconds(tau));
            testCase.verifyEmpty(ncinfo(path, 'relaxation_timescale').Dimensions);
            testCase.verifyEqual(ncreadatt(path, 'relaxation_timescale', 'units'), 's');
            testCase.verifyEqual(ncreadatt(path, 'seismic_relaxation_stokes', 'ancillary_variables'), ...
                'seismic_relaxation_stokes_std');
            testCase.verifyNotEmpty(ncreadatt(path, '/', 'date_created'));
            for name = ["seismic_relaxation_stokes", "seismic_relaxation_stokes_std", ...
                    "seismic_step_relaxation_covariance"]
                info = ncinfo(path, name);
                testCase.verifyEqual({info.Dimensions.Name}, {'sh_mode', 'origin_time'});
                testCase.verifyEqual(info.Size, [(testCase.L + 1)^2, 1]);
                testCase.verifyEqual(ncreadatt(path, name, 'coordinates'), 'sh_degree sh_order');
                testCase.verifyEqual(ncreadatt(path, name, 'units'), '1');
            end

            % Reconstruct the partial epoch and its uncertainty from the cache.
            [cached, cachedStd, cachedDates, cachedSteps, cachedRelax] = testCase.call( ...
                'Indian Ocean', 60, NaT, Quantity = quantity, OutputFormat = outputFormat, ...
                RelaxationTimescales = tau, SaveData = false);
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 1);
            testCase.verifyEqual(cachedDates, dates);
            testCase.verifyEqual(cached, seis);
            testCase.verifyEqual(cachedStd, sigma);
            testCase.verifyEqual(cachedSteps, steps);
            testCase.verifyEqual(cachedRelax, relaxations);
        end

        function catalogueAndExplicitTimescalesShareCache(testCase)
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

            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            [seis, sigma, dates, steps, relaxs] = testCase.call(["Sumatra", "Maule"], [60, 70], NaT(0, 1));
            testCase.verifyTrue(isfile(testCase.cache('Sumatra-R60-L4')));
            testCase.verifyTrue(isfile(testCase.cache('Chile_T1p5-R70-L4')));
            testCase.verifyTrue(any(relaxs(2, :, 3:4) ~= 0, 'all'));

            [cached, cachedStd, cachedDates, cachedSteps, cachedRelax] = testCase.call( ...
                ["Sumatra", "Chile"], [60, 70], testCase.Events, RelaxationTimescales = years([NaN, 1.5]));
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 1);
            testCase.verifyEqual(cached, seis);
            testCase.verifyEqual(cachedStd, sigma);
            testCase.verifyEqual(cachedDates, dates);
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
            tau = years(2);
            range = testCase.Dates(testCase.Dates >= datetime(2010, 2, 1) & ...
                testCase.Dates < datetime(2010, 4, 1));
            args = {'TimeRange', range.'};
            [combined, sigma, dates, steps, relaxations] = testCase.call( ...
                ["Sumatra", "Chile"], [60, 70], NaT(0, 1), args{:}, ...
                RelaxationTimescales = [years(NaN), tau], OutputFormat = "traditional");
            [first, firstStd, ~, firstStep, firstRelax] = testCase.call( ...
                'Sumatra', 60, NaT, args{:}, RelaxationTimescales = []);
            [second, secondStd, ~, secondStep, secondRelax] = testCase.call( ...
                'Chile', 70, NaT, args{:}, RelaxationTimescales = tau);
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 1);
            testCase.verifyTrue(isfile(testCase.cache('Sumatra-R60-L4')));
            testCase.verifyTrue(isfile(testCase.cache('Chile_T2-R70-L4')));
            testCase.verifyEqual(dates, range);
            testCase.verifyEqual(firstRelax(:, :, 3:4), zeros(1, 15, 2));
            testCase.verifyTrue(any(secondRelax(:, :, 3:4) ~= 0, 'all'));
            testCase.verifyEqual(steps, permute([firstStep; secondStep], [2, 3, 1]), AbsTol = 1e-13);
            testCase.verifyEqual(relaxations, permute([firstRelax; secondRelax], [2, 3, 1]), AbsTol = 1e-13);
            testCase.verifyEqual(combined(:, 3:4, :), ...
                permute(first(:, :, 3:4) + second(:, :, 3:4), [2, 3, 1]), AbsTol = 1e-13);
            testCase.verifyEqual(sigma(:, 3:4, :), ...
                permute(hypot(firstStd(:, :, 3:4), secondStd(:, :, 3:4)), [2, 3, 1]), AbsTol = 1e-13);
        end

        function invalidTimescalesFailBeforeLoadingObservations(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyError(@() testCase.call(["Sumatra", "Chile"], 60, NaT(0, 1), ...
                RelaxationTimescales = years(NaN)), 'ULMO:grace2seismic:EventCount');
            testCase.verifyError(@() testCase.call("Chile", 60, NaT, RelaxationTimescales = years(0)), ...
                'ULMO:grace2seismic:InvalidRelaxationTimescales');
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 0);
            testCase.verifyFalse(isfolder(fullfile(getenv('GRACEDATA'), 'Seismic')));
        end

        function outputSelectionAndLayoutsReuseStaticCache(testCase)
            [all, allStd, ~, allEvents] = testCase.call('Sumatra', 60, testCase.Events(1));
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            calls = ULMO_SEISMIC_FIXTURE.calls;
            selected = [20, 30];
            [part, partStd, dates, events] = testCase.call('Sumatra', 60, testCase.Events(1), ...
                TimeRange = testCase.Dates(selected).', OutputFormat = 'traditional');
            testCase.verifyEqual(part, permute(all(20:30, :, :), [2, 3, 1]));
            testCase.verifyEqual(partStd, permute(allStd(20:30, :, :), [2, 3, 1]));
            testCase.verifyEqual(events, permute(allEvents, [2, 3, 1]));
            testCase.verifyEqual(dates, testCase.Dates(20:30));
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, calls);
            [empty, emptyStd, dates] = testCase.call('Sumatra', 60, testCase.Events(1), ...
                TimeRange = [datetime(1990, 1, 1), datetime(1991, 1, 1)]);
            testCase.verifySize(empty, [0, 15, 4]);
            testCase.verifySize(emptyStd, [0, 15, 4]);
            testCase.verifyEmpty(dates);
        end

        function namesAliasesAndCoordinatesShareCache(testCase)
            expected = testCase.call('Sumatra', 60, testCase.Events(1));
            actual = testCase.call([95.982, 3.295], 60, testCase.Events(1));
            alias = testCase.call('Indian Ocean', 60, NaT(0, 1));
            testCase.verifyEqual(actual, expected);
            testCase.verifyEqual(alias, expected);
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 1);
            testCase.verifyNumElements(dir(fullfile(getenv('GRACEDATA'), 'Seismic', '*.nc')), 1);
        end

        function emptyTimesUseCatalogueForAliasesAndCoordinates(testCase)
            % Catalogue lookup must give the same fits and step functions as explicit dates.
            eqs = {'Indian Ocean', [-72.733, -35.909]};
            [actual, sigma, ~, events] = testCase.call(eqs, 60, NaT(0, 1), SaveData = false);
            [expected, expectedSigma, ~, expectedEvents] = testCase.call( ...
                ["Sumatra", "Chile"], 60, testCase.Events, SaveData = false);
            testCase.verifyEqual(actual, expected, AbsTol = 1e-13);
            testCase.verifyEqual(sigma, expectedSigma, AbsTol = 1e-13);
            testCase.verifyEqual(events, expectedEvents, AbsTol = 1e-13);
        end

        function missingTimesPreserveExplicitOverrides(testCase)
            % Resolve only the NaT entry and retain the explicit override.
            eqs = ["Sumatra", "Chile"];
            times = [NaT, datetime(2010, 2, 28, 8, 0, 0)];
            actual = testCase.call(eqs, 60, times);
            expected = testCase.call(eqs, 60, [testCase.Events(1); datetime(2010, 2, 28)]);
            testCase.verifyEqual(actual, expected);
            testCase.verifyTrue(isfile(testCase.cache('Sumatra-R60-L4')));
            testCase.verifyTrue(isfile(testCase.cache('Chile20100228-R60-L4')));
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 1);
        end

        function unmatchedEpicentresRequireExplicitTimes(testCase)
            % Fail before loading GRACE when a catalogue date is unavailable.
            xy = [121.48, -30.72];
            testCase.verifyError(@() testCase.call(xy, 60, NaT(0, 1)), ...
                'ULMO:resolveEarthquakeSpecs:MissingOriginTime');
            testCase.verifyError(@() testCase.call({'Sumatra', xy}, 60, [testCase.Events(1), NaT]), ...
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
            mkdir(fullfile(getenv('GRACEDATA'), 'Seismic'));
            paths = [testCase.cache('Sumatra-R60-L4'), testCase.cache('Chile-R60-L4')];
            steps = [3, -7; -2, 5];
            errors = [1, 4; 3, 2];
            for iEvent = 1:2
                path = paths(iEvent);
                values = zeros((testCase.L + 1)^2, 1);
                stds = zeros(size(values));
                values([5, 9]) = steps(:, iEvent);
                stds([5, 9]) = errors(:, iEvent);
                writeStepFixture(path, testCase.Events(iEvent), testCase.L, values, stds);
            end

            % The February 2010 solution contains the last two days after the Chile earthquake.
            midpoint = datetime(2010, 2, 15);
            [seis, seisStd, time, events] = testCase.call({'Sumatra', 'Chile'}, 60, testCase.Events, ...
                Quantity = "GRAV", TimeRange = [midpoint, midpoint], SaveData = false);
            testCase.verifyEqual(time, midpoint);
            testCase.verifyEqual(squeeze(events(:, 6, 3:4)), steps.');
            testCase.verifyEqual(squeeze(seis(1, 6, 3:4)), steps(:, 1) + (2/28) * steps(:, 2), AbsTol = 1e-14);
            testCase.verifyEqual(squeeze(seisStd(1, 6, 3:4)), ...
                hypot(errors(:, 1), (2/28) * errors(:, 2)), AbsTol = 1e-14);
        end

        function stepFunctionIncludesExactBoundaries(testCase)
            event = datetime(2004, 12, 26);
            [p, s, ~, a] = testCase.call('Sumatra', 60, event);
            index = find(testCase.Epochs(:, 1) == datetime(2004, 12, 1));
            stepFun = 6/31;
            testCase.verifyEqual(p(index, :, 3:4), stepFun * a(:, :, 3:4), AbsTol = 1e-13);
            testCase.verifyEqual(p(index - 1, :, 3:4), zeros(1, 15, 2));
            testCase.verifyEqual(p(index + 1, :, 3:4), a(:, :, 3:4));
            testCase.verifyEqual(s(index, :, 3:4), stepFun * s(index + 1, :, 3:4), AbsTol = 1e-13);
            [boundary, ~, ~, stepAmp] = testCase.call([121, 20], 60, datetime(2005, 1, 1));
            testCase.verifyEqual(boundary(index, :, 3:4), zeros(1, 15, 2));
            testCase.verifyEqual(boundary(index + 1, :, 3:4), stepAmp(:, :, 3:4));
        end

        function incompleteCacheRegeneratesInPlace(testCase)
            mkdir(fullfile(getenv('GRACEDATA'), 'Seismic'));
            path = testCase.cache('Sumatra-R60-L4');
            writeStepFixture(path, testCase.Events(1), testCase.L, zeros((testCase.L + 1)^2, 1));
            contents = readbytes(path);
            expected = testCase.call('Sumatra', 60, testCase.Events(1), SaveData = false);
            testCase.verifyEqual(readbytes(path), contents);
            actual = testCase.call('Sumatra', 60, testCase.Events(1));
            testCase.verifyEqual(actual, expected, AbsTol = 1e-13);
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.calls, 2);
            testCase.verifyTrue(ulmo.nc.hasVariables(path, ["seismic_step_stokes", "seismic_step_stokes_std"]));
            testCase.verifyGreaterThan(norm(ncread(path, 'seismic_step_stokes')), 0);
            testCase.verifyNumElements(dir(fullfile(getenv('GRACEDATA'), 'Seismic', '*.nc')), 1);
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
            args = {["Sumatra", "Chile"], 60, NaT(0, 1), 'Quantity', "GRAV"};
            [~, ~, ~, steps, relaxs] = testCase.call(args{:}, RelaxationTimescales = years([1, 2]));
            first = testCase.cache('Sumatra_T1-R60-L4');
            second = testCase.cache('Chile_T2-R60-L4');
            savedFirst = readbytes(first);
            savedSecond = readbytes(second);
            ULMO_SEISMIC_FIXTURE.plmt(:, :, 3:4) = 2 * ULMO_SEISMIC_FIXTURE.plmt(:, :, 3:4);
            [~, ~, ~, newSteps, newRelaxs] = testCase.call(args{:}, RelaxationTimescales = years([1, 3]));
            testCase.verifyEqual(newSteps(1, :, :), steps(1, :, :));
            testCase.verifyEqual(newRelaxs(1, :, :), relaxs(1, :, :));
            testCase.verifyNotEqual(newRelaxs(2, :, :), relaxs(2, :, :));
            testCase.verifyEqual(readbytes(first), savedFirst);
            testCase.verifyEqual(readbytes(second), savedSecond);
            testCase.verifyTrue(isfile(testCase.cache('Chile_T3-R60-L4')));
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

        function forcedRefreshAndSaveDisabled(testCase)
            original = testCase.call('Sumatra', 60, testCase.Events(1));
            path = testCase.cache('Sumatra-R60-L4');
            contents = readbytes(path);
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            ULMO_SEISMIC_FIXTURE.plmt(:, :, 3:4) = 2 * ULMO_SEISMIC_FIXTURE.plmt(:, :, 3:4);
            fresh = testCase.call('Sumatra', 60, testCase.Events(1), ForceNew = true, SaveData = false);
            testCase.verifyEqual(fresh(:, :, 3:4), 2 * original(:, :, 3:4), AbsTol = 1e-12);
            testCase.verifyEqual(readbytes(path), contents);
            args = ULMO_SEISMIC_FIXTURE.arguments;
            testCase.verifyFalse(args{find(strcmp(args(1:2:end), 'SaveData')) * 2});
            testCase.verifyTrue(args{find(strcmp(args(1:2:end), 'ForceNew')) * 2});
            testCase.verifyEqual(testCase.call('Sumatra', 60, testCase.Events(1)), original);
            fresh = testCase.call('Sumatra', 60, testCase.Events(1), ForceNew = true);
            testCase.verifyEqual(testCase.call('Sumatra', 60, testCase.Events(1)), fresh);
        end

        function noSaveDoesNotCreateEventOrBasisCache(testCase)
            testCase.call('Sumatra', 60, testCase.Events(1), SaveData = false);
            testCase.verifyFalse(isfolder(fullfile(getenv('GRACEDATA'), 'Seismic')));
            testCase.verifyEmpty(dir(fullfile(testCase.Scratch, 'GLMALPHA', '*.mat')));
            testCase.verifyFalse(isfolder(fullfile(testCase.Scratch, 'SDWCAP')));
        end

        function emptyRangesAndTruncationAreRejected(testCase)
            % Only omission selects the default range or mode count.
            args = {'Sumatra', 60, testCase.Events(1)};
            testCase.verifyError(@() testCase.call(args{:}, TimeRange = datetime.empty), ...
                'MATLAB:validation:IncompatibleSize');
            testCase.verifyError(@() testCase.call(args{:}, FitRange = datetime.empty), ...
                'MATLAB:validation:IncompatibleSize');
            testCase.verifyError(@() testCase.call(args{:}, Truncation = []), ...
                'MATLAB:validation:IncompatibleSize');
        end

        function eventTimesAndRangesRejectSerialDates(testCase)
            % Supply datetimes for event times and both ranges.
            bounds = datenum(testCase.Dates([1, end])); %#ok<DATNM>
            testCase.verifyError(@() testCase.call('Sumatra', 60, bounds(1)), ...
                'MATLAB:validation:UnableToConvert');
            testCase.verifyError(@() testCase.call('Sumatra', 60, NaT(0, 1), TimeRange = bounds), ...
                'MATLAB:validation:UnableToConvert');
            testCase.verifyError(@() testCase.call('Sumatra', 60, NaT(0, 1), FitRange = bounds), ...
                'MATLAB:validation:UnableToConvert');
        end

        function explicitFitRangeAndTruncationReachFit(testCase)
            % Fit a subset of dates and modes while returning every epoch.
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            selected = 10:90;
            fitRange = testCase.Dates(selected([1, end]));
            [~, ~, dates, event] = testCase.call([0, 90], 60, testCase.Events(1), ...
                FitRange = fitRange, Truncation = 2, Quantity = "GRAV", ...
                ForceNew = true, SaveData = false);
            testCase.verifyEqual(dates, testCase.Dates);

            testCase.prepareCapReference();
            basis = seismiccapbasis([0, 90], 60, testCase.L, Truncation = 2, SaveData = false);
            G = basis{1};
            [~, ~, ~, ~, ~, ~, ~, ~, ~, mapping] = addmon(testCase.L);
            values = reshape(ULMO_SEISMIC_FIXTURE.plmt(selected, :, 3:4), numel(selected), []);
            step = ulmo.seismic.slept2seismic(values(:, mapping) * G, ...
                dates(selected), testCase.Events(1), [], TimeBounds = testCase.Epochs(selected, :));
            actual = reshape(event(1, :, 3:4), [], 2);
            testCase.verifyEqual(actual(mapping), G * step.', AbsTol = 1e-23);
        end

        function periodsAcceptConvertibleValues(testCase)
            % Equivalent text and duration vectors must give the same fit.
            args = {[0, 90], 60, testCase.Events(1)};
            expected = testCase.call(args{:}, Periods = days([365, 180]), ForceNew = true, SaveData = false);
            actual = testCase.call(args{:}, Periods = ["8760:00:00", "4320:00:00"], ...
                ForceNew = true, SaveData = false);
            testCase.verifyEqual(actual, expected, AbsTol = 1e-13);
        end

        function periodsRejectNumericYears(testCase)
            % MATLAB cannot convert numeric years or [] to durations.
            for value = {[1, 0.5], []}
                testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Events(1), ...
                    Periods = value{1}), 'MATLAB:validation:UnableToConvert');
            end
        end

        function loveNumberSourceIsFixed(testCase)
            % The source is fixed even for uncached fits.
            testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Events(1), ...
                LoveNumSource = "Wahr", ForceNew = true, SaveData = false), 'MATLAB:TooManyInputs');
        end

        function nondefaultSettingsRequireUncachedMode(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            alternatives = {{'PolynomialDegree', 1}, {'Periods', years([])}, {'Truncation', 3}, ...
                {'FitRange', testCase.Dates([10, end]).'}, {'Deg1Correction', false}, ...
                {'C2030Correction', "TN11e"}};

            for iOption = 1:numel(alternatives)
                args = alternatives{iOption};
                testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Events(1), args{:}), ...
                    'ULMO:grace2seismic:NondefaultCache');
            end

            actual = testCase.call('Sumatra', 60, testCase.Events(1), ...
                PolynomialDegree = 1, Periods = years([]), Truncation = 3, C2030Correction = "TN11e", ...
                ForceNew = true, SaveData = false);
            args = struct(ULMO_SEISMIC_FIXTURE.arguments{:});
            testCase.verifyEqual(args.C2030Correction, "TN11e");
            testCase.verifyTrue(all(isfinite(actual), 'all'));
            testCase.verifyFalse(isfolder(fullfile(getenv('GRACEDATA'), 'Seismic')));
        end

        function eventPairingAndInvalidCells(testCase)
            testCase.verifyError(@() testCase.call({'Sumatra', [1, 2]}, 60, testCase.Events(1)), ...
                'ULMO:grace2seismic:EventCount');
            testCase.verifyError(@() testCase.call('Sumatra', [10, 20], testCase.Events(1)), ...
                'ULMO:grace2seismic:EventCount');
            testCase.verifyError(@() testCase.call({[1; 2]}, 60, testCase.Events(1)), ...
                'ULMO:resolveEarthquakeSpecs:InvalidInput');
            testCase.verifyError(@() testCase.call([1, 100], 60, testCase.Events(1)), ...
                'ULMO:resolveEarthquakeSpecs:InvalidInput');
            testCase.verifyError(@() testCase.call('unknown', 60, testCase.Events(1)), ...
                'ULMO:resolveEarthquakeSpecs:UnknownName');
        end

        function fallbackRootAndProductNormalisation(testCase)
            setenv('GRACEDATA', '');
            ulmo.seismic.grace2seismic({'csr', "RL06", 60}, 'Sumatra', 60, testCase.Events(1), 4, BeQuiet = true);
            testCase.verifyTrue(isfile(fullfile(testCase.Scratch, 'GRACE', 'Seismic', ...
                'GRACE2SEISMIC-CSR0660-Sumatra-R60-L4.nc')));
        end

        function sharedProductValidation(testCase)
            % Epoch discovery supports a subset of the loader's products.
            args = {'Sumatra', 60, testCase.Events(1), testCase.L};

            for product = {{'CSR', 'RL04', 60}, {'CSR mascon', 'RL05', 720}, {'CSR', 'RL06', 90}}
                testCase.verifyError(@() ulmo.seismic.grace2seismic(product{1}, args{:}), ...
                    'ULMO:Epochs:UnsupportedProduct');
            end

        end

        function degreeOneOptionValidation(testCase)
            % Use the same input forms as the GRACE loader.
            args = {'Sumatra', 60, testCase.Events(1)};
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
            args = {{'csr', 'RL06', 60}, 'Sumatra', 60, testCase.Events(1), testCase.L};
            saved = evalc('ulmo.seismic.grace2seismic(args{:});');
            testCase.verifyEqual(ULMO_SEISMIC_FIXTURE.product, testCase.Product);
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
            testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Events(1), ...
                RecomputeDegree1 = 'ice6gd'), 'ULMO:grace2seismic:NondefaultCache');
            testCase.call('Sumatra', 60, testCase.Events(1), RecomputeDegree1 = 'ice6gd', ...
                ForceNew = true, SaveData = false);
            pairs = ULMO_SEISMIC_FIXTURE.arguments;
            forwarded = cell2struct(pairs(2:2:end), pairs(1:2:end), 2);
            testCase.verifyEqual(forwarded.RecomputeDegree1, 'ice6gd');
        end

        function coefficientDatesMustMatchActualWindows(testCase)
            global ULMO_SEISMIC_FIXTURE %#ok<GVMIS>
            ULMO_SEISMIC_FIXTURE.dates(1) = ULMO_SEISMIC_FIXTURE.dates(1) + days(1);
            testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Events(1)), ...
                'ULMO:grace2seismic:Dates');
        end

        function missingGldasCannotReuseUncorrectedCache(testCase)
            testCase.call('Sumatra', 60, testCase.Events(1));
            testCase.verifyError(@() testCase.call('Sumatra', 60, testCase.Events(1), RemoveGLDAS = true), ...
                'ULMO:locateGldasInputPaths:MissingData');
        end

    end

    methods

        function varargout = call(testCase, earthquakes, radius, dates, varargin)
            [varargout{1:nargout}] = ulmo.seismic.grace2seismic(testCase.Product, earthquakes, radius, dates, ...
                testCase.L, 'BeQuiet', true, varargin{:});
        end

        function path = writeGldasCache(testCase, bounds, gldas)
            % Exercise the public reader with surface load on the GRACE schedule.
            folder = fullfile(testCase.Scratch, 'GLDAS', 'NOAH21', 'SH');
            mkdir(folder);
            path = fullfile(folder, sprintf('NOAH21-total-Tgrace-L%d.nc', testCase.L));
            ulmo.nc.writeTimeCoordinate(path, mean(bounds, 2), bounds);
            ulmo.nc.writeShCoordinate(path, testCase.L);
            [~, ~, ~, ~, ~, ~, ~, ~, ~, mapping] = addmon(testCase.L);
            gldas = convertgravity(gldas, 'GRAV', 'SD', EquatorRadius = 6378136.3);
            values = reshape(gldas(:, :, 3:4), size(bounds, 1), []);
            ulmo.nc.writeShmodeVariable(path, 'gldas_load', values(:, mapping).', ...
                LongName = 'water mass per unit area over land from GLDAS', Units = 'kg m-2');
        end

        function prepareCapReference(testCase)
            % Make the cap calculation available for the independent reference.
            copyfile(fullfile(testCase.Root, 'toolbox', '+ulmo', '+seismic', ...
                'private', 'seismiccapbasis.m'), testCase.Scratch);
        end

        function path = cache(~, stem)
            path = fullfile(getenv('GRACEDATA'), 'Seismic', "GRACE2SEISMIC-CSR0660-" + stem + ".nc");
        end

    end

end

function clearfixture()
clear global ULMO_SEISMIC_FIXTURE
end

function modes = outputStokes(field, quantity, outputFormat)
% Undo the layout and the synthetic fixture's degree-dependent unit factors.
if outputFormat == "traditional"
    field = permute(field, [3, 1, 2]);
end
modes = ulmo.sh.shlmcs2shmode(field);
if quantity ~= "GRAV"
    modes = modes / 6378136.3;
end
if quantity == "SD"
    [~, degree] = addmout(max(field(1, :, 1)));
    love = -0.01 * degree;
    modes = modes .* (1 + love) ./ (2 * degree + 1) * (3 / 5517);
end
end

function writeStepFixture(path, origin, L, step, stepStd)
ulmo.nc.writeCoordinate(path, 'origin_time', seconds(origin - datetime(2000, 1, 1)), ...
    'earthquake origin time', 'seconds since 2000-01-01 00:00:00', StandardName = 'time');
ulmo.nc.writeShCoordinate(path, L);
dims = {'sh_mode', 'origin_time'};
ulmo.nc.writeVariable(path, 'seismic_step_stokes', step, Dimensions = dims);
if nargin == 5
    ulmo.nc.writeVariable(path, 'seismic_step_stokes_std', stepStd, Dimensions = dims);
end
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

%% GLDAS2PLMTTEST - Checks the spherical harmonic coefficients of native Noah grids.
% Synthetic monthly fields cover the 1-degree grid from 60°S to the North Pole.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/22, En-Chi Lee (williameclee@gmail.com)

classdef gldas2plmtTest < matlab.unittest.TestCase

    properties (Constant)
        Lon = (-179.5:179.5).'
        Lat = -59.5:89.5
        Dates = datetime(2004, [1; 2], [16; 15], 12, 0, 0)
        Args = {'NOAH21', 2, [], 'TimeStep', [], 'SaveData', false}
    end

    properties
        Files
    end

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root, IncludingSubfolders = true));
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', tmp.Folder));
            source = fullfile(tmp.Folder, 'source');
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('GLDASDATA', source));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('ORIGINALGRACEDATA', tmp.Folder));
            folder = fullfile(source, 'NOAH21');
            mkdir(folder);
            testCase.Files = fullfile(folder, "GLDAS_NOAH10_M.A20040" + (1:2) + ".021.nc4");
            % Each of the six fields contributes 1 kg/m^2 in January and 3 in February.
            writeMonth(testCase.Files(1), testCase.Lon, testCase.Lat, datetime(2004, 1, 1), 1);
            writeMonth(testCase.Files(2), testCase.Lon, testCase.Lat, datetime(2004, 2, 1), 3);
        end

    end

    methods (Test)

        function matchesAnalyticZonalCoefficients(testCase)
            [gldas, time] = ulmo.hydrology.gldas2plmt(testCase.Args{:}, RemoveDegreeZero = false);
            testCase.verifyEqual(time, testCase.Dates);
            testCase.verifySize(gldas, [2, 6, 4]);
            labels = [0, 0; 1, 0; 1, 1; 2, 0; 2, 1; 2, 2];
            testCase.verifyEqual(gldas(:, :, 1:2), repmat(permute(labels, [3, 1, 2]), 2, 1, 1));

            % Integrate the normalised zonal harmonics from sin(-60°) to 1.
            south = sind(-60);
            zonal = [(1 - south) / 2, sqrt(3) * (1 - south^2) / 4, sqrt(5) * (south - south^3) / 4];
            testCase.verifyEqual(gldas(:, [1, 2, 4], 3), [6; 18] * zonal, AbsTol = 5e-10);
            testCase.verifyEqual(gldas(:, [3, 5, 6], 3), zeros(2, 3), AbsTol = 1e-12);
            testCase.verifyEqual(gldas(:, :, 4), zeros(2, 6), AbsTol = 1e-12);
        end

        function correctsLongitudePhaseAndCellWidth(testCase)
            wave = cosd(testCase.Lon) + 2 * sind(testCase.Lon);
            ncwrite(testCase.Files(1), 'SWE_inst', repmat(wave, 1, 150));
            gldas = ulmo.hydrology.gldas2plmt(testCase.Args{:}, Component = "snow");

            % Integral of cos(latitude)^2 over the native latitude range.
            south = -pi / 3;
            integral = pi / 4 - south / 2 - sin(2 * south) / 4;
            halfWidth = pi / 360;
            c11 = sqrt(3) * integral / 4 * sin(halfWidth) / halfWidth;
            testCase.verifyEqual(gldas(1, 3, 3), c11, AbsTol = 1e-8);
            testCase.verifyEqual(gldas(1, 3, 4), 2 * c11, AbsTol = 1e-8);
        end

        function givesMaskedCellsZeroContribution(testCase)
            % Mask the western half of January only, then replace it with zeros.
            name = 'CanopInt_inst';
            ncwrite(testCase.Files(1), name, -9999 * ones(180, 150), [1, 1, 1]);
            args = [testCase.Args, {'Component', 'canopy', 'RemoveDegreeZero', false}];
            masked = ulmo.hydrology.gldas2plmt(args{:});
            ncwrite(testCase.Files(1), name, zeros(180, 150), [1, 1, 1]);
            filled = ulmo.hydrology.gldas2plmt(args{:});
            testCase.verifyEqual(masked, filled);
            testCase.verifyEqual(masked(:, 1, 3), [0.5; 3] * (1 - sind(-60)) / 2, AbsTol = 1e-10);
        end

        function preservesMissingCoefficientsWhenRemovingDegreeZero(testCase)
            % The two components have no common valid cell in January.
            missing = -9999 * ones(180, 150);
            ncwrite(testCase.Files(1), 'CanopInt_inst', missing, [1, 1, 1]);
            ncwrite(testCase.Files(1), 'SWE_inst', missing, [181, 1, 1]);
            [gldas, time] = ulmo.hydrology.gldas2plmt(testCase.Args{:}, RemoveDegreeZero = true);
            retained = ulmo.hydrology.gldas2plmt(testCase.Args{:});
            testCase.verifyEqual(time, testCase.Dates);
            testCase.verifyEqual(gldas(1, :, 1:2), gldas(2, :, 1:2));
            testCase.verifyTrue(all(isnan(gldas(1, :, 3:4)), 'all'));
            testCase.verifyGreaterThan(retained(2, 1, 3), 0);
            testCase.verifyEqual(gldas(2, 1, 3:4), zeros(1, 1, 2));
            retained(2, 1, 3:4) = 0;
            testCase.verifyEqual(gldas, retained);
        end

        function convertsLoadWithRequestedLoveNumbersAndRadius(testCase)
            writeGravityReference(getenv('IFILES'));
            % Include nonzero sine coefficients in the conversion.
            ncwrite(testCase.Files(1), 'SWE_inst', repmat(sind(testCase.Lon), 1, 150));
            args = [testCase.Args, {'RemoveDegreeZero', false}];
            sd = ulmo.hydrology.gldas2plmt(args{:}, Quantity = "SD");
            pot = ulmo.hydrology.gldas2plmt(args{:}, Quantity = "POT");
            radius = 6378136.3;
            grav = ulmo.hydrology.gldas2plmt(args{:}, Quantity = "GRAV", EquatorRadius = radius);
            wahr = ulmo.hydrology.gldas2plmt(args{:}, Quantity = "POT", LoveNumSource = "Wahr");

            % Degree one uses the centre-of-figure value. The fixture sets k2 to -0.25.
            scale = 3 / 5517 * [1, 1.021 / 3, 1.021 / 3, 0.75 / 5, 0.75 / 5, 0.75 / 5];
            testCase.verifyEqual(pot(:, :, 3:4), sd(:, :, 3:4) .* scale, RelTol = 1e-12);
            testCase.verifyEqual(grav(:, :, 3:4), pot(:, :, 3:4) / radius, RelTol = 1e-12);
            testCase.verifyEqual(wahr(:, 4, 3), sd(:, 4, 3) * 3 * (1 - 0.303) / (5517 * 5), RelTol = 1e-12);
            testCase.verifyEqual(grav(:, :, 1:2), sd(:, :, 1:2));
            testCase.verifyEqual(pot(:, :, 1:2), sd(:, :, 1:2));
        end

        function returnsBothLayoutsAndSingletons(testCase)
            [gldas, time] = ulmo.hydrology.gldas2plmt(testCase.Args{:});
            [traditional, dates] = ulmo.hydrology.gldas2plmt(testCase.Args{:}, OutputFormat = "traditional");
            testCase.verifyEqual(traditional, permute(gldas, [2, 3, 1]));
            testCase.verifyEqual(dates, time);
            [one, date] = ulmo.hydrology.gldas2plmt("NOAH21", 2, time([2, 2]), ...
                TimeStep = [], OutputFormat = "traditional", SaveData = false);
            testCase.verifyEqual(one, traditional(:, :, 2));
            testCase.verifyEqual(date, time(2));
        end

        function defaultsToNoahDegree60AndSurfaceLoad(testCase)
            gldas = ulmo.hydrology.gldas2plmt(TimeStep = [], SaveData = false);
            expected = ulmo.hydrology.gldas2plmt(ulmo.hydrology.GLDASProduct.NOAH21, 60, ...
                TimeStep = [], Quantity = "SD", RemoveDegreeZero = false, SaveData = false);
            testCase.verifySize(gldas, [2, 1891, 4]);
            testCase.verifyEqual(gldas, expected);
            testCase.verifyFalse(isfolder(fullfile(getenv('IFILES'), 'GLDAS')));
        end

        function acceptsDegreeLimits(testCase)
            limits = testCase.Dates([1, 1]);
            args = {limits, 'TimeStep', [], 'SaveData', false, 'RemoveDegreeZero', false};
            low = ulmo.hydrology.gldas2plmt("NOAH21", 0, args{:});
            high = ulmo.hydrology.gldas2plmt("NOAH21", 179, args{:});
            testCase.verifySize(low, [1, 1, 4]);
            testCase.verifySize(high, [1, 16290, 4]);
            testCase.verifyEqual(high(:, 1, :), low, AbsTol = 1e-12);
            testCase.verifyTrue(all(isfinite(high), 'all'));
        end

        function rejectsInvalidDegreesAndQuantities(testCase)
            read = @ulmo.hydrology.gldas2plmt;
            testCase.verifyError(@() read("NOAH21", -1), 'MATLAB:validators:mustBeNonnegative');
            testCase.verifyError(@() read("NOAH21", 1.5), 'MATLAB:validators:mustBeInteger');
            testCase.verifyError(@() read("NOAH21", 180), 'MATLAB:validators:mustBeLessThan');
            for quantity = ["load", "geoid", "stokes"]
                testCase.verifyError(@() read(testCase.Args{:}, Quantity = quantity), ...
                    'MATLAB:validators:mustBeMember');
            end
        end

        function rejectsShiftedCellCentres(testCase)
            ncwrite(testCase.Files(1), 'lon', testCase.Lon + 0.5);
            testCase.verifyError(@() ulmo.hydrology.gldas2plmt(testCase.Args{:}), ...
                'ULMO:gldas2plmt:InvalidGrid');
        end

        function cachesAllModesBeforeSelectionAndConversion(testCase)
            writeGravityReference(getenv('IFILES'));
            wave = cosd(testCase.Lon) + 2 * sind(testCase.Lon) + cosd(2 * testCase.Lon) - sind(2 * testCase.Lon);
            ncwrite(testCase.Files(1), 'SWE_inst', repmat(wave, 1, 150));
            [expected, dates] = ulmo.hydrology.gldas2plmt(testCase.Args{:});
            limits = dates([2, 2]);
            [one, date] = ulmo.hydrology.gldas2plmt("NOAH21", 2, limits, TimeStep = [], ...
                Quantity = "GRAV", RemoveDegreeZero = true, BeQuiet = true);
            testCase.verifyEqual(date, dates(2));
            testCase.verifyEqual(one(1, 1, 3), 0);

            folder = fullfile(getenv('IFILES'), 'GLDAS', 'NOAH21');
            file = fullfile(folder, 'SH', 'NOAH21-total-L2.nc');
            info = ncinfo(file, 'gldas_load');
            testCase.verifyEqual({info.Dimensions.Name}, {'sh_mode', 'time'});
            testCase.verifyEqual(info.Size, [9, 2]);
            testCase.verifyEqual(info.Datatype, 'double');
            testCase.verifyEqual(info.ChunkSize, [9, 1]);
            testCase.verifyEqual(info.DeflateLevel, 4);
            testCase.verifyTrue(info.Shuffle);
            testCase.verifyTrue(isnan(info.FillValue));
            testCase.verifyEqual(ncreadatt(file, 'gldas_load', 'coordinates'), 'sh_degree sh_order');
            testCase.verifyEqual(ncreadatt(file, 'gldas_load', 'units'), 'kg m-2');
            testCase.verifyEqual(ncreadatt(file, 'gldas_load', 'cell_methods'), 'time: mean');
            testCase.verifyEqual(ncreadatt(file, 'time', 'bounds'), 'time_bounds');
            bounds = [datetime(2004, 1:2, 1); datetime(2004, 2:3, 1)];
            testCase.verifyEqual(ncread(file, 'time_bounds'), seconds(bounds - datetime(2000, 1, 1)));
            testCase.verifyEqual(ncread(file, 'max_sh_degree'), int32(2));
            testCase.verifyEqual(ncread(file, 'sh_mode'), int32((1:9).'));
            testCase.verifyEqual(ncread(file, 'sh_degree'), int32([0; 1; 1; 1; 2; 2; 2; 2; 2]));
            testCase.verifyEqual(ncread(file, 'sh_order'), int32([0; -1; 0; 1; -2; -1; 0; 1; 2]));
            % C00, C11, C10, S11, C22, C21, C20, S21, S22.
            packed = [expected(:, [1, 3, 2], 3), expected(:, 3, 4), ...
                expected(:, [6, 5, 4], 3), expected(:, [5, 6], 4)];
            testCase.verifyEqual(ncread(file, 'gldas_load'), packed.');
            created = ncreadatt(file, '/', 'date_created');

            movefile(getenv('GLDASDATA'), fullfile(getenv('IFILES'), 'offline'));
            [~, ~, gridTime] = ulmo.hydrology.gldas2lonlatt(TimeStep = "midmonth", BeQuiet = true);
            testCase.verifyEqual(gridTime, testCase.Dates);
            % Only the coefficient file remains available.
            movefile(fullfile(folder, 'NOAH21-total.nc'), fullfile(folder, 'offline.nc'));
            args = {'TimeStep', 'midmonth', 'BeQuiet', true};
            [cached, time] = ulmo.hydrology.gldas2plmt("NOAH21", 2, args{:}, ...
                OutputFormat = "traditional", SaveData = false);
            testCase.verifyEqual(cached, permute(expected, [2, 3, 1]));
            testCase.verifyEqual(time, gridTime);
            serialLimits = datenum(limits); %#ok<DATNM>
            [subset, time] = ulmo.hydrology.gldas2plmt("NOAH21", 2, serialLimits, ...
                args{:}, Quantity = "GRAV", RemoveDegreeZero = true);
            testCase.verifyEqual(subset, one);
            testCase.verifyEqual(time, date);
            [empty, time] = ulmo.hydrology.gldas2plmt("NOAH21", 2, datetime(2003, 1, [1, 2]), args{:});
            testCase.verifySize(empty, [0, 6, 4]);
            testCase.verifySize(time, [0, 1]);
            testCase.verifyEqual(ncreadatt(file, '/', 'date_created'), created);
        end

        function preservesAvailableModesWhenDegreeZeroIsMissing(testCase)
            % Reading a complete triangle requires only the timestamps and load.
            folder = fullfile(getenv('IFILES'), 'GLDAS', 'NOAH21', 'SH');
            mkdir(folder);
            file = fullfile(folder, 'NOAH21-total-L2.nc');
            ulmo.nc.writeTimeCoordinate(file, testCase.Dates);
            nccreate(file, 'gldas_load', Dimensions = {'sh_mode', 9, 'time', 2});
            ncwrite(file, 'gldas_load', [nan(9, 1), [NaN; (2:9).']]);
            movefile(getenv('GLDASDATA'), fullfile(getenv('IFILES'), 'offline'));

            [gldas, time] = ulmo.hydrology.gldas2plmt(testCase.Args{:}, BeQuiet = true);
            testCase.verifyEqual(time, testCase.Dates);
            testCase.verifyTrue(all(isnan(gldas(1, :, 3:4)), 'all'));
            testCase.verifyEqual(gldas(1, :, 1:2), gldas(2, :, 1:2));
            testCase.verifyEqual(gldas(2, :, 3), [NaN, 3, 2, 7, 6, 5]);
            testCase.verifyEqual(gldas(2, :, 4), [0, 0, 4, 0, 8, 9]);

            % Missing C00 must not leave the other modes in surface load units.
            writeGravityReference(getenv('IFILES'));
            radius = 6378136.3;
            stokes = ulmo.hydrology.gldas2plmt(testCase.Args{:}, Quantity = "GRAV", ...
                EquatorRadius = radius, BeQuiet = true);
            testCase.verifyTrue(all(isnan(stokes(1, :, 3:4)), 'all'));
            testCase.verifyTrue(isnan(stokes(2, 1, 3)));
            scale = 3 * (1 - 0.25) / (5517 * 5 * radius);
            testCase.verifyEqual(stokes(2, 6, 4), 9 * scale, RelTol = 1e-12);
        end

        function identifiesNoahSourcesInBothCaches(testCase)
            % Check the saved attributes independently of the component resolver.
            soil = "SoilMoi0_10cm_inst SoilMoi10_40cm_inst SoilMoi40_100cm_inst SoilMoi100_200cm_inst";
            components = ["soil", "canopy", "snow", "total"];
            sources = [soil, "CanopInt_inst", "SWE_inst", soil + " CanopInt_inst SWE_inst"];
            comments = ["Sum of soil moisture in the four layers from the surface to 2 m depth.", ...
                "Water stored in the vegetation canopy.", "Snow water equivalent.", ...
                "Sum of soil moisture in the upper 2 m, canopy water storage and snow water equivalent. " + ...
                "This sum excludes groundwater and surface water storage."];
            folder = fullfile(getenv('IFILES'), 'GLDAS', 'NOAH21');
            for iComponent = 1:numel(components)
                component = components(iComponent);
                ulmo.hydrology.gldas2plmt("NOAH21", 2, TimeStep = [], Component = component, BeQuiet = true);
                stem = "NOAH21-" + component;
                for file = [fullfile(folder, stem + ".nc"), fullfile(folder, 'SH', stem + "-L2.nc")]
                    testCase.verifyEqual(ncreadatt(file, '/', 'product'), 'NOAH21');
                    testCase.verifyEqual(ncreadatt(file, '/', 'component'), char(component));
                    testCase.verifyEqual(ncreadatt(file, 'gldas_load', 'long_name'), ...
                        'water mass per unit area over land from GLDAS');
                    testCase.verifyEqual(ncreadatt(file, 'gldas_load', 'units'), 'kg m-2');
                    testCase.verifyEqual(ncreadatt(file, 'gldas_load', 'source_variables'), char(sources(iComponent)));
                    testCase.verifyEqual(ncreadatt(file, 'gldas_load', 'comment'), char(comments(iComponent)));
                end
            end
        end

        function separatesHarmonicFilesByScheduleComponentAndDegree(testCase)
            folder = fullfile(getenv('IFILES'), 'GLDAS', 'NOAH21', 'SH');
            args = {'TimeStep', 30, 'BeQuiet', true};
            linear = ulmo.hydrology.gldas2plmt("NOAH21", 0, args{:});
            file = fullfile(folder, 'NOAH21-total-T2592000s_linear-L0.nc');
            info = ncinfo(file);
            testCase.verifyFalse(ismember('time_bounds', {info.Variables.Name}));
            info = ncinfo(file, 'gldas_load');
            testCase.verifyFalse(ismember('cell_methods', {info.Attributes.Name}));
            testCase.verifyEqual(ulmo.hydrology.gldas2plmt("NOAH21", 0, ...
                TimeStep = hours(720), BeQuiet = true), linear);

            meanArgs = [args, {'Interpolation', 'mean'}];
            means = ulmo.hydrology.gldas2plmt("NOAH21", 0, meanArgs{:});
            testCase.verifyTrue(isfile(fullfile(folder, 'NOAH21-total-T2592000s_mean-L0.nc')));
            soil = ulmo.hydrology.gldas2plmt("NOAH21", 0, meanArgs{:}, Component = "soil");
            testCase.verifyTrue(isfile(fullfile(folder, 'NOAH21-soil-T2592000s_mean-L0.nc')));
            testCase.verifyEqual(soil(:, 1, 3), means(:, 1, 3) * 4 / 6, AbsTol = 1e-12);
            higher = ulmo.hydrology.gldas2plmt("NOAH21", 2, meanArgs{:});
            testCase.verifyTrue(isfile(fullfile(folder, 'NOAH21-total-T2592000s_mean-L2.nc')));
            testCase.verifyEqual(higher(:, 1, :), means, AbsTol = 1e-12);
        end

        function alignsFixedStepsWithGridMidpoints(testCase)
            march = fullfile(fileparts(testCase.Files(1)), 'GLDAS_NOAH10_M.A200403.021.nc4');
            writeMonth(march, testCase.Lon, testCase.Lat, datetime(2004, 3, 1), 5);
            for method = ["linear", "mean"]
                if method == "linear"
                    % The second sample is one day after the February midpoint.
                    expectedTime = testCase.Dates(1) + days([0; 31]);
                    expectedLoad = 18 + (30 - 18) / 30;
                else
                    % The second epoch starts at noon on 16 February.
                    expectedTime = testCase.Dates(1) + days([15.5; 46.5]);
                    expectedLoad = (13.5 * 18 + 17.5 * 30) / 31;
                end
                args = {'Interpolation', method, 'BeQuiet', true};
                [grid, ~, gridTime] = ulmo.hydrology.gldas2lonlatt(args{:}, TimeStep = 31);
                [coeffs, time] = ulmo.hydrology.gldas2plmt("NOAH21", 2, args{:}, TimeStep = days(31));
                testCase.verifyEqual(gridTime, expectedTime);
                testCase.verifyEqual(time, gridTime);
                testCase.verifyEqual(grid(1, 1, 2), expectedLoad, AbsTol = 1e-12);
                testCase.verifyEqual(coeffs(2, 1, 3), expectedLoad * (1 - sind(-60)) / 2, AbsTol = 5e-10);

                limits = expectedTime([2, 2]);
                [~, ~, gridTime] = ulmo.hydrology.gldas2lonlatt("NOAH21", limits, args{:}, TimeStep = 31);
                [cached, time] = ulmo.hydrology.gldas2plmt("NOAH21", 2, limits, args{:}, TimeStep = 31);
                testCase.verifyEqual(gridTime, expectedTime(2));
                testCase.verifyEqual(time, gridTime);
                testCase.verifyEqual(cached, coeffs(2, :, :));
            end
        end

        function preservesGraceGapsAndBoundsOnReload(testCase)
            reference = fullfile(getenv('ORIGINALGRACEDATA'), 'RL06', 'CSR');
            mkdir(reference);
            % The synthetic February window starts on 30 January. March has no GLDAS data.
            writelines("GRCOF2 0 0 0 0 0 0 20040101.0000 20040130.0000 0", fullfile(reference, 'GSM-2_1_BA01_0600'));
            writelines("GRCOF2 0 0 0 0 0 0 20040301.0000 20040401.0000 0", fullfile(reference, 'GSM-2_2_BA01_0600'));
            [grid, ~, dates, ~, ~, bounds] = ulmo.hydrology.gldas2lonlatt(BeQuiet = true);
            edges = datetime(2004, [1; 1; 3; 4], [1; 30; 1; 1]);
            testCase.verifyEqual(bounds, [edges(1:3), edges(2:4)]);
            testCase.verifyEqual(dates, mean(bounds, 2));
            testCase.verifyEqual(grid(1, 1, 2), (2 * 6 + 29 * 18) / 31, AbsTol = 1e-12);
            testCase.verifyTrue(all(isnan(grid(:, :, 3)), 'all'));
            movefile(reference, [reference, '-offline']);
            movefile(getenv('GLDASDATA'), fullfile(getenv('IFILES'), 'offline'));
            [fresh, time] = ulmo.hydrology.gldas2plmt(BeQuiet = true);
            testCase.verifyEqual(time, dates);
            testCase.verifySize(fresh, [3, 1891, 4]);
            folder = fullfile(getenv('IFILES'), 'GLDAS', 'NOAH21');
            file = fullfile(folder, 'SH', 'NOAH21-total-Tgrace-L60.nc');
            testCase.verifyEqual(ncread(file, 'time_bounds'), seconds(bounds - datetime(2000, 1, 1)).');
            movefile(fullfile(folder, 'NOAH21-total-Tgrace.nc'), fullfile(folder, 'offline.nc'));
            [cached, time] = ulmo.hydrology.gldas2plmt(TimeStep = "grace", BeQuiet = true);
            testCase.verifyEqual(cached, fresh);
            testCase.verifyEqual(time, dates);
            testCase.verifyTrue(all(isfinite(cached(2, :, 3:4)), 'all'));
            testCase.verifyTrue(all(isnan(cached(3, :, 3:4)), 'all'));
            testCase.verifyEqual(cached(3, :, 1:2), cached(1, :, 1:2));
            gap = ulmo.hydrology.gldas2plmt("NOAH21", 60, dates([3, 3]), ...
                RemoveDegreeZero = true, SaveData = false, BeQuiet = true);
            testCase.verifyEqual(gap, fresh(3, :, :));
        end

        function refreshesBothCachesOnlyWhenSaving(testCase)
            args = {'NOAH21', 2, [], 'TimeStep', [], 'BeQuiet', true};
            original = ulmo.hydrology.gldas2plmt(args{:});
            ncwrite(testCase.Files(1), 'SWE_inst', 10 * ones(360, 150));
            fresh = ulmo.hydrology.gldas2plmt(args{:}, ForceNew = true, SaveData = false);
            testCase.verifyNotEqual(fresh, original);
            testCase.verifyEqual(ulmo.hydrology.gldas2plmt(args{:}), original);
            grid = ulmo.hydrology.gldas2lonlatt(TimeStep = [], BeQuiet = true);
            testCase.verifyEqual(grid(1), 6);
            testCase.verifyEqual(ulmo.hydrology.gldas2plmt(args{:}, ForceNew = true), fresh);
            testCase.verifyEqual(ulmo.hydrology.gldas2plmt(args{:}, SaveData = false), fresh);
            grid = ulmo.hydrology.gldas2lonlatt(TimeStep = [], BeQuiet = true);
            testCase.verifyEqual(grid(1), 15);
        end

        function rebuildsIncompleteHarmonicCacheFromGrids(testCase)
            args = {'NOAH21', 2, [], 'TimeStep', [], 'BeQuiet', true};
            original = ulmo.hydrology.gldas2plmt(args{:});
            file = fullfile(getenv('IFILES'), 'GLDAS', 'NOAH21', 'SH', 'NOAH21-total-L2.nc');
            movefile(getenv('GLDASDATA'), fullfile(getenv('IFILES'), 'offline'));
            movefile(file, [file, '.original']);
            nccreate(file, 'gldas_load', Format = 'netcdf4');
            ncwrite(file, 'gldas_load', 0);
            testCase.verifyEqual(ulmo.hydrology.gldas2plmt(args{:}, SaveData = false), original);
            testCase.verifyEqual(ncread(file, 'gldas_load'), 0);
            testCase.verifyEqual(ulmo.hydrology.gldas2plmt(args{:}), original);
            testCase.verifySize(ncread(file, 'gldas_load'), [9, 2]);
        end

    end

end

function writeMonth(file, lon, lat, monthStart, value)
nccreate(file, 'lon', Dimensions = {'lon', numel(lon)}, Format = 'netcdf4');
ncwrite(file, 'lon', lon);
nccreate(file, 'lat', Dimensions = {'lat', numel(lat)});
ncwrite(file, 'lat', lat.');
nccreate(file, 'time', Dimensions = {'time', 1});
ncwriteatt(file, 'time', 'units', 'days since 2000-01-01 00:00:00');
ncwriteatt(file, 'time', 'bounds', 'time_bnds');
nccreate(file, 'time_bnds', Dimensions = {'bnds', 2, 'time', 1});
offsets = days([monthStart; monthStart + calmonths(1)] - datetime(2000, 1, 1));
ncwrite(file, 'time', offsets(1));
ncwrite(file, 'time_bnds', offsets);
fields = ["SoilMoi0_10cm_inst", "SoilMoi10_40cm_inst", "SoilMoi40_100cm_inst", ...
    "SoilMoi100_200cm_inst", "CanopInt_inst", "SWE_inst"];
for name = fields
    nccreate(file, name, Dimensions = {'lon', numel(lon), 'lat', numel(lat), 'time', 1}, ...
        Datatype = 'single', FillValue = single(-9999));
    ncwriteatt(file, name, 'units', 'kg m-2');
    ncwrite(file, name, value * ones(numel(lon), numel(lat), 'single'));
end
end

function writeGravityReference(folder)
constants = fullfile(folder, 'EARTHMODELS', 'CONSTANTS');
mkdir(constants);
Earth = struct('GM_EGM96', 3.986004415e14, 'a_EGM96', 6378136.3);
save(fullfile(constants, 'Earth.mat'), 'Earth');
mkdir(fullfile(folder, 'LOVENUMS'));
loadinggravitationalpotential = [0; 0.021; -0.25];
save(fullfile(folder, 'LOVENUMS', 'lovenumbers-ISSM.mat'), 'loadinggravitationalpotential');
end

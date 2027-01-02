%% ESM2PLMTTEST - Tests native and resampled ESM fields and their caches.
% Synthetic fields exercise boundary selection, missing-data rejection and
% physical unit conversion independently of the downloaded ESM samples.
%
% Created by
%   2026/10/31, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

classdef esm2plmtTest < matlab.unittest.TestCase

    properties
        Scratch
        RawFolder
        Start = datetime(2003, 1, 1)
    end

    methods (TestMethodSetup)

        function setup(testCase)
            fixtures = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fixtures));
            testCase.Scratch = tempname;
            mkdir(testCase.Scratch);
            testCase.addTeardown(@() rmdir(testCase.Scratch, 's'));
            original = getenv('IFILES');
            testCase.addTeardown(@() setenv('IFILES', original));
            setenv('IFILES', testCase.Scratch);
            testCase.RawFolder = fullfile(testCase.Scratch, 'external-source', 'H');
            mkdir(testCase.RawFolder);
            mkdir(fileparts(testCase.inputpath()));
            mkdir(fullfile(testCase.Scratch, 'EARTHMODELS', 'CONSTANTS'));
            Earth = struct('GM_EGM96', 3.986004415e14, 'a_EGM96', 6378136.3);
            save(fullfile(testCase.Scratch, 'EARTHMODELS', 'CONSTANTS', 'Earth.mat'), 'Earth');
            mkdir(fullfile(testCase.Scratch, 'LOVENUMS'));
            loadinggravitationalpotential = zeros(181, 1);
            save(fullfile(testCase.Scratch, 'LOVENUMS', 'lovenumbers-ISSM.mat'), ...
                'loadinggravitationalpotential');
        end

    end

    methods (Test)

        function importerUsesExternalFolderAndNetCDF(testCase)
            % The six-hour record has signed modes and timestamps without epoch bounds.
            testCase.fixture(0, 1);
            testCase.fixture(1, 2);
            testCase.prepare();
            path = testCase.inputpath();
            info = ncinfo(path);
            testCase.verifyEqual(sort(string({info.Dimensions.Name})), ["sh_mode", "time"]);
            testCase.verifyEqual(sort(string({info.Variables.Name})), ...
                sort(["time", "sh_mode", "sh_degree", "sh_order", "max_sh_degree", ...
                "esm_stokes", "equator_radius"]));
            testCase.verifyEqual(ulmo.nc.readTimeCoordinate(path), testCase.Start + hours([0; 6]));
            testCase.verifyEqual(ncread(path, 'sh_mode'), int32((1:9)'));
            testCase.verifyEqual(ncread(path, 'sh_degree'), int32([0; 1; 1; 1; 2; 2; 2; 2; 2]));
            testCase.verifyEqual(ncread(path, 'sh_order'), int32([0; -1; 0; 1; -2; -1; 0; 1; 2]));
            testCase.verifyEqual(ncread(path, 'max_sh_degree'), int32(2));
            testCase.verifyEqual(ncread(path, 'equator_radius'), 6378137);
            testCase.verifyEqual(ncreadatt(path, 'equator_radius', 'units'), 'm');
            testCase.verifyNotEmpty(ncreadatt(path, '/', 'date_created'));

            field = ncinfo(path, 'esm_stokes');
            testCase.verifyEqual({field.Dimensions.Name}, {'sh_mode', 'time'});
            testCase.verifyEqual(field.Size, [9, 2]);
            testCase.verifyEqual(field.Datatype, 'double');
            testCase.verifyEqual(field.DeflateLevel, 4);
            testCase.verifyTrue(field.Shuffle);
            testCase.verifyEqual(ncreadatt(path, 'esm_stokes', 'units'), '1');
            testCase.verifyEqual(ncreadatt(path, 'esm_stokes', 'long_name'), 'ESAESM2 Stokes coefficients');
            testCase.verifyEqual(ncreadatt(path, 'esm_stokes', 'coordinates'), 'sh_degree sh_order');
            testCase.verifyFalse(ismember('cell_methods', {field.Attributes.Name}));
            % Check signed order independently of the shared layout conversions.
            expected = [1; 3; 2; 1; 6; 5; 4; 1; 2] * [1, 2] * 1e-10;
            testCase.verifyEqual(ncread(path, 'esm_stokes'), expected, 'RelTol', 1e-14);
        end

        function importerWritesAcrossBatchBoundary(testCase)
            % The final sample occupies its own batch after 32 complete columns.
            for iTime = 1:33
                testCase.fixture(iTime - 1, iTime);
            end
            testCase.prepare();
            path = testCase.inputpath();
            testCase.verifyEqual(ulmo.nc.readTimeCoordinate(path), testCase.Start + hours(6 * (0:32)'));
            expected = [1; 3; 2; 1; 6; 5; 4; 1; 2] * (1:33) * 1e-10;
            testCase.verifyEqual(ncread(path, 'esm_stokes'), expected, 'RelTol', 1e-14);
            selected = ulmo.nc.readShmodeVariable(path, "esm_stokes", TimeSlice = [32, 2], Lmax = 1);
            testCase.verifyEqual(selected, expected(1:4, 32:33), 'RelTol', 1e-14);
        end

        function importerRejectsIncompleteFirstTriangle(testCase)
            % The first sample determines the degree and the number of modes.
            file = testCase.fixture(0, 1);
            testCase.rewrite(file, 'gfc 2 2', 'gfc 3 2');
            testCase.verifyError(@() testCase.prepare(), 'ULMO:importEsm:InvalidCoefficients');
            testCase.verifyFalse(isfile(testCase.inputpath()));
        end

        function importerRejectsNonzeroZonalSine(testCase)
            % Signed-order packing would otherwise discard the invalid entry.
            file = testCase.fixture(0, 1);
            testCase.rewrite(file, sprintf('gfc 0 0 %.15e %.15e', 1e-10, 0), 'gfc 0 0 1e-10 2e-10');
            testCase.verifyError(@() testCase.prepare(), 'ULMO:importEsm:InvalidCoefficients');
            testCase.verifyFalse(isfile(testCase.inputpath()));
        end

        function readerUsesPreparedFileWithoutGfcFiles(testCase)
            testCase.fixture(0, 1);
            testCase.fixture(1, 2);
            testCase.prepare();
            path = testCase.inputpath();
            rmdir(testCase.RawFolder, 's');
            testCase.verifyEqual(nargout(@ulmo.esm.esm2plmt), 2);
            [p, d] = ulmo.esm.esm2plmt('H', 'Quantity', 'GRAV');
            testCase.verifyEqual(p, ulmo.nc.readShmodeVariable(path, "esm_stokes", ...
                ShFormat = "lmcs", DimensionOrder = "timefirst"));
            testCase.verifyEqual(d, ulmo.nc.readTimeCoordinate(path));
        end

        function readerNeverImportsGfcFiles(testCase)
            testCase.fixture(0, 2);
            testCase.verifyError(@() ulmo.esm.esm2plmt('H', 'Quantity', 'GRAV'), 'ULMO:esm2plmt:MissingPreparedData');
            testCase.verifyFalse(isfile(testCase.inputpath()));
        end

        function rejectsHyphenBeforeComponent(testCase)
            % The separator before the component must be an underscore.
            testCase.fixture(0, 1);
            testCase.prepare();
            folder = fileparts(testCase.inputpath());
            movefile(testCase.inputpath(), fullfile(folder, 'ESAESM2-H.nc'));
            testCase.verifyError(@() ulmo.esm.esm2plmt('H', 'Quantity', 'GRAV'), 'ULMO:esm2plmt:MissingPreparedData');
        end

        function unsetDataRootUsesCurrentFolder(testCase)
            % The loader resolves both prepared data and caches relative to the current folder.
            testCase.Start = datetime(2003, 1, 16, 12, 0, 0);
            testCase.fixture(0, 2);
            testCase.prepare();
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(testCase.Scratch));
            setenv('IFILES', '');
            [native, time] = ulmo.esm.esm2plmt("H", Quantity="GRAV");
            testCase.verifyEqual(time, testCase.Start);
            testCase.verifyEqual(native(1, 1, 3), 2e-10);
            testCase.verifyEqual(ulmo.esm.esm2plmt("H", [], "midmonth", Quantity="GRAV"), native);
            testCase.verifyTrue(isfile(testCase.cachepath()));
            delete(testCase.inputpath());
            testCase.verifyEqual(ulmo.esm.esm2plmt("H", [], "midmonth", Quantity="GRAV"), native);
            testCase.verifyError(@() ulmo.esm.esm2plmt('O'), 'ULMO:esm2plmt:MissingPreparedData');
        end

        function importerRequiresConfiguredRoot(testCase)
            setenv('IFILES', '');
            testCase.verifyError(@() ulmo.esm.importEsm(testCase.RawFolder, 'H'), 'ULMO:importEsm:MissingDataRoot');
        end

        function requiresComponent(testCase)
            testCase.verifyError(@() ulmo.esm.esm2plmt(), 'MATLAB:minrhs');
        end

        function componentAndDefaultOptions(testCase)
            testCase.fixture(0, 2);
            testCase.prepare();
            copyfile(testCase.inputpath(), fullfile(fileparts(testCase.inputpath()), 'ESAESM2_O.nc'));
            default = ulmo.esm.esm2plmt('O');
            explicit = ulmo.esm.esm2plmt("O", [], "", "Quantity", "SD");
            testCase.verifyEqual(default, explicit);
            [p, d] = ulmo.esm.esm2plmt('O', [], '', 'Quantity', 'GRAV', 'OutputFormat', 'traditional');
            testCase.verifyEqual(p(1, 3), 2e-10);
            testCase.verifyEqual(d, testCase.Start);
        end

        function componentBeforeTimeRangeIsPositional(testCase)
            % O and S are also prefixes of OutputFormat and SaveData.
            testCase.fixture(0, 2);
            testCase.fixture(1, 3);
            testCase.prepare();
            folder = fileparts(testCase.inputpath());
            timeRange = testCase.Start + hours([0, 3]);

            for comp = ["O", "S"]
                copyfile(testCase.inputpath(), fullfile(folder, "ESAESM2_" + comp + ".nc"));
                [esm, time] = ulmo.esm.esm2plmt(comp, timeRange, Quantity="GRAV");
                testCase.verifyEqual(time, testCase.Start);
                testCase.verifyEqual(esm(1, 1, 3), 2e-10);
            end
        end

        function inclusiveRawSelectionAtNativeDegree(testCase)
            for k = 0:4
                testCase.fixture(k, k + 1);
            end

            testCase.prepare();
            range = testCase.Start + hours([6, 18]);
            [p, dates] = ulmo.esm.esm2plmt('H', range, '', 'Quantity', 'GRAV', 'Loutput', 2);
            testCase.verifySize(p, [3, 6, 4]);
            testCase.verifyEqual(p(:, 1, 3), [2; 3; 4] * 1e-10, 'RelTol', 1e-14);
            testCase.verifyEqual(p(:, 6, 3), [12; 18; 24] * 1e-10, 'RelTol', 1e-14);
            testCase.verifyEqual(dates, testCase.Start + hours([6; 12; 18]));
            testCase.verifyEqual(ncinfo(testCase.inputpath(), 'esm_stokes').Size, [9, 5]);
        end

        function nativeReadsTimeFirstAndOnlyRequestedSlab(testCase)
            dates = datetime(2003, 1, 1) + hours((0:9)' * 6);
            path = fullfile(fileparts(testCase.inputpath()), 'ESAESM2_O.nc');
            modes = reshape(1:90, 9, 10);
            ulmo.nc.writeTimeCoordinate(path, dates);
            ulmo.nc.writeShCoordinate(path, 2);
            ulmo.nc.writeShmodeVariable(path, "esm_stokes", modes);
            ulmo.nc.writeVariable(path, "equator_radius", 6378137);
            reads = recordNcReads(testCase);
            [p, d] = ulmo.esm.esm2plmt('O', dates([3, 4]), '', 'Quantity', 'GRAV', 'Loutput', 1);
            testCase.verifyEqual(p(:, :, 3), modes([1, 3, 2], 3:4).');
            testCase.verifyEqual(p(:, :, 4), [zeros(2, 2), modes(4, 3:4).']);
            testCase.verifyEqual(d, dates(3:4));
            reads.verifySlab('esm_stokes', [1, 3], [4, 2]);
            testCase.verifyEqual(reads.names(), ["time", "equator_radius", "esm_stokes"]);
        end

        function defaultsToDegree180(testCase)
            % Exercise the complete six-hour product bandwidth with a single sample.
            path = testCase.inputpath();
            ulmo.nc.writeTimeCoordinate(path, datetime(2003, 1, 16, 12, 0, 0));
            ulmo.nc.writeShCoordinate(path, 180);
            ulmo.nc.writeShmodeVariable(path, "esm_stokes", (1:181^2)');
            ulmo.nc.writeVariable(path, "equator_radius", 6378137);
            native = ulmo.esm.esm2plmt("H", Quantity="GRAV");
            testCase.verifySize(native, [1, 16471, 4]);
            testCase.verifyEqual(native(1, end, 4), 181^2);
            testCase.verifyEqual(ulmo.esm.esm2plmt("H", Quantity="GRAV", Loutput=180), native);
            testCase.verifyEqual(ulmo.esm.esm2plmt("H", [], "midmonth", Quantity="GRAV"), native);
            delete(path);
            testCase.verifyEqual(ulmo.esm.esm2plmt("H", [], "midmonth", Quantity="GRAV"), native);
        end

        function excessiveDegreeSkipsDataReads(testCase)
            % Invalid degrees must fail before reading native data or generating a cache.
            path = fullfile(fileparts(testCase.inputpath()), 'ESAESM2_O.nc');
            ulmo.nc.writeTimeCoordinate(path, datetime(2003, 1, 1));
            ulmo.nc.writeShCoordinate(path, 1);
            ulmo.nc.writeShmodeVariable(path, "esm_stokes", ones(4, 1));
            reads = recordNcReads(testCase);
            testCase.verifyError(@() ulmo.esm.esm2plmt("O", Quantity="GRAV"), 'ULMO:esm2plmt:InvalidPreparedData');
            ulmo.nc.writeVariable(path, "equator_radius", 6378137);
            testCase.verifyError(@() ulmo.esm.esm2plmt("O", Loutput=181), 'MATLAB:validators:mustBeLessThanOrEqual');
            testCase.verifyError(@() ulmo.esm.esm2plmt("O", [], "GRACE", Loutput=181), ...
                'MATLAB:validators:mustBeLessThanOrEqual');
            testCase.verifyEmpty(reads.names());
        end

        function rejectsInvalidDegreeBeforeFileLookup(testCase)
            % Argument validation applies even when the prepared file is absent.
            read = @(degree) ulmo.esm.esm2plmt("H", Loutput=degree);
            testCase.verifyError(@() read(-1), 'MATLAB:validators:mustBeNonnegative');
            testCase.verifyError(@() read(1.5), 'MATLAB:validators:mustBeInteger');
            testCase.verifyError(@() read(181), 'MATLAB:validators:mustBeLessThanOrEqual');
            testCase.verifyError(@() read([]), 'MATLAB:validation:IncompatibleSize');
        end

        function cacheHitReadsOnlySelectedEpochAndDegree(testCase)
            dates = [datetime(2003, 1, 16, 12, 0, 0); datetime(2003, 2, 15); datetime(2003, 3, 16, 12, 0, 0)];
            modes = reshape(1:27, 9, 3);
            path = fullfile(fileparts(testCase.inputpath()), 'ESAESM2_O-Tmidmonth.nc');
            ulmo.nc.writeTimeCoordinate(path, dates);
            ulmo.nc.writeShCoordinate(path, 2);
            ulmo.nc.writeShmodeVariable(path, "esm_stokes", modes);
            ulmo.nc.writeVariable(path, "equator_radius", 6378137);
            reads = recordNcReads(testCase);
            [p, d] = ulmo.esm.esm2plmt('O', [datetime(2003, 2, 1), datetime(2003, 2, 28)], ...
                'midmonth', 'Quantity', 'GRAV', 'Loutput', 1);
            testCase.verifyEqual(p(:, :, 3), modes([1, 3, 2], 2).');
            testCase.verifyEqual(p(:, :, 4), [0, 0, modes(4, 2)]);
            testCase.verifyEqual(d, dates(2));
            reads.verifySlab('esm_stokes', [1, 2], [4, 1]);
            testCase.verifyEqual(reads.names(), ["time", "equator_radius", "esm_stokes"]);
        end

        function cachedConversionUsesStoredRadiusWithoutSource(testCase)
            % An existing monthly cache supplies the selected epoch and its reference radius.
            path = testCase.cachepath();
            time = [datetime(2003, 1, 16, 12, 0, 0); datetime(2003, 2, 15)];
            ulmo.nc.writeTimeCoordinate(path, time);
            ulmo.nc.writeShCoordinate(path, 2);
            ulmo.nc.writeShmodeVariable(path, "esm_stokes", (1:9)' * [1, 2] * 1e-10);
            ulmo.nc.writeVariable(path, "equator_radius", 6378000);
            [p, d] = ulmo.esm.esm2plmt("H", [time(2), time(2)], "midmonth", Quantity="POT", ...
                Loutput=0, OutputFormat="traditional");
            testCase.verifyEqual(p, [0, 0, 2e-10 * 6378000, 0], 'RelTol', 1e-14);
            testCase.verifyEqual(d, time(2));
        end

        function incompleteCacheRequiresPreparedData(testCase)
            % A missing radius requires a rebuild even for Stokes coefficients.
            path = testCase.cachepath();
            ulmo.nc.writeTimeCoordinate(path, datetime(2003, 2, 15));
            ulmo.nc.writeShCoordinate(path, 1);
            ulmo.nc.writeShmodeVariable(path, "esm_stokes", (1:4)');
            testCase.verifyError(@() ulmo.esm.esm2plmt("H", [], "midmonth", Quantity="GRAV"), ...
                'ULMO:esm2plmt:MissingPreparedData');
            testCase.verifyError(@() ulmo.esm.esm2plmt("H", [], "midmonth", Quantity="POT"), ...
                'ULMO:esm2plmt:MissingPreparedData');
            ulmo.nc.writeVariable(path, "equator_radius", 6378137);
            p = ulmo.esm.esm2plmt("H", [], "midmonth", Quantity="GRAV");
            testCase.verifyEqual(p(:, :, 3), [1, 3, 2]);
            testCase.verifyError(@() ulmo.esm.esm2plmt("H", [], "midmonth", Quantity="GRAV", ForceNew=true), ...
                'ULMO:esm2plmt:MissingPreparedData');
        end

        function rejectsPreparedFileMissingCoefficients(testCase)
            % The loader must reject missing Stokes coefficients even when GFC files are available.
            testCase.fixture(0, 1);
            path = testCase.inputpath();
            ulmo.nc.writeTimeCoordinate(path, testCase.Start);
            ulmo.nc.writeShCoordinate(path, 2);
            ulmo.nc.writeVariable(path, "equator_radius", 6378137);
            testCase.verifyError(@() ulmo.esm.esm2plmt("H", Quantity="GRAV"), 'ULMO:esm2plmt:InvalidPreparedData');
        end

        function monthlyCachesAllDatesAndNativeDegreesBeforeSelection(testCase)
            testCase.Start = datetime(2004, 1, 1);
            testCase.fullmonth(0, 2);
            testCase.fullmonth(1, 7);
            testCase.prepare();
            range = [datetime(2004, 2, 15), datetime(2004, 2, 16)];
            [p, dates] = ulmo.esm.esm2plmt('H', range, 'midmonth', 'Quantity', 'GRAV', ...
                'Loutput', 1, 'OutputFormat', 'traditional');
            testCase.verifySize(p, [3, 4]);
            testCase.verifyEqual(p(:, 3), 7e-10 * (1:3)', 'RelTol', 2e-14);
            testCase.verifyEqual(dates, datetime(2004, 2, 15, 12, 0, 0));
            path = testCase.cachepath();
            [midpoints, bounds] = ulmo.nc.readTimeCoordinate(path);
            starts = datetime(2004, [1; 2], 1);
            testCase.verifyEqual(bounds, [starts, starts + calmonths(1)]);
            testCase.verifyEqual(midpoints, datetime(2004, [1; 2], [16; 15], 12, 0, 0));
            testCase.verifyEqual(ncreadatt(path, 'time', 'bounds'), 'time_bounds');
            testCase.verifyEqual(ncreadatt(path, 'esm_stokes', 'cell_methods'), 'time: mean');
            testCase.verifyEqual(ncreadatt(path, 'esm_stokes', 'coordinates'), 'sh_degree sh_order');
            testCase.verifyEqual(ncread(path, 'max_sh_degree'), int32(2));
            testCase.verifyEqual(ncread(path, 'equator_radius'), 6378137);
            testCase.verifyNotEmpty(ncreadatt(path, '/', 'date_created'));
            field = ncinfo(path, 'esm_stokes');
            testCase.verifyEqual(field.Size, [9, 2]);
            testCase.verifyEqual(field.DeflateLevel, 4);
            testCase.verifyTrue(field.Shuffle);
            testCase.verifyFalse(any(ismember({ncinfo(path).Variables.Name}, ...
                {'uncertainty', 'esm_stokes_std', 'coefficients'})));
            cached = testCase.readfile(path);
            testCase.verifySize(cached.esmPlmt, [2, 6, 4]);
            testCase.verifyEqual(cached.esmPlmt(:, 1, 3), [2; 7] * 1e-10, 'RelTol', 2e-14);
            delete(testCase.inputpath());
            rmdir(testCase.RawFolder, 's');
            [p, d] = ulmo.esm.esm2plmt('H', [], "midmonth", 'Quantity', 'GRAV');
            testCase.verifyEqual(p, cached.esmPlmt);
            testCase.verifyEqual(d, cached.dates);
        end

        function monthlyQuantitiesShareStokesCacheWithoutSource(testCase)
            % A surface load request must leave the monthly Stokes means on disk.
            testCase.fullmonth(0, 2);
            testCase.prepare();
            [p, d] = ulmo.esm.esm2plmt('H', [], 'midmonth');
            degree = [0; 1; 1; 2; 2; 2];
            love = [0; 0.021; 0.021; 0; 0; 0];
            factor = 6378137 * 5517/3 .* (2 * degree + 1) ./ (1 + love);
            testCase.verifyEqual(reshape(p(1, :, 3), [], 1), ...
                2e-10 * (1:6)' .* factor, 'RelTol', 2e-14);
            folder = fileparts(testCase.inputpath());
            path = testCase.cachepath();
            testCase.verifyEqual(ncreadatt(path, 'esm_stokes', 'units'), '1');
            testCase.verifyEqual(ncread(path, 'equator_radius'), 6378137);
            testCase.verifyEqual(ncread(path, 'esm_stokes'), ...
                2e-10 * [1; 3; 2; 1; 6; 5; 4; 1; 2], 'RelTol', 2e-14);

            delete(testCase.inputpath());
            [cached, cachedDates] = ulmo.esm.esm2plmt("H", [], "midmonth", Quantity="SD");
            testCase.verifyEqual(cached, p);
            testCase.verifyEqual(cachedDates, d);
            stokes = ulmo.esm.esm2plmt("H", [], "midmonth", Quantity="GRAV");
            geoid = ulmo.esm.esm2plmt("H", [], "midmonth", Quantity="POT");
            testCase.verifyEqual(geoid(:, :, 1:2), stokes(:, :, 1:2));
            testCase.verifyEqual(geoid(:, :, 3:4), stokes(:, :, 3:4) * 6378137);
            files = dir(fullfile(folder, '*.nc'));
            testCase.verifyEqual({files.name}, {'ESAESM2_H-Tmidmonth.nc'});
        end

        function convertedSelectionUsesFullStokesCache(testCase)
            % A restricted geoid request must retain every epoch and degree.
            testCase.Start = datetime(2003, 1, 16, 12, 0, 0);
            testCase.fixture(0, 1);
            testCase.fixture(2, 5);
            testCase.fixture(30 * 4, 7);
            testCase.prepare();
            range = testCase.Start + days([0, 1]);
            [geoid, time] = ulmo.esm.esm2plmt("H", range, "midmonth", Quantity="POT", Loutput=1);
            testCase.verifySize(geoid, [1, 3, 4]);
            testCase.verifyEqual(time, testCase.Start);
            testCase.verifyEqual(geoid(1, 1, 3), 3e-10 * 6378137, 'RelTol', 1e-14);
            cached = testCase.readfile(testCase.cachepath());
            testCase.verifySize(cached.esmPlmt, [2, 6, 4]);
            testCase.verifyEqual(cached.esmPlmt(:, 1, 3), [3; 7] * 1e-10, 'RelTol', 1e-14);
            delete(testCase.inputpath());
            testCase.verifyEqual(ulmo.esm.esm2plmt("H", range, "midmonth", Quantity="POT", Loutput=1), geoid);
        end

        function rebuildsMonthlyCacheMissingCoefficients(testCase)
            % A time coordinate alone cannot supply a cached mean.
            testCase.Start = datetime(2003, 1, 16);
            testCase.fixture(0, 1);
            testCase.fixture(3, 5);
            testCase.prepare();
            ulmo.nc.writeTimeCoordinate(testCase.cachepath(), testCase.Start);
            args = {'H', [], 'midmonth', 'Quantity', 'GRAV'};
            p = ulmo.esm.esm2plmt(args{:}, 'SaveData', false);
            testCase.verifyEqual(p(1, 1, 3), 3e-10, 'RelTol', 1e-14);
            testCase.verifyFalse(ulmo.nc.hasVariables(testCase.cachepath(), "esm_stokes"));
            testCase.verifyEqual(ulmo.esm.esm2plmt(args{:}), p);
            testCase.verifyTrue(ulmo.nc.hasVariables(testCase.cachepath(), "esm_stokes"));
        end

        function rebuildsMonthlyCacheMissingRadiusForConversion(testCase)
            % Conversion requires a reference radius even when the cache has Stokes data.
            testCase.Start = datetime(2003, 1, 16, 12, 0, 0);
            testCase.fixture(0, 2);
            testCase.prepare();
            path = testCase.cachepath();
            ulmo.nc.writeTimeCoordinate(path, testCase.Start);
            ulmo.nc.writeShCoordinate(path, 2);
            ulmo.nc.writeShmodeVariable(path, "esm_stokes", zeros(9, 1));
            p = ulmo.esm.esm2plmt("H", [], "midmonth", Quantity="POT");
            testCase.verifyEqual(p(1, 1, 3), 2e-10 * 6378137, 'RelTol', 1e-14);
            testCase.verifyEqual(ncread(path, 'equator_radius'), 6378137);
            testCase.verifyEqual(ncread(path, 'esm_stokes', [1, 1], [1, 1]), 2e-10);
        end

        function forceNewReadsPreparedDataOnly(testCase)
            testCase.fullmonth(0, 1);
            testCase.prepare();
            first = ulmo.esm.esm2plmt('H', [], 'midmonth', 'Quantity', 'GRAV');
            ncwrite(testCase.inputpath(), 'esm_stokes', 125e-10, [1, 1]);
            rmdir(testCase.RawFolder, 's');
            cached = ulmo.esm.esm2plmt('H', [], 'midmonth', 'Quantity', 'GRAV');
            testCase.verifyEqual(cached, first);
            fresh = ulmo.esm.esm2plmt('H', [], 'midmonth', 'Quantity', 'GRAV', 'ForceNew', true);
            testCase.verifyEqual(fresh(1, 1, 3), 2e-10, 'RelTol', 2e-14);
            testCase.verifyEqual(testCase.readfile(testCase.cachepath()).esmPlmt, fresh);
        end

        function cacheMessagesLinkToTemporalFile(testCase)
            % Default messages link to the cache on both save and load.
            testCase.Start = datetime(2003, 1, 16, 12, 0, 0);
            testCase.fixture(0, 2);
            testCase.prepare();
            args = {'H', [], 'midmonth', 'Quantity', 'GRAV'}; %#ok<NASGU> Used by evalc below.
            saved = evalc('ulmo.esm.esm2plmt(args{:});');
            loaded = evalc('ulmo.esm.esm2plmt(args{:});');
            caller = ulmo.util.formatCallChain('ulmo.esm.esm2plmt');
            testCase.verifyTrue(contains(saved, caller));
            testCase.verifyTrue(contains(loaded, caller));
            link = ulmo.util.formatFileLink(testCase.cachepath(), 'ESAESM2 H');
            testCase.verifyTrue(contains(saved, ['Saved ', link]));
            testCase.verifyTrue(contains(loaded, ['Loading ', link]));
            testCase.verifyEmpty(evalc('ulmo.esm.esm2plmt(args{:}, BeQuiet=true);'));
            testCase.verifyEmpty(evalc('ulmo.esm.esm2plmt(args{:}, ForceNew=true, BeQuiet=true);'));
        end

        function saveDataFalsePreservesInputAndCache(testCase)
            testCase.fullmonth(0, 1);
            testCase.prepare();
            original = testCase.readfile(testCase.inputpath());
            ulmo.esm.esm2plmt('H', [], 'midmonth', 'Quantity', 'GRAV', 'SaveData', false);
            testCase.verifyFalse(isfile(testCase.cachepath()));
            ulmo.esm.esm2plmt('H', [], 'midmonth', 'Quantity', 'GRAV');
            cached = testCase.readfile(testCase.cachepath());
            ncwrite(testCase.inputpath(), 'esm_stokes', 125e-10, [1, 1]);
            fresh = ulmo.esm.esm2plmt("H", [], "midmonth", Quantity="POT", ForceNew=true, SaveData=false);
            testCase.verifyEqual(fresh(1, 1, 3), 2e-10 * 6378137, 'RelTol', 2e-14);
            testCase.verifyEqual(testCase.readfile(testCase.cachepath()), cached);
            % Raw force/read options never rewrite the prepared input.
            before = testCase.readfile(testCase.inputpath());
            ulmo.esm.esm2plmt('H', [], '', 'Quantity', 'SD', 'ForceNew', true);
            testCase.verifyEqual(testCase.readfile(testCase.inputpath()), before);
            testCase.verifyEqual(before.dates, original.dates);
            testCase.verifyFalse(isfile(fullfile(fileparts(testCase.inputpath()), 'ESAESM2_H-SD.nc')));
        end

        function failedImportPreservesPreparedDataAndCaches(testCase)
            testCase.fixture(0, 1);
            testCase.prepare();
            original = ncread(testCase.inputpath(), 'esm_stokes');
            copyfile(testCase.inputpath(), testCase.cachepath());
            testCase.verifyError(@() testCase.prepare(), 'ULMO:importEsm:FileExists');
            testCase.fixture(0, 9);
            file = testCase.fixture(1, 2);
            testCase.rewrite(file, 'gfc 2 2', 'gfc 2 1');
            testCase.verifyError(@() testCase.prepare('ForceNew', true), 'ULMO:importEsm:InvalidCoefficients');
            testCase.verifyEqual(ncread(testCase.inputpath(), 'esm_stokes'), original);
            testCase.verifyEqual(ncread(testCase.cachepath(), 'esm_stokes'), original);
            testCase.verifyEqual(numel(dir(fullfile(fileparts(testCase.inputpath()), '*.nc'))), 2);
        end

        function monthlyMeansReadFullRecordOnce(testCase)
            % January and March have samples. The April boundary is outside the last epoch.
            path = fullfile(fileparts(testCase.inputpath()), 'ESAESM2_O.nc');
            time = [datetime(2004, 1, 1); datetime(2004, 1, 31, 18, 0, 0); ...
                datetime(2004, 3, 1); datetime(2004, 4, 1)];
            ulmo.nc.writeTimeCoordinate(path, time);
            ulmo.nc.writeShCoordinate(path, 2);
            ulmo.nc.writeShmodeVariable(path, "esm_stokes", (1:9)' * [1, 3, 5, 9]);
            ulmo.nc.writeVariable(path, "equator_radius", 6378137);
            reads = recordNcReads(testCase);
            [p, dates] = ulmo.esm.esm2plmt("O", [], "midmonth", Quantity="GRAV", Loutput=0, SaveData=false);
            testCase.verifyEqual(dates, datetime(2004, [1; 2; 3], [16; 15; 16], 12, 0, 0));
            testCase.verifyEqual(p(:, 1, 3), [2; NaN; 5]);
            testCase.verifyEqual(reads.names(), ["time", "equator_radius", "esm_stokes"]);
            reads.verifySlab('esm_stokes', [1, 1], [9, Inf]);
        end

        function monthlyMeansUseAvailableSamplesAndKeepEmptyMonths(testCase)
            % Both endpoint midpoints are included. February has no samples.
            testCase.Start = datetime(2003, 1, 16, 12, 0, 0);
            testCase.fixture(0, 1);
            testCase.fixture(2, 5);
            testCase.fixture(59 * 4, 7);
            testCase.prepare();
            args = {'H', [], 'midmonth', 'Quantity', 'GRAV'};
            [p, time] = ulmo.esm.esm2plmt(args{:});
            testCase.verifyEqual(time, datetime(2003, [1; 2; 3], [16; 15; 16], [12; 0; 12], 0, 0));
            testCase.verifyEqual(p([1, 3], 1, 3), [3; 7] * 1e-10, 'RelTol', 1e-14);
            testCase.verifyTrue(all(isnan(p(2, :, 3:4)), 'all'));
            [cached, cachedTime] = ulmo.esm.esm2plmt(args{:});
            testCase.verifyEqual(cached, p);
            testCase.verifyEqual(cachedTime, time);
        end

        function excludesMonthsWithMidpointsOutsideNativeRecord(testCase)
            % The record touches three months but spans only the February midpoint.
            testCase.Start = datetime(2004, 1, 31, 18, 0, 0);
            testCase.fixture(0, 10);
            testCase.fixture(1, 2);
            testCase.fixture(29 * 4, 6);
            testCase.fixture(29 * 4 + 1, 20);
            testCase.prepare();
            [p, time] = ulmo.esm.esm2plmt('H', [], 'midmonth', 'Quantity', 'GRAV');
            testCase.verifyEqual(time, datetime(2004, 2, 15, 12, 0, 0));
            testCase.verifyEqual(p(1, 1, 3), 4e-10, 'RelTol', 1e-14);
            testCase.verifyEqual(ulmo.nc.readTimeCoordinate(testCase.cachepath()), time);
        end

        function noMonthlyMidpointReturnsEmptyWithoutWritingCache(testCase)
            % A single sample at the start of the month spans no midpoint.
            testCase.fixture(0, 1);
            testCase.prepare();
            [p, time] = ulmo.esm.esm2plmt('H', [], 'midmonth', 'Quantity', 'GRAV', 'Loutput', 1);
            testCase.verifySize(p, [0, 3, 4]);
            testCase.verifySize(time, [0, 1]);
            testCase.verifyFalse(isfile(testCase.cachepath()));
        end

        function emptySelectionDoesNotReadCoefficientVariables(testCase)
            path = fullfile(fileparts(testCase.inputpath()), 'ESAESM2_O.nc');
            date = datetime(2003, 1, 1);
            ulmo.nc.writeTimeCoordinate(path, date);
            ulmo.nc.writeShCoordinate(path, 2);
            ulmo.nc.writeShmodeVariable(path, "esm_stokes", ones(9, 1));
            ulmo.nc.writeVariable(path, "equator_radius", 6378137);
            reads = recordNcReads(testCase);
            [p, d] = ulmo.esm.esm2plmt('O', date + days([1, 2]), '', 'Quantity', 'SD');
            testCase.verifySize(p, [0, 6, 4]);
            testCase.verifyEmpty(d);
            testCase.verifyEqual(reads.names(), ["time", "equator_radius"]);
        end

        function emptySelectionRetainsShape(testCase)
            testCase.fixture(0, 1);
            testCase.prepare();
            [p, d] = ulmo.esm.esm2plmt('H', testCase.Start + days([2, 3]), '', 'Quantity', 'GRAV', 'Loutput', 1);
            testCase.verifySize(p, [0, 3, 4]);
            testCase.verifySize(d, [0, 1]);
            testCase.verifyClass(d, 'datetime');
        end

        function densityAndPotentialConversionPreserveLowDegrees(testCase)
            testCase.fixture(0, 2);
            testCase.fixture(1, 3);
            testCase.prepare();
            p = ulmo.esm.esm2plmt('H');
            degree = [0; 1; 1; 2; 2; 2];
            love = [0; 0.021; 0.021; 0; 0; 0];
            factor = 6378137 * 5517/3 .* (2 * degree + 1) ./ (1 + love);
            testCase.verifyEqual(reshape(p(1, :, 3), [], 1), 2e-10 * (1:6)' .* factor, 'RelTol', 2e-14);
            [p, d] = ulmo.esm.esm2plmt('H', [], '', 'Quantity', 'POT', 'Loutput', 1, ...
                'OutputFormat', 'traditional');
            testCase.verifySize(p, [3, 4, 2]);
            testCase.verifyEqual(squeeze(p(1, 3, :)), [2 * 6378137; 3 * 6378137] * 1e-10, 'RelTol', 1e-14);
            testCase.verifyEqual(d, testCase.Start + hours([0; 6]));
        end

        function invalidPreparedInputNeverFallsBackToGfc(testCase)
            testCase.fixture(0, 1);
            testCase.prepare();
            ncwriteatt(testCase.inputpath(), 'time', 'units', 'invalid');
            testCase.verifyError(@() ulmo.esm.esm2plmt('H'), 'ULMO:readTimeCoordinate:InvalidTime');
        end

        function rejectDuplicateAndOffGridSources(testCase)
            file = testCase.fixture(0, 1);
            mkdir(fullfile(testCase.RawFolder, 'duplicate'));
            copyfile(file, fullfile(testCase.RawFolder, 'duplicate'));
            testCase.verifyError(@() testCase.prepare(), 'ULMO:importEsm:InvalidSampling');
            rmdir(fullfile(testCase.RawFolder, 'duplicate'), 's');
            movefile(file, strrep(file, '_00.gfc', '_01.gfc'));
            testCase.verifyError(@() testCase.prepare(), 'ULMO:importEsm:InvalidSampling');
        end

        function ignoresDescriptiveMetadataButRequiresRadius(testCase)
            file = testCase.fixture(0, 1);
            testCase.rewrite(file, 'fully_normalized', 'unused-description');
            testCase.rewrite(file, 'max_degree 2', 'max_degree 99');
            testCase.prepare();
            testCase.rewrite(file, 'radius 6378137', 'unused-radius 6378137');
            testCase.verifyError(@() testCase.prepare('ForceNew', true), 'ULMO:importEsm:InvalidRadius');
        end

        function radiusMustBeConstantAcrossSamples(testCase)
            testCase.fixture(0, 1);
            testCase.prepare();
            original = ncread(testCase.inputpath(), 'esm_stokes');
            file = testCase.fixture(1, 2);
            testCase.rewrite(file, '6378137', '6378136');
            testCase.verifyError(@() testCase.prepare('ForceNew', true), 'ULMO:importEsm:InconsistentRadius');
            testCase.verifyEqual(ncread(testCase.inputpath(), 'esm_stokes'), original);
        end

        function nativeSamplingAcceptsEmptySteps(testCase)
            testCase.fixture(0, 1);
            testCase.prepare();
            native = ulmo.esm.esm2plmt("H", Quantity="GRAV");
            testCase.verifyEqual(ulmo.esm.esm2plmt("H", [], [], Quantity="GRAV"), native);
            testCase.verifyEqual(ulmo.esm.esm2plmt("H", [], "", Quantity="GRAV"), native);
            testCase.verifyEqual(ulmo.esm.esm2plmt("H", [], '', Quantity="GRAV"), native);
        end

        function graceMeansUseReferenceWindowsAndFillGaps(testCase)
            [midpoints, bounds, folder] = testCase.prepareGraceEpochs();
            limits = [midpoints(2), midpoints(2)];
            [p, time] = ulmo.esm.esm2plmt("H", limits, "GRACE", Quantity="GRAV", Loutput=1);
            testCase.verifyEqual(time, midpoints(2));
            testCase.verifySize(p, [1, 3, 4]);
            testCase.verifyEqual(p(1, 1, 3), 7e-10, 'RelTol', 1e-14);
            path = fullfile(fileparts(testCase.inputpath()), 'ESAESM2_H-Tgrace.nc');
            [time, storedBounds] = ulmo.nc.readTimeCoordinate(path);
            testCase.verifyEqual(storedBounds, bounds);
            testCase.verifyEqual(time, midpoints);
            testCase.verifyEqual(ncreadatt(path, 'esm_stokes', 'cell_methods'), 'time: mean');
            testCase.verifyFalse(isfile(testCase.cachepath()));
            delete(testCase.inputpath());
            rmdir(folder, 's');
            cached = ulmo.esm.esm2plmt("H", [], "grace", Quantity="GRAV");
            testCase.verifySize(cached, [3, 6, 4]);
            testCase.verifyEqual(cached(:, 1, 3), [3; 7; 10] * 1e-10, 'RelTol', 1e-14);
        end

        function fixedStepsSeparateMeansAndInterpolatedSamples(testCase)
            % A restricted read must keep the full, first-sample-anchored cache.
            for step = 0:4
                testCase.fixture(step, 1 + 2 * step);
            end
            testCase.prepare();
            limits = testCase.Start + hours([7, 11]);
            [p, time] = ulmo.esm.esm2plmt("H", limits, hours(9), Quantity="GRAV", Loutput=0);
            testCase.verifyEqual(time, testCase.Start + hours(9));
            testCase.verifyEqual(p(1, 1, 3), 4e-10, 'RelTol', 1e-14);
            folder = fileparts(testCase.inputpath());
            path = fullfile(folder, 'ESAESM2_H-T32400s_linear.nc');
            testCase.verifyFalse(ulmo.nc.hasVariables(path, "time_bounds"));
            testCase.verifyFalse(ismember('bounds', {ncinfo(path, 'time').Attributes.Name}));
            testCase.verifyFalse(ismember('cell_methods', {ncinfo(path, 'esm_stokes').Attributes.Name}));
            testCase.verifyEqual(ncinfo(path, 'esm_stokes').Size, [9, 3]);
            [means, time] = ulmo.esm.esm2plmt("H", [], 0.375, Quantity="GRAV", Interpolation="mean");
            bounds = testCase.Start + hours([0, 9; 9, 18; 18, 27]);
            testCase.verifyEqual(time, mean(bounds, 2));
            testCase.verifyEqual(means(:, 1, 3), [2; 5; 8] * 1e-10, 'RelTol', 1e-14);
            meanPath = fullfile(folder, 'ESAESM2_H-T32400s_mean.nc');
            [~, storedBounds] = ulmo.nc.readTimeCoordinate(meanPath);
            testCase.verifyEqual(storedBounds, bounds);
            testCase.verifyEqual(ncreadatt(meanPath, 'esm_stokes', 'cell_methods'), 'time: mean');
            delete(testCase.inputpath());
            [cached, time] = ulmo.esm.esm2plmt("H", [], 0.375, Quantity="GRAV", Interpolation="LINEAR");
            testCase.verifyEqual(time, testCase.Start + hours([0; 9; 18]));
            testCase.verifyEqual(cached(:, 1, 3), [1; 4; 7] * 1e-10, 'RelTol', 1e-14);
            testCase.verifyEqual(ulmo.esm.esm2plmt("H", [], hours(9), Quantity="GRAV", Interpolation="mean"), means);
        end

        function finerInterpolationUsesTheRequestedMethodWithoutSaving(testCase)
            % PCHIP through a symmetric peak differs from linear interpolation.
            testCase.fixture(0, 1);
            testCase.fixture(1, 5);
            testCase.fixture(2, 1);
            testCase.prepare();
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture( ...
                'ULMO:interpTemporal:InterpolationStepTooSmall'));
            [p, time] = ulmo.esm.esm2plmt("H", [], hours(3), Interpolation="pchip", Quantity="GRAV", SaveData=false);
            testCase.verifyEqual(time, testCase.Start + hours((0:3:12)'));
            testCase.verifyEqual(p(:, 1, 3), [1; 4; 5; 4; 1] * 1e-10, 'RelTol', 1e-14);
            testCase.verifyFalse(isfile(fullfile(fileparts(testCase.inputpath()), 'ESAESM2_H-T10800s_pchip.nc')));
        end

        function rejectsInvalidTimeArguments(testCase)
            testCase.verifyError(@() ulmo.esm.esm2plmt('H', [731582, 731583]), 'ULMO:esm2plmt:InvalidTimeRange');
            testCase.verifyError(@() ulmo.esm.esm2plmt('H', [], 'annual'), 'ULMO:notValidTimeStep');
            testCase.verifyError(@() ulmo.esm.esm2plmt('H', [], hours(0)), 'ULMO:notValidTimeStep');
            testCase.verifyError(@() ulmo.esm.esm2plmt('H', [testCase.Start, NaT]), 'ULMO:notValidTimeRange');
            testCase.verifyError(@() ulmo.esm.esm2plmt('H', repmat(testCase.Start, 2)), 'ULMO:notValidTimeRange');
        end

        function demoDisplaysWithoutSaving(testCase)
            % The January epoch extends into February. Select only its midpoint.
            midpoints = testCase.prepareGraceEpochs();
            testCase.verifyDemoMaps(midpoints(1), false);
        end

        function demoDisplaysCachedGap(testCase)
            % The February mean must remain available without the native inputs.
            midpoints = testCase.prepareGraceEpochs();
            testCase.verifyDemoMaps(midpoints(2), true);
        end

        function demoRejectsEmptyAndMultipleEpochs(testCase)
            midpoints = testCase.prepareGraceEpochs();
            limits = midpoints(1:2);
            testCase.verifyError(@() esm2plmt_demo(limits + days([1; -1])), ...
                'ULMO:esm2plmt_demo:NoEpoch');
            testCase.verifyError(@() esm2plmt_demo(limits), ...
                'ULMO:esm2plmt_demo:MultipleEpochs');
        end

        function demoRejectsDifferentMidpoints(testCase)
            % H uses the original cache. I uses a different January window.
            [~, ~, folder] = testCase.prepareGraceEpochs();
            limits = testCase.Start + days([0, 30]);
            ulmo.esm.esm2plmt("H", limits, "GRACE", BeQuiet=true);
            copyfile(testCase.inputpath(), fullfile(fileparts(testCase.inputpath()), 'ESAESM2_I.nc'));
            testCase.rewrite(fullfile(folder, 'GSM-2_jan_BA01_0600'), '20030103', '20030105');
            testCase.verifyError(@() esm2plmt_demo(limits, Loutput=1), ...
                'ULMO:esm2plmt_demo:InconsistentEpochs');
        end

    end

    methods (Access = private)

        function [midpoints, bounds, folder] = prepareGraceEpochs(testCase)
            % The missing February window must meet the two irregular CSR windows.
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'ORIGINALGRACEDATA', testCase.Scratch));
            folder = fullfile(testCase.Scratch, 'RL06', 'CSR');
            mkdir(folder);
            writelines(["# End of YAML header"; "GRCOF2 0 0 1 0 0 0 20030103.0000 20030203.0000 0"], ...
                fullfile(folder, 'GSM-2_jan_BA01_0600'));
            writelines(["# End of YAML header"; "GRCOF2 0 0 1 0 0 0 20030303.0000 20030401.0000 0"], ...
                fullfile(folder, 'GSM-2_mar_BA01_0600'));
            offsets = [0, 2, 31, 33, 59, 61, 90];
            amplitudes = [99, 2, 4, 6, 8, 10, 99];
            for iTime = 1:numel(offsets)
                testCase.fixture(4 * offsets(iTime), amplitudes(iTime));
            end
            testCase.prepare();
            bounds = testCase.Start + days([2, 33; 33, 61; 61, 90]);
            midpoints = mean(bounds, 2);
        end

        function verifyDemoMaps(testCase, midpoint, useCache)
            limits = [midpoint, midpoint];
            components = ["H", "I", "O"];
            names = ["Terrestrial hydrology", "Land ice", "Ocean"];
            colourLimits = [100, 200, 300];
            folder = fileparts(testCase.inputpath());
            % Distinct amplitudes expose swapped components in the six maps.
            stokes = ncread(testCase.inputpath(), 'esm_stokes');
            for iComp = 2:3
                path = fullfile(folder, "ESAESM2_" + components(iComp) + ".nc");
                copyfile(testCase.inputpath(), path);
                ncwrite(path, 'esm_stokes', iComp * stokes);
            end

            expected = cell(3, 1);
            for iComp = 1:3
                comp = components(iComp);
                [expected{iComp}, time] = ulmo.esm.esm2plmt(comp, limits, "GRACE", ...
                    OutputFormat="traditional", SaveData=useCache, BeQuiet=true);
                testCase.assertEqual(time, midpoint);
                if useCache
                    delete(fullfile(folder, "ESAESM2_" + comp + ".nc"));
                end
            end

            before = testCase.snapshotFiles();
            figuresBefore = findall(groot, 'Type', 'figure');
            testCase.addTeardown(@() close(setdiff(findall(groot, 'Type', 'figure'), figuresBefore)));
            esm2plmt_demo(limits, Loutput=1, ColorLimits=colourLimits);
            testCase.verifyEqual(testCase.snapshotFiles(), before);
            fig = setdiff(findall(groot, 'Type', 'figure'), figuresBefore);
            testCase.assertNumElements(fig, 1);
            testCase.verifyEqual(string(fig.Visible), "on");
            testCase.verifyNumElements(findall(fig, 'Type', 'image'), 6);
            heading = sprintf('ESAESM2 component mass anomalies (%s)', string(midpoint, 'MMM yyyy'));
            testCase.verifyNotEmpty(findall(fig, 'String', heading));

            maps = findall(fig, 'Type', 'axes');
            testCase.assertNumElements(maps, 6);
            titles = arrayfun(@(ax) string(ax.Title.String), maps);
            for iComp = 1:3
                for degree = [2, 1]
                    ax = maps(startsWith(titles, names(iComp)) & endsWith(titles, " " + degree + ")"));
                    testCase.assertNumElements(ax, 1);
                    testCase.verifyEqual(ax.CLim, [-1, 1] * colourLimits(iComp));
                    coeffs = expected{iComp};
                    grid = plm2xyz(coeffs(coeffs(:, 1) <= degree, :), ...
                        0.5, [-180, 90, 180, -90], 'BeQuiet', true);
                    map = findall(ax, 'Type', 'image');
                    testCase.verifyEqual(map.CData, grid);
                end
            end
        end

        function files = snapshotFiles(testCase)
            % Compare file contents even when a rewrite preserves the file size.
            entries = dir(fullfile(testCase.Scratch, '**', '*'));
            entries = entries(~[entries.isdir]);
            files = cell(numel(entries), 2);
            for iFile = 1:numel(entries)
                path = fullfile(entries(iFile).folder, entries(iFile).name);
                files{iFile, 1} = path;
                fid = fopen(path, 'rb');
                cleanup = onCleanup(@() fclose(fid));
                files{iFile, 2} = fread(fid, Inf, '*uint8');
                clear cleanup
            end
        end

        function data = readfile(~, path)
            plmt = ulmo.nc.readShmodeVariable(path, "esm_stokes", ...
                ShFormat = "lmcs", DimensionOrder = "timefirst");
            data = struct('esmPlmt', plmt, 'dates', ulmo.nc.readTimeCoordinate(path));
        end

        function path = inputpath(testCase)
            path = fullfile(testCase.Scratch, 'ESM', 'ESAESM2', 'ESAESM2_H.nc');
        end

        function path = cachepath(testCase)
            path = fullfile(testCase.Scratch, 'ESM', 'ESAESM2', 'ESAESM2_H-Tmidmonth.nc');
        end

        function prepare(testCase, varargin)
            ulmo.esm.importEsm(testCase.RawFolder, 'H', 'BeQuiet', true, varargin{:});
        end

        function fullmonth(testCase, offset, amplitude)
            first = testCase.Start + calmonths(offset);
            last = first + calmonths(1);
            steps = hours(first - testCase.Start) / 6:hours(last - testCase.Start) / 6 - 1;

            for step = steps
                testCase.fixture(step, amplitude);
            end

        end

        function file = fixture(testCase, step, amplitude)
            timestamp = testCase.Start + hours(6 * step);
            timestamp.Format = 'yyyyMMdd_HH';
            name = ['mtmshc_H_', char(timestamp)];
            file = fullfile(testCase.RawFolder, [name, '.gfc']);
            fid = fopen(file, 'w');
            cleanup = onCleanup(@() fclose(fid));
            fprintf(fid, ['product_type gravity_field\nmodelname %s\n', ...
                'earth_gravity_constant 3.986005D14\nradius 6378137\n', ...
                'max_degree 2\nerror no\nnorm fully_normalized\nend_of_head\n'], name);
            % Deliberately reverse the coefficient rows to check harmonic sorting.
            labels = [0, 0; 1, 0; 1, 1; 2, 0; 2, 1; 2, 2];

            for k = 6:-1:1
                fprintf(fid, 'gfc %d %d %.15e %.15e\n', labels(k, :), ...
                    amplitude * k * 1e-10, amplitude * labels(k, 2) * 1e-10);
            end

        end

        function rewrite(~, file, old, new)
            content = strrep(fileread(file), old, new);
            fid = fopen(file, 'w');
            cleanup = onCleanup(@() fclose(fid));
            fprintf(fid, '%s', content);
        end

    end

end

%% STERIC2SLEPTTEST - Verifies complete steric projections and correction metadata.
%
% Syntax
%   results = runtests('tests/steric2sleptTest.m')
%
% Created by
%   2026/11/05, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

classdef steric2sleptTest < matlab.unittest.TestCase

    properties
        Folder
        NativePath
        Data
        Polygon = [0 -60; 120 -60; 120 60; 0 60; 0 -60]
    end

    properties (TestParameter)
        temporal = struct('native', {{[], 'linear'}}, ...
            'monthly', {{'midmonth', 'linear'}}, 'grace', {{'GRACE', 'linear'}}, ...
            'linear', {{days(7), 'linear'}}, 'pchip', {{days(7), 'pchip'}}, ...
            'mean', {{days(10), 'mean'}})
        refresh = {false, true}
    end

    methods (TestMethodSetup)
        function prepare(t)
            tmp = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            t.Folder = tmp.Folder;
            fixtures = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fixtures));
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', t.Folder));
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('ORIGINALGRACEDATA', t.Folder));

            for folder = ["GLMALPHA", "KERNELC", "KERNELCP", "LEGENDRE", "EARTHMODELS/CONSTANTS"]
                mkdir(fullfile(t.Folder, folder));
            end

            Earth.Radius = 6371000;
            save(fullfile(t.Folder, 'EARTHMODELS', 'CONSTANTS', 'Earth.mat'), 'Earth');
            reference = fullfile(t.Folder, 'RL06', 'CSR'); mkdir(reference);
            writelines(["# End of YAML header"; ...
                        "GRCOF2 0 0 1 0 0 0 20200101.0000 20200201.0000 0"], ...
                fullfile(reference, 'GSM-2_test_BA01_0600'));
            data.lon = (15:30:345).';
            data.lat = (-75:30:75).';
            data.dates = datetime(2020, 1, (1:60).');
            [x, y] = meshgrid(data.lon, data.lat);
            base = 10 + cosd(y) .* cosd(x) + 0.5 * sind(y) + ...
                reshape(sin((1:60) / 11), 1, 1, []);
            data.shallowStericSl = 2 * base;
            data.deepStericSl = 0.3 * base + 0.1;
            data.stericSl = data.shallowStericSl + data.deepStericSl;
            data.shallowHalostericSl = base / 10;
            data.deepHalostericSl = 0.02 * base;
            data.halostericSl = data.shallowHalostericSl + data.deepHalostericSl;
            data.shallowThermostericSl = 1.4 * base;
            data.deepThermostericSl = 0.15 * base;
            data.thermostericSl = data.shallowThermostericSl + data.deepThermostericSl;
            t.Data = data;
            t.NativePath = ulmo.steric.buildFilePath('EN4c14');
            mkdir(fileparts(t.NativePath));
            t.writeNative;
        end
    end

    methods (Test)
        function usesExpandedCountForTiedModes(t)
            folder = fullfile(getenv('IFILES'), 'GLMALPHA');
            id = "Outline" + hash(t.Polygon, 'sha1');
            writeBasisFixture(folder, id, eye(4), [0.9; 0.5; 0.5; 0.1], 2);
            args = {'EN4c14', t.Polygon, 1, 'TimeStep', 'midmonth'};
            ordinary = ulmo.steric.steric2slept(args{:});
            [expanded, ~, basis] = ulmo.steric.steric2slept(args{:}, truncation = "Shannon+ties");
            t.verifyEqual(size(ordinary, 1), 2);
            t.verifyEqual(size(expanded, 1), 3);
            t.verifySize(basis{1}, [4 3]);
            delete(t.NativePath);
            t.verifyEqual(ulmo.steric.steric2slept(args{:}, truncation = 3), expanded);
            t.verifyEqual(ulmo.steric.steric2slept(args{:}, truncation = "Shannon+ties"), expanded);
            t.verifyEqual(ulmo.steric.steric2slept(args{:}), ordinary);
        end

        function decimalDomainCacheReadsWithoutNativeInput(t)
            % Decimal IDs must remain intact during automatic cache discovery.
            domain = ulmo.GeoRegion('satlantic', Buffer = .5, DefaultParams = true, Latlim = [-60, 60]);
            t.assertTrue(contains(domain.Id, '0.5'));
            expected = ulmo.steric.steric2slept('EN4c14', domain, 0, BeQuiet = 1);
            path = t.cachePath;
            original = readbinary(path);
            delete(t.NativePath);
            % Both explicit and inferred truncation must read the existing file.
            explicit = ulmo.steric.steric2slept('EN4c14', domain, 0, truncation = 1, SaveData = false, BeQuiet = 1);
            t.verifyEqual(explicit, expected);
            [actual, dates] = ulmo.steric.steric2slept('EN4c14', domain, 0, SaveData = false, BeQuiet = 1);
            t.verifyEqual(actual, expected);
            t.verifyEqual(dates, t.Data.dates.');
            t.verifyEqual(readbinary(path), original);
            t.verifyNumElements(dir(fullfile(fileparts(path), '*.nc')), 1);
        end

        function agreesWithLoaderThenFit(t, temporal)
            % Difference components must subtract separately processed source grids.
            t.Data.thermostericSl(2, 2, 1:9) = NaN;
            t.Data.shallowThermostericSl(2, 2, 1:9) = NaN;
            t.Data.deepThermostericSl(2, 2, 1:9) = NaN;
            t.Data.shallowStericSl(3, 3, 3:8) = NaN;
            t.Data.stericSl(3, 3, 3:8) = NaN;
            t.Data.deepStericSl(3, 3, 3:8) = NaN;
            t.Data.deepStericSl(4, 2, 2:5) = NaN;
            t.writeNative;
            step = temporal{1}; method = temporal{2};
            args = {'EN4c14', t.Polygon, 1, 'TimeStep', step};
            ulmo.steric.steric2slept(args{:}, truncation = 4, Interpolation = method, BeQuiet = 1);
            schema = buildFieldSchemaForTests(whos('-file', t.NativePath));

            for iField = find(schema.supported(:)).'
                [iType, iDepth] = ind2sub(size(schema.supported), iField);
                [c, dates, basis, h, constant] = ulmo.steric.steric2slept(args{:}, ...
                    Component = schema.components(iType), Depth = schema.depths(iDepth), ...
                    truncation = 4, Interpolation = method, BeQuiet = 1);
                fit = readCachedFit(t.cachePath, replace(schema.meanNames(iType, iDepth), 'Gmsl', 'Slept'));
                [grid, ~, expectedDates, lon, lat, expectedH] = ulmo.steric.steric2lonlatt('EN4c14', TimeStep = step, ...
                    Component = schema.components(iType), Depth = schema.depths(iDepth), Interpolation = method, ...
                    OutputFormat = 'ndgrid', SaveData = false, BeQuiet = 1);
                [expected, expectedFit] = t.fitReference(grid, lon, lat, basis);
                t.verifyEqual(c, expected, AbsTol = 2e-10);
                t.verifyEqual(dates, expectedDates);
                t.verifyEqual(h, expectedH, AbsTol = 1e-12);
                t.verifyEqual(fit.nObs, expectedFit.nObs(:));
                t.verifyEqual(fit.residualRms, expectedFit.residualRms(:), AbsTol = 2e-10);
                t.verifyEqual(constant, basis{1}(1, :).');
            end
        end

        function projectsFromProcessedGridCacheWithoutNativeFile(t)
            % The gridded loader can supply a projection from an offline product.
            [grid, ~, dates, lon, lat, halo] = ulmo.steric.steric2lonlatt('EN4c14', TimeStep = 'midmonth', ...
                Component = 'non-halosteric', Depth = 'deep', OutputFormat = 'ndgrid', BeQuiet = true);
            delete(t.NativePath);

            basis = {eye(4), ones(4, 1), 4};
            [coefficients, actualDates, ~, actualHalo] = ulmo.steric.steric2slept('EN4c14', ...
                t.Polygon, 1, TimeStep = 'midmonth', Component = 'non-halosteric', Depth = 'deep', ...
                GVN = basis, SaveData = false, BeQuiet = 1);
            t.verifyEqual(coefficients, t.fitReference(grid, lon, lat, basis), AbsTol = 2e-10);
            t.verifyEqual(actualDates, dates);
            t.verifyEqual(actualHalo, halo);
        end

        function completeCacheAndEpochColumns(t, refresh)
            % One selected output still creates every supported field/diagnostic.
            args = {'EN4c14', t.Polygon, 1};
            first = ulmo.steric.steric2slept(args{:}, truncation = 4, BeQuiet = 1);
            path = t.cachePath;
            info = ncinfo(path);
            names = string({info.Variables.Name});
            t.verifyEqual(nnz(endsWith(names, 'Slept')), 16); % 15 fields + constant.
            t.verifyEqual(sort(names(endsWith(names, 'Gmsl'))), ...
                ["deepHalostericGmsl", "halostericGmsl", "shallowHalostericGmsl"]);
            t.verifyEqual(nnz(endsWith(names, '_nObs')), 15);
            t.verifyClass(ncread(path, 'stericSlept_nObs'), 'double');
            t.verifyEqual(string({ncinfo(path, 'stericSlept').Dimensions.Name}), ["mode", "time"]);
            t.verifyEqual(ncread(path, 'stericSlept'), first);
            t.verifyEqual(ncreadatt(path, 'stericSlept', 'units'), 'm');
            t.verifyEqual(ncreadatt(path, 'constantSlept', 'units'), '1');
            t.verifyEqual(ncread(path, 'mode'), (1:4).');
            t.verifyEqual(ncreadatt(path, 'time', 'standard_name'), 'time');
            t.verifyNotEmpty(ncreadatt(path, '/', 'date_created'));
            original = readbinary(path);
            if ~refresh, delete(t.NativePath); end
            [c, dates, basis, h, constant] = ulmo.steric.steric2slept(args{:}, ...
                t.Data.dates([5 15]), truncation = 4, ForceNew = refresh, ...
                Unit = 'mm', BeQuiet = 1);
            expectedH = 1000 * ncread(path, 'halostericGmsl', 5, 11).';
            expected = 1000 * first(:, 5:15);
            t.verifyEqual(c, expected, AbsTol = 1e-9);
            t.verifyEqual(h, expectedH, AbsTol = 1e-10);
            t.verifyEqual(dates, t.Data.dates(5:15).');
            t.verifyLessThan(max(ncread(path, 'stericSlept_residualRms', 5, 11)), 1e-11);
            t.verifyEqual(constant, basis{1}(1, :).');

            % Empty and singleton selections preserve the mode and time axes.
            for limits = {datetime(2010, [1 2], 1), t.Data.dates(5) + seconds([-1 1])}
                [c, dates, ~, h] = ulmo.steric.steric2slept(args{:}, limits{1}, ...
                    truncation = 4, ForceNew = refresh, SaveData = false, BeQuiet = 1);
                selected = t.Data.dates >= limits{1}(1) & t.Data.dates <= limits{1}(2);
                t.verifyEqual(dates, t.Data.dates(selected).');
                t.verifyEqual(c, first(:, selected), AbsTol = 1e-10);
                t.verifySize(h, [1, nnz(selected)]);
            end

            if ~refresh, t.verifyEqual(readbinary(path), original); end
            t.verifyNumElements(dir(fullfile(fileparts(path), '*.nc')), 1);
        end

        function forceRefreshUpdatesAllFieldsAndMeans(t)
            args = {'EN4c14', t.Polygon, 0, 'TimeStep', 'midmonth'};
            first = ulmo.steric.steric2slept(args{:}, BeQuiet = 1);
            path = t.cachePath;
            previous = ncread(path, 'deepHalostericSlept');
            oldMean = ncread(path, 'deepHalostericGmsl');
            schema = buildFieldSchemaForTests(whos('-file', t.NativePath));
            data = t.Data;

            for name = schema.gridNames(schema.available).'
                data.(name) = 2 * data.(name);
            end

            % Keep saved means stale to prove ForceNew reaches the native reader.
            save(t.NativePath, '-struct', 'data', '-append');
            t.verifyEqual(ulmo.steric.steric2slept(args{:}, BeQuiet = 1), first);
            actual = ulmo.steric.steric2slept(args{:}, ForceNew = true, BeQuiet = 1);
            t.verifyEqual(actual, 2 * first, AbsTol = 1e-11);
            t.verifyEqual(ncread(path, 'deepHalostericSlept'), 2 * previous, AbsTol = 1e-11);
            t.verifyEqual(ncread(path, 'deepHalostericGmsl'), 2 * oldMean, AbsTol = 1e-12);
            native = load(t.NativePath, 'deepHalostericGmsl');
            t.verifyEqual(native.deepHalostericGmsl, 2 * stericgmslExpected(t.Data), AbsTol = 1e-12);
        end

        function cacheHitUsesSavedModeCount(t)
            args = {'EN4c14', t.Polygon, 1, 'TimeStep', 'midmonth', 'BeQuiet', 1};
            [full, ~, fullBasis] = ulmo.steric.steric2slept(args{:}, truncation = "all");
            [c, dates, basis] = ulmo.steric.steric2slept(args{:}, truncation = "Shannon");
            J = max(1, round(fullBasis{3}));
            t.assertLessThan(J, 4);
            t.verifyEqual(basis, {fullBasis{1}(:, 1:J), fullBasis{2}(1:J), fullBasis{3}});
            delete(t.NativePath);

            reads = recordNcReads(t, "netcdf.getVar");
            [cached, time] = ulmo.steric.steric2slept(args{:});
            t.verifyEqual({cached, time}, {c, dates});
            t.verifyEqual(ulmo.steric.steric2slept(args{:}, truncation = 4), full);
            t.verifyEmpty(intersect(reads.names(), ["slep_basis", "slep_eigval"]));
            [~, ~, cachedBasis] = ulmo.steric.steric2slept(args{:}, truncation = J);
            t.verifyEqual(cachedBasis, basis);
            reads.verifySlab('slep_basis', [1 1], [4 J]);
            reads.verifySlab('slep_eigval');
        end

        function noWritesAndSuppliedBasis(t)
            args = {'EN4c14', t.Polygon, 1, 'TimeStep', days(7)};
            original = snapshot(t.Folder);
            [c, ~, basis, h, constant] = ulmo.steric.steric2slept(args{:}, ...
                GVN = {eye(4), ones(4, 1), 4}, SaveData = false, ForceNew = true, BeQuiet = 1);
            t.verifyEqual(snapshot(t.Folder), original);
            % Reorder and flip signs; C00 must use exactly those columns.
            G = eye(4); G = G(:, [3 1 4 2]); G(:, 2) = -G(:, 2);
            [other, ~, supplied, otherH, otherConstant] = ulmo.steric.steric2slept(args{:}, ...
                GVN = {G, (1:4).', 4}, SaveData = false, BeQuiet = 1);
            t.verifyEqual(supplied{1} * other, basis{1} * c, AbsTol = 1e-11);
            t.verifyEqual(otherH, h);
            t.verifyEqual(otherConstant, [0; -1; 0; 0]);
            t.verifyEqual(constant, [1; 0; 0; 0]);
            % In the identity basis, the correction changes only C00.
            corrected = c;
            corrected(1, :) = corrected(1, :) - h;
            t.verifyEqual(supplied{1} * (other - otherConstant * otherH), corrected, AbsTol = 1e-11);
            t.verifyEqual(snapshot(t.Folder), original);
            t.verifyError(@() ulmo.steric.steric2slept(args{:}, GVN = {2 * eye(4), ones(4, 1), 4}, ...
                SaveData = false, BeQuiet = 1), 'ULMO:prepareslepianbasis:Basis');
        end

        function noWritesComputedBasisAndCachedRebuild(t)
            args = {'EN4c14', t.Polygon, 1, 'TimeStep', 'midmonth'};
            original = snapshot(t.Folder);
            c = ulmo.steric.steric2slept(args{:}, SaveData = false, truncation = 4, BeQuiet = 1);
            t.verifyEqual(snapshot(t.Folder), original);
            saved = ulmo.steric.steric2slept(args{:}, truncation = 4, BeQuiet = 1);
            t.verifyEqual(c, saved, AbsTol = 1e-10);
            original = snapshot(t.Folder);
            rebuilt = ulmo.steric.steric2slept(args{:}, ForceNew = true, SaveData = false, truncation = 4, BeQuiet = 1);
            t.verifyEqual(rebuilt, saved, AbsTol = 1e-10);
            t.verifyEqual(snapshot(t.Folder), original);
            supplied = ulmo.steric.steric2slept(args{:}, GVN = {eye(4), ones(4, 1), 4}, SaveData = false, BeQuiet = 1);
            t.verifyNotEqual(supplied, saved);
            t.verifyEqual(snapshot(t.Folder), original);
        end

        function intermittentDeepObservationsRemainMissing(t)
            % Missing observations at a cell with deep coverage leave the fit.
            [x, y] = meshgrid(t.Data.lon, t.Data.lat);
            extra = 2 * cosd(2 * x) .* cosd(y) .^ 2;
            t.Data.deepStericSl = t.Data.deepStericSl + extra;
            t.Data.stericSl = t.Data.shallowStericSl + t.Data.deepStericSl;
            t.Data.deepStericSl(2:4, 1:2, 1:5) = NaN;
            t.writeNative;
            args = {'EN4c14', t.Polygon, 1};
            [full, ~, basis, ~, constant] = ulmo.steric.steric2slept(args{:}, truncation = 4, BeQuiet = 1);
            fullFit = readCachedFit(t.cachePath, "stericSlept");
            [deep, ~] = ulmo.steric.steric2slept(args{:}, truncation = 4, Depth = 'deep', BeQuiet = 1);
            deepFit = readCachedFit(t.cachePath, "deepStericSlept");
            shallow = ulmo.steric.steric2slept(args{:}, truncation = 4, Depth = 'shallow', BeQuiet = 1);
            t.verifyLessThan(deepFit.nObs(1:5), fullFit.nObs(1:5));
            t.verifyEqual(deepFit.nObs(6:end), fullFit.nObs(6:end));
            t.verifyEqual(full(:, 6:end), shallow(:, 6:end) + deep(:, 6:end), AbsTol = 1e-10);
            t.verifyEqual(constant, basis{1}(1, :).');
            [grid, ~, ~, lon, lat] = ulmo.steric.steric2lonlatt('EN4c14', Depth = 'deep', ...
                OutputFormat = 'ndgrid', SaveData = false, BeQuiet = 1);
            t.verifyTrue(all(isnan(grid(1:2, 2:4, 1:5)), 'all'));
            t.verifyEqual(deep, t.fitReference(grid, lon, lat, basis), AbsTol = 1e-10);
        end

        function absentDeepLayersCloseBeforeAveraging(t)
            % Cells that never have deep coverage contribute zero before
            % monthly averaging and retain the same fit cells as full depth.
            schema = buildFieldSchemaForTests(whos('-file', t.NativePath));

            for iType = 1:3
                deepName = schema.gridNames(iType, 3);
                shallowName = schema.gridNames(iType, 2);
                fullName = schema.gridNames(iType, 1);
                t.Data.(deepName)(2:4, 1:2, :) = 0;
                t.Data.(fullName) = t.Data.(shallowName) + t.Data.(deepName);
                t.Data.(deepName)(2:4, 1:2, :) = NaN;
            end

            t.writeNative;
            args = {'EN4c14', t.Polygon, 1, 'TimeStep', 'midmonth'};

            for type = schema.components
                [full, ~] = ulmo.steric.steric2slept(args{:}, Component = type, truncation = 4, BeQuiet = 1);
                fullFit = readCachedFit(t.cachePath, replace(schema.meanNames(schema.components == type, 1), 'Gmsl', 'Slept'));
                [shallow, ~] = ulmo.steric.steric2slept(args{:}, Component = type, Depth = 'shallow', truncation = 4, BeQuiet = 1);
                shallowFit = readCachedFit(t.cachePath, replace(schema.meanNames(schema.components == type, 2), 'Gmsl', 'Slept'));
                [deep, dates, basis, ~, constant] = ulmo.steric.steric2slept(args{:}, Component = type, Depth = 'deep', truncation = 4, BeQuiet = 1);
                deepFit = readCachedFit(t.cachePath, replace(schema.meanNames(schema.components == type, 3), 'Gmsl', 'Slept'));
                t.verifyEqual(full, shallow + deep, AbsTol = 1e-10);
                t.verifyEqual(deepFit.nObs, fullFit.nObs);
                t.verifyEqual(deepFit.areaFraction, shallowFit.areaFraction);
                t.verifyEqual(constant, basis{1}(1, :).');
                t.verifyNumElements(dates, 2);
            end

            % An independent temporal mean of the physically zero-filled deep grid.
            reference = t.Data.deepStericSl; reference(2:4, 1:2, :) = 0;
            reference = cat(3, mean(reference(:, :, 1:31), 3), mean(reference(:, :, 32:60), 3));
            reference = permute(reference, [2 1 3]);
            actual = ulmo.steric.steric2slept(args{:}, Depth = 'deep', truncation = 4, BeQuiet = 1);
            t.verifyEqual(actual, t.fitReference(reference, t.Data.lon, t.Data.lat, basis), AbsTol = 1e-10);
            % The supplied grids remain intact after fitting.
            stored = load(t.NativePath, 'deepStericSl');
            t.verifyEqual(stored.deepStericSl, t.Data.deepStericSl);
        end

        function deepFitsPreserveObservedDeepValues(t)
            % A supplied deep observation can enter the fit even when a
            % full-depth or upper-ocean observation is missing that epoch.
            t.Data.stericSl(2, 2, 1:5) = NaN;
            t.Data.shallowStericSl(3, 3, 1:5) = NaN;
            t.writeNative;
            [actual, ~, basis] = ulmo.steric.steric2slept('EN4c14', t.Polygon, 1, truncation = 4, Depth = 'deep', BeQuiet = 1);
            fit = readCachedFit(t.cachePath, "deepStericSlept");
            expectedGrid = permute(t.Data.deepStericSl, [2 1 3]);
            [expected, expectedFit] = t.fitReference(expectedGrid, t.Data.lon, t.Data.lat, basis);
            t.verifyEqual(actual, expected, AbsTol = 1e-10);
            t.verifyEqual(fit.nObs, expectedFit.nObs(:));
        end

        function constantProjectionWithTruncation(t)
            % Harmonic C00 projection differs from fitting ones regionally.
            G = [1; 1; 0; 0] / sqrt(2);
            args = {'EN4c14', t.Polygon, 1};
            [~, ~, basis, ~, constant] = ulmo.steric.steric2slept(args{:}, GVN = {G, 1, 1}, SaveData = false, BeQuiet = 1);
            t.verifyEqual(constant, 1 / sqrt(2), AbsTol = 1e-15);
            [x, y] = ndgrid(t.Data.lon, t.Data.lat);
            fitted = xyzs2slep(ones(numel(x), 1), x(:), y(:), t.Polygon, 1, ...
                GVN = basis, weight = cosd(y(:)));
            t.verifyGreaterThan(abs(fitted - constant), 0.001);
            t.Data.stericSl(2, 2, 1:6) = NaN;
            t.writeNative;
            [~, ~, ~, ~, other] = ulmo.steric.steric2slept(args{:}, GVN = basis, SaveData = false, BeQuiet = 1);
            t.verifyEqual(other, constant);
        end

        function emptyEpochAndFailurePreserveCache(t)
            schema = buildFieldSchemaForTests(whos('-file', t.NativePath));

            for name = schema.gridNames(schema.available).'
                t.Data.(name)(:, :, 1) = NaN;
            end

            t.writeNative;
            args = {'EN4c14', t.Polygon, 1};
            [c, ~] = ulmo.steric.steric2slept(args{:}, truncation = 4, BeQuiet = 1);
            fit = readCachedFit(t.cachePath, "stericSlept");
            t.verifyTrue(all(isnan(c(:, 1))));
            t.verifyEqual(fit.nObs(1), 0); t.verifyEqual(fit.areaFraction(1), 0);
            t.verifyTrue(isnan(fit.condNum(1)) && isnan(fit.residualRms(1)));
            path = t.cachePath; original = readbinary(path);
            value = t.Data.stericSl(3, 2, 2);
            t.Data.stericSl(:, :, 2) = NaN; t.Data.stericSl(3, 2, 2) = value;
            t.writeNative;
            t.verifyError(@() ulmo.steric.steric2slept(args{:}, truncation = 4, ForceNew = true, BeQuiet = 1), ...
            'ULMO:fitgriddedslepian:FitFailed');
            t.verifyEqual(readbinary(path), original);
            t.verifyNumElements(dir(fullfile(fileparts(path), '*.nc')), 1);
        end

        function failedWritePreservesCompleteCache(t)
            % Fail at the final timestamp so cleanup must remove a populated file.
            args = {'EN4c14', t.Polygon, 0};
            ulmo.steric.steric2slept(args{:}, BeQuiet = 1);
            path = t.cachePath;
            original = readbinary(path);
            folder = fullfile(t.Folder, 'writeFailure');
            package = fullfile(folder, '+ulmo', '+nc');
            mkdir(package);
            writelines(["function writeCreationTime(path)"; ...
                        "ncinfo(path, 'stericSlept');"; ...
                        "error('ULMO:test:WriteFailure','Injected NetCDF write failure.');"; "end"], ...
                fullfile(package, 'writeCreationTime.m'));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
            t.verifyError(@() ulmo.steric.steric2slept(args{:}, ForceNew = true, BeQuiet = 1), 'ULMO:test:WriteFailure');
            t.verifyEqual(readbinary(path), original);
            t.verifyNumElements(dir(fullfile(fileparts(path), '*.nc')), 1);
        end

        function unavailableFieldsAndZeroDeep(t)
            t.Data.deepStericSl(:) = 0;
            t.Data.stericSl = t.Data.shallowStericSl;
            t.Data.deepHalostericSl(:) = 0;
            t.Data.halostericSl = t.Data.shallowHalostericSl;
            t.writeNative;
            [deep, ~, ~, h] = ulmo.steric.steric2slept('EN4c14', t.Polygon, 0, Depth = 'deep', BeQuiet = 1);
            fit = readCachedFit(t.cachePath, "deepStericSlept");
            t.verifyEqual(deep, zeros(1, 60)); t.verifyEqual(h, zeros(1, 60));
            t.verifyGreaterThan(min(fit.nObs), 0);
            % A distinct product with only total still projects without a halo diagnostic.
            data = struct('lon', t.Data.lon, 'lat', t.Data.lat, 'dates', t.Data.dates, 'stericSl', t.Data.stericSl);
            path = ulmo.steric.buildFilePath('SIO');
            mkdir(fileparts(path));
            save(path, '-struct', 'data', '-v7.3');
            c = ulmo.steric.steric2slept('SIO', t.Polygon, 0, BeQuiet = 1);
            t.verifyError(@() ulmo.steric.steric2slept('SIO', t.Polygon, 0, Depth = 'full-depth', BeQuiet = 1), ...
            'ULMO:steric2slept:UnsupportedField');
            t.verifyEqual(ulmo.steric.steric2slept('SIO', t.Polygon, 0, Depth = 'shallow', BeQuiet = 1), c);
            t.verifySize(c, [1, 60]);
            t.verifyError(@() requestHalo('SIO', t.Polygon), 'ULMO:steric2slept:UnsupportedField');
            t.verifyError(@() ulmo.steric.steric2slept('SIO', t.Polygon, 0, Depth = 'deep', BeQuiet = 1), ...
            'ULMO:steric2slept:UnsupportedField');
        end

        function irregularDescendingCyclicGrid(t)
            % Native means and fits must exclude a duplicated cyclic endpoint.
            schema = buildFieldSchemaForTests(whos('-file', t.NativePath));
            t.Data.lat = [80; 45; 10; -5; -30; -80];
            t.Data.lon = [t.Data.lon; t.Data.lon(1) + 360];

            for name = schema.gridNames(schema.available).'
                value = t.Data.(name);
                t.Data.(name) = cat(2, value, value(:, 1, :));
            end

            t.writeNative;
            [c, ~] = ulmo.steric.steric2slept('EN4c14', t.Polygon, 0, BeQuiet = 1);
            fit = readCachedFit(t.cachePath, "stericSlept");
            [x, y] = ndgrid(t.Data.lon(1:end - 1), flip(t.Data.lat));
            mask = ulmo.region.regionmask(t.Polygon, x(:, 1), y(1, :), Format = 'ndgrid', SaveData = false, BeQuiet = true);
            lat = flip(t.Data.lat); d = diff(lat);
            edges = [lat(1) - d(1) / 2; (lat(1:end - 1) + lat(2:end)) / 2; lat(end) + d(end) / 2];
            w = repmat(diff(sind(max(-90, min(90, edges)))).', 12, 1);
            values = permute(t.Data.stericSl(end:-1:1, 1:end - 1, :), [2 1 3]);
            values = reshape(values, [], 60);
            expected = w(mask).' * values(mask(:), :) / sum(w(mask));
            t.verifyEqual(c, expected, AbsTol = 1e-11);
            t.verifyEqual(fit.nObs, repmat(nnz(mask), 60, 1));
            t.verifyEqual(ncreadatt(t.cachePath, '/', 'weighting'), 'spherical-midpoint-bands');
        end

        function textOptionsAcceptCharAndString(t)
            % Every text selector accepts either representation without conversion.
            args = {'EN4c14', t.Polygon, 0, 'TimeStep', days(7)};
            [c, dates, ~, h] = ulmo.steric.steric2slept(args{:}, Component = 'halosteric', ...
                Depth = 'shallow', Interpolation = 'LiNeAr', ...
                Unit = 'mm', BeQuiet = true);
            [actual, actualDates, ~, actualH] = ulmo.steric.steric2slept(args{:}, Component = "halosteric", ...
                Depth = "shallow", Interpolation = "linear", ...
                Unit = "mm", BeQuiet = 1, SaveData = 0);
            t.verifyEqual(actual, c);
            t.verifyEqual(actualDates, dates);
            t.verifyEqual(actualH, h);
            t.verifySize(h, [1, numel(dates)]);
            t.verifyClass(dates, 'datetime');
        end

        function interpolationValidationBelongsToInterpolator(t)
            % Native sampling does not use the method; fixed steps delegate it.
            args = {'EN4c14', t.Polygon, 0};
            ulmo.steric.steric2slept(args{:}, Interpolation = 'unused-method', BeQuiet = 1);
            expected = ulmo.steric.steric2slept(args{:}, TimeStep = days(7), Interpolation = 'linear', BeQuiet = 1);
            actual = ulmo.steric.steric2slept(args{:}, TimeStep = days(7), Interpolation = 'LiN', BeQuiet = 1);
            t.verifyEqual(actual, expected, AbsTol = 1e-12);
            expected = ulmo.steric.steric2slept(args{:}, TimeStep = days(7), Interpolation = 'mean', BeQuiet = 1);
            actual = ulmo.steric.steric2slept(args{:}, TimeStep = days(7), Interpolation = "MEAN", BeQuiet = 1);
            t.verifyEqual(actual, expected);

            try
                interptemporal(t.Data.dates, t.Data.stericSl, days(7), 'invalid-method');
                t.assertFail('The interpolation function must reject this method.');
            catch exception
                expectedId = exception.identifier;
            end

            t.verifyError(@() ulmo.steric.steric2slept(args{:}, TimeStep = days(7), ...
                Interpolation = 'invalid-method', BeQuiet = 1), expectedId);
        end

        function timeRangeUsesLoaderValidator(t)
            date = t.Data.dates(5);
            [~, selected] = ulmo.steric.steric2slept('EN4c14', t.Polygon, 0, [date, date], ...
                GVN = {1, 1, 1}, BeQuiet = 1);
            t.verifyEqual(selected, date);

            for limits = {t.Data.dates([6 5]), date, days(7), 7}
                t.verifyError(@() ulmo.steric.steric2slept('EN4c14', t.Polygon, 0, limits{1}), ...
                'ULMO:notValidTimeRange');
            end
        end

        function rangeSelectsCompleteMonthlyMeans(t)
            % A range inside January must return January's complete monthly mean.
            args = {'EN4c14', t.Polygon, 0};
            [c, dates, basis, h, constant] = ulmo.steric.steric2slept(args{:}, ...
                TimeStep = "midmonth", SaveData = false, BeQuiet = 1);
            t.assertNumElements(dates, 2);
            limits = repmat(dates(1), 1, 2);
            expected = {c(:, 1), dates(1), basis, h(1), constant};
            actual = cell(1, 5);
            [actual{:}] = ulmo.steric.steric2slept(args{:}, limits, TimeStep = "midmonth", BeQuiet = 1);
            t.verifyEqual(actual, expected);

            delete(t.NativePath);
            [actual{:}] = ulmo.steric.steric2slept(args{:}, convertTo(limits, 'datenum'), ...
                TimeStep = "midmonth", BeQuiet = 1);
            t.verifyEqual(actual, expected);
            [actual{:}] = ulmo.steric.steric2slept(args{:}, TimeStep = "midmonth", BeQuiet = 1);
            t.verifyEqual(actual, {c, dates, basis, h, constant});
        end

        function nativeQuarterlyAndCacheIdentity(t)
            % Native dates need not be monthly. Both caches use the same temporal key.
            schema = buildFieldSchemaForTests(whos('-file', t.NativePath));
            t.Data.dates = datetime(2020, [2; 5; 8; 11], 15);

            for name = schema.gridNames(schema.available).'
                t.Data.(name) = t.Data.(name)(:, :, 1:4);
            end

            t.writeNative;
            [~, dates] = ulmo.steric.steric2slept('EN4c14', t.Polygon, 0, BeQuiet = 1);
            t.verifyEqual(dates, t.Data.dates.');
            ulmo.steric.steric2slept('EN4c14', t.Polygon, 0, TimeStep = days(90), BeQuiet = 1);
            ulmo.steric.steric2slept('EN4c14', t.Polygon, 0, TimeStep = 90.25, BeQuiet = 1);
            files = dir(fullfile(fileparts(t.NativePath), 'SlepianExpansions', '*.nc'));
            t.verifyNumElements(files, 3);

            for iFile = 1:numel(files)
                file = files(iFile);
                timeConfig = ncreadatt(fullfile(file.folder, file.name), '/', 'temporalConfiguration');

                if strcmp(timeConfig, 'Tnative')
                    continue
                end

                gridName = sprintf('EN4c14-StericSeaLevel-%s.mat', timeConfig);
                t.verifyTrue(isfile(fullfile(fileparts(t.NativePath), gridName)));
            end

            ulmo.steric.steric2slept('EN4c14', t.Polygon, 0, TimeStep = days(90.25), BeQuiet = 1);
            t.verifyNumElements(dir(fullfile(files(1).folder, '*.nc')), 3);
        end
    end

    methods
        function writeNative(t)
            data = t.Data;
            save(t.NativePath, '-struct', 'data', '-v7.3');
        end

        function path = cachePath(t)
            files = dir(fullfile(fileparts(t.NativePath), 'SlepianExpansions', '*.nc'));
            t.assertNumElements(files, 1);
            path = fullfile(files.folder, files.name);
        end

        function [c, fit] = fitReference(t, grid, lon, lat, basis)
            [x, y] = ndgrid(lon, lat);
            mask = ulmo.region.regionmask(t.Polygon, lon, lat, Format = 'ndgrid', exteriorBuffer = 90, SaveData = false, BeQuiet = true);
            values = reshape(grid, [], size(grid, 3));
            [c, ~, ~, fit] = xyzs2slep(values(mask(:), :), x(mask), y(mask), t.Polygon, 1, ...
                GVN = basis, truncation = size(basis{1}, 2), weight = cosd(y(mask)), missingPolicy = 'omit');
        end
    end
end

function bytes = readbinary(path)
    fid = fopen(path, 'rb'); cleanup = onCleanup(@() fclose(fid));
    bytes = fread(fid, Inf, '*uint8');
end

function files = snapshot(folder)
    entries = dir(fullfile(folder, '**', '*'));
    entries = entries(~[entries.isdir]);
    files = cell(numel(entries), 2);

    for iFile = 1:numel(entries)
        path = fullfile(entries(iFile).folder, entries(iFile).name);
        files{iFile, 1} = erase(path, folder);
        files{iFile, 2} = readbinary(path);
    end
end

function requestHalo(product, domain)
    [~, ~, ~, h] = ulmo.steric.steric2slept(product, domain, 0, BeQuiet = 1); %#ok<ASGLU>
end

function expected = stericgmslExpected(data)
    weights = repmat(cosd(data.lat), 1, numel(data.lon));
    expected = reshape(sum(data.deepHalostericSl .* weights, [1 2]) / sum(weights, 'all'), [], 1);
end

%% READCACHEDFIT - Reads retained internal diagnostics for cache checks.
function fit = readCachedFit(path, field)
    fit = table();

    for name = ["nObs", "areaFraction", "condNum", "residualRms"]
        fit.(name) = ncread(path, field + "_" + name);
    end
end

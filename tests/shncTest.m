%% SHNCTEST - Tests harmonic storage and observes actual netCDF subset reads.
% A transparent NCREAD wrapper records requested slabs while delegating all
% I/O to MATLAB's original function. Tests use isolated temporary files.
%
% Created by
%   2026/10/31, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

classdef shncTest < matlab.unittest.TestCase

    properties
        Scratch
        Folder
        Labels = [0 0; 1 0; 1 1; 2 0; 2 1; 2 2]
    end

    methods (TestMethodSetup)

        function setup(testCase)
            testCase.Scratch = tempname;
            testCase.Folder = fullfile(testCase.Scratch, 'ESM', 'ESAESM2');
            mkdir(testCase.Folder);
            testCase.addTeardown(@() rmdir(testCase.Scratch, 's'));
            oldRoot = getenv('IFILES');
            setenv('IFILES', testCase.Scratch);
            testCase.addTeardown(@() setenv('IFILES', oldRoot));
        end

    end

    methods (Test)

        function signedOrderReadRequestsOnlyTheSelectedSlab(testCase)
            path = fullfile(testCase.Folder, 'modes.nc');
            ulmo.nc.writeTimeAxis(path, datetime(2000, 1, (1:3).'));
            ulmo.nc.writeShAxis(path, 2);
            ulmo.nc.writeShmodeVariable(path, 'gsm_stokes', ones(9, 3), ...
                LongName = 'GSM Stokes coefficients', Units = '1');
            testCase.recordReads();
            ulmo.nc.readShmodeVariable(path, 'gsm_stokes', TimeSlice = [1, 0]);
            testCase.verifyEmpty(readLog());
            ulmo.nc.readShmodeVariable(path, 'gsm_stokes', TimeSlice = [2, 1], Lmax = 1);
            calls = readLog();
            testCase.assertNumElements(calls, 1);
            testCase.verifyEqual(calls{1}(3:4), {[1, 2], [4, 1]});
        end

        function nativeReadsTimeFirstAndOnlyRequestedSlab(testCase)
            dates = datetime(2003, 1, 1) + hours((0:9)' * 6);
            path = fullfile(testCase.Folder, 'ESAESM2_O.nc');
            modes = reshape(1:90, 9, 10);
            ulmo.nc.writeTimeAxis(path, dates);
            ulmo.nc.writeShAxis(path, 2);
            ulmo.nc.writeShmodeVariable(path, "esm_stokes", modes);
            ulmo.nc.writeVariable(path, "equator_radius", 6378137);
            testCase.recordReads();
            [p, d] = esm2plmt('O', dates([3, 4]), '', 'Quantity', 'GRAV', ...
                'Loutput', 1, 'TimeFormat', 'datetime');
            testCase.verifyEqual(p(:, :, 3), modes([1, 3, 2], 3:4).');
            testCase.verifyEqual(p(:, :, 4), [zeros(2, 2), modes(4, 3:4).']);
            testCase.verifyEqual(d, dates(3:4));
            testCase.verifySlab('esm_stokes', [1, 3], [4, 2]);
            testCase.verifyNumElements(readLog(), 2);
        end

        function cacheHitReadsOnlySelectedEpochAndDegree(testCase)
            dates = [datetime(2003, 1, 16, 12, 0, 0); datetime(2003, 2, 15); datetime(2003, 3, 16, 12, 0, 0)];
            modes = reshape(1:27, 9, 3);
            path = fullfile(testCase.Folder, 'ESAESM2_O-Tmidmonth.nc');
            ulmo.nc.writeTimeAxis(path, dates);
            ulmo.nc.writeShAxis(path, 2);
            ulmo.nc.writeShmodeVariable(path, "esm_stokes", modes);
            ulmo.nc.writeVariable(path, "equator_radius", 6378137);
            testCase.recordReads();
            [p, d] = esm2plmt('O', [datetime(2003, 2, 1), datetime(2003, 2, 28)], ...
                'midmonth', 'Quantity', 'GRAV', 'Loutput', 1);
            testCase.verifyEqual(p(:, :, 3), modes([1, 3, 2], 2).');
            testCase.verifyEqual(p(:, :, 4), [0, 0, modes(4, 2)]);
            testCase.verifyEqual(d, dates(2));
            testCase.verifySlab('esm_stokes', [1, 2], [4, 1]);
            testCase.verifyNumElements(readLog(), 2);
        end

        function excessiveDegreeSkipsDataReads(testCase)
            % Invalid degrees must fail before reading native data or generating a cache.
            path = fullfile(testCase.Folder, 'ESAESM2_O.nc');
            ulmo.nc.writeTimeAxis(path, datetime(2003, 1, 1));
            ulmo.nc.writeShAxis(path, 1);
            ulmo.nc.writeShmodeVariable(path, "esm_stokes", ones(4, 1));
            testCase.recordReads();
            testCase.verifyError(@() esm2plmt("O", Quantity="GRAV"), 'ULMO:esm2plmt:InvalidPreparedData');
            ulmo.nc.writeVariable(path, "equator_radius", 6378137);
            testCase.verifyError(@() esm2plmt("O", Loutput=181), 'MATLAB:validators:mustBeLessThanOrEqual');
            testCase.verifyError(@() esm2plmt("O", [], "GRACE", Loutput=181), ...
                'MATLAB:validators:mustBeLessThanOrEqual');
            testCase.verifyEmpty(readLog());
        end

        function monthlyMeansReadFullRecordOnce(testCase)
            % January and March have samples. The April boundary is outside the last epoch.
            path = fullfile(testCase.Folder, 'ESAESM2_O.nc');
            time = [datetime(2004, 1, 1); datetime(2004, 1, 31, 18, 0, 0); ...
                    datetime(2004, 3, 1); datetime(2004, 4, 1)];
            ulmo.nc.writeTimeAxis(path, time);
            ulmo.nc.writeShAxis(path, 2);
            ulmo.nc.writeShmodeVariable(path, "esm_stokes", (1:9)' * [1, 3, 5, 9]);
            ulmo.nc.writeVariable(path, "equator_radius", 6378137);
            testCase.recordReads();
            [p, dates] = esm2plmt("O", [], "midmonth", Quantity="GRAV", Loutput=0, SaveData=false);
            testCase.verifyEqual(dates, datetime(2004, [1; 2; 3], [16; 15; 16], 12, 0, 0));
            testCase.verifyEqual(p(:, 1, 3), [2; NaN; 5]);
            calls = readLog();
            testCase.assertNumElements(calls, 2);
            testCase.verifySlab('esm_stokes', [1, 1], [9, Inf]);
        end

        function emptySelectionDoesNotReadCoefficientVariables(testCase)
            path = fullfile(testCase.Folder, 'ESAESM2_O.nc');
            date = datetime(2003, 1, 1);
            ulmo.nc.writeTimeAxis(path, date);
            ulmo.nc.writeShAxis(path, 2);
            ulmo.nc.writeShmodeVariable(path, "esm_stokes", ones(9, 1));
            ulmo.nc.writeVariable(path, "equator_radius", 6378137);
            testCase.recordReads();
            [p, d] = esm2plmt('O', date + days([1, 2]), '', 'Quantity', 'SD');
            testCase.verifySize(p, [0, 6, 4]);
            testCase.verifyEmpty(d);
            calls = readLog();
            testCase.assertNumElements(calls, 1);
            testCase.verifyEqual(string(calls{1}{2}), "time");
        end

        function singletonAndMultipleEpochsRoundTripExactly(testCase)

            for n = [1, 3]
                path = fullfile(testCase.Folder, "roundtrip" + n + ".nc");
                c = reshape((1:12 * n) * pi, 6, 2, n);
                c(3, 2, 1) = NaN;
                dates = datetime(1999, 12, 31, 12, 0, 0) + seconds((0:n - 1)' * 43201.5);
                writeshnc(path, c, c .^ 2, dates, 'POT', 'Labels', testCase.Labels);
                [actual, sigma, actualDates, labels] = readshnc(path, 'OutputFormat', 'compact');
                testCase.verifyEqual(actual, c);
                testCase.verifyEqual(sigma, c .^ 2);
                testCase.verifyEqual(actualDates, dates);
                testCase.verifyEqual(ncreadatt(path, 'time', 'standard_name'), 'time');
                testCase.verifyEqual(labels, testCase.Labels);
                info = ncinfo(path, 'coefficients');
                testCase.verifyEqual({info.Dimensions.Name}, {'lm', 'cs', 'time'});
                testCase.verifyEqual(info.Size, [6, 2, n]);
                testCase.verifyEqual(info.Datatype, 'double');
                testCase.verifyClass(ncread(path, 'degree'), 'uint16');
                testCase.verifyEqual(ncread(path, 'cs'), uint8([0; 1]));
            end

        end

        function defaultReadRestoresLmcosiForSelectedSlab(testCase)
            path = fullfile(testCase.Folder, 'default-layout.nc');
            dates = datetime(2003, 1, 1) + days((0:2)');
            c = reshape(1:36, 6, 2, 3);
            writeshnc(path, c, [], dates, 'GRAV', 'Labels', testCase.Labels);
            testCase.recordReads();
            [plmt, sigma, selected, labels] = readshnc(path, dates([2, 3]), 1);
            testCase.verifySize(plmt, [3, 4, 2]);
            testCase.verifyEqual(plmt(:, 1:2, :), repmat(testCase.Labels(1:3, :), 1, 1, 2));
            testCase.verifyEqual(plmt(:, 3:4, :), c(1:3, :, 2:3));
            testCase.verifyEqual(sigma(:, 1:2, :), plmt(:, 1:2, :));
            testCase.verifyTrue(all(isnan(sigma(:, 3:4, :)), 'all'));
            testCase.verifyEqual(selected, dates(2:3));
            testCase.verifyEqual(labels, testCase.Labels(1:3, :));
            testCase.verifySlab('coefficients', [1, 1, 2], [3, 2, 2]);
        end

        function defaultEmptyReadKeepsLmcosiShapeWithoutCoefficientIO(testCase)
            path = fullfile(testCase.Folder, 'empty-lmcosi.nc');
            date = datetime(2003, 1, 1);
            writeshnc(path, ones(6, 2), [], date, 'GRAV', 'Labels', testCase.Labels);
            testCase.recordReads();
            [plmt, sigma, dates] = readshnc(path, date + days([1, 2]));
            testCase.verifySize(plmt, [6, 4, 0]);
            testCase.verifySize(sigma, [6, 4, 0]);
            testCase.verifyEmpty(dates);
            names = cellfun(@(args) string(args{2}), readLog());
            testCase.verifyFalse(any(ismember(names, ["coefficients", "uncertainty"])));
        end

        function writerInfersLabelsAndMatchesCompactStorage(testCase)

            for n = [1, 3]
                dates = datetime(2003, 1, 1) + days((0:n - 1)');
                c = reshape((1:12 * n) * pi, 6, 2, n);
                c(2, 1, 1) = NaN;
                labels = repmat(testCase.Labels, 1, 1, n);
                plmt = cat(2, labels, c);
                sigma = cat(2, labels, abs(c) / 10);
                fullPath = fullfile(testCase.Folder, "lmcosi" + n + ".nc");
                compactPath = fullfile(testCase.Folder, "compact" + n + ".nc");
                writeshnc(fullPath, plmt, sigma, dates, 'SD');
                writeshnc(compactPath, c, abs(c) / 10, dates, 'SD', 'Labels', testCase.Labels);
                [actual, errors] = readshnc(fullPath);
                testCase.verifyEqual(actual, plmt);
                testCase.verifyEqual(errors, sigma);

                for variable = ["degree", "order", "coefficients", "uncertainty", "time"]
                    testCase.verifyEqual(ncread(fullPath, variable), ncread(compactPath, variable));
                end

            end

        end

        function readsOnlyRequestedTimeCoordinates(testCase)
            path = fullfile(testCase.Folder, 'epochs.nc');
            dates = datetime(2003, 1, 1) + days((0:2)');
            bounds = [dates - hours(12), dates + hours(12)];
            ulmo.nc.writeTimeAxis(path, dates, bounds);
            ncwriteatt(path, 'time', 'units', 'seconds since 2000-01-01 00:00:00 UTC');
            testCase.recordReads();
            testCase.verifyEqual(ulmo.nc.readTimeAxis(path), dates);
            testCase.verifyEqual(ulmo.nc.readTimeBound(path, 2, 1), bounds(2, :));
            testCase.verifySlab('time_bounds', [1, 2], [2, 1]);
        end

        function recordsCreationTimeThroughBothWriters(testCase)
            date = datetime(2003, 1, 1);
            direct = fullfile(testCase.Folder, "direct.nc");
            written = fullfile(testCase.Folder, "written.nc");
            before = posixtime(datetime('now', 'TimeZone', 'UTC'));
            createshnc(direct, testCase.Labels, date, 'GRAV');
            writeshnc(written, [testCase.Labels, ones(6, 2)], [], date, 'GRAV');
            after = posixtime(datetime('now', 'TimeZone', 'UTC'));

            for path = [direct, written]
                testCase.verifyEmpty(ncinfo(path, 'creation_time').Dimensions);
                created = ncread(path, 'creation_time');
                testCase.verifyClass(created, 'double');
                testCase.verifyGreaterThanOrEqual(created, before);
                testCase.verifyLessThanOrEqual(created, after);
                testCase.verifyEqual(ncreadatt(path, 'creation_time', 'units'), ...
                    'seconds since 1970-01-01 00:00:00 UTC');
            end
        end

        function attributesAcceptMixedTextNamesThroughBothWriters(testCase)
            date = datetime(2003, 1, 1);
            attrs = {"equatorRadius", 6378137, 'source', 'ESAESM2', "versions", int16([1, 2])};
            direct = fullfile(testCase.Folder, 'attributes.nc');
            createshnc(direct, testCase.Labels, date, 'GRAV', 'Attributes', attrs);
            written = fullfile(testCase.Folder, 'written-attributes.nc');
            plmt = [testCase.Labels, ones(6, 2)];
            writeshnc(written, plmt, [], date, 'GRAV', 'Attributes', attrs);

            for file = [string(direct), string(written)]
                testCase.verifyEqual(ncreadatt(file, '/', 'equatorRadius'), 6378137);
                testCase.verifyEqual(ncreadatt(file, '/', 'source'), 'ESAESM2');
                testCase.verifyEqual(ncreadatt(file, '/', 'versions'), int16([1, 2]));
                testCase.verifyEqual(ncreadatt(file, '/', 'coefficientUnit'), 'GRAV');
            end

        end

        function malformedAttributesAreRejectedBeforeCreation(testCase)
            path = fullfile(testCase.Folder, 'invalid-attributes.nc');
            date = datetime(2003, 1, 1);

            for attributes = {{'source'}, {'', 1}, {'source', 1, "source", 2}, {'coefficientUnit', 'SD'}}
                testCase.verifyError(@() createshnc(path, testCase.Labels, date, 'GRAV', ...
                    'Attributes', attributes{1}), 'ULMO:createshnc:InvalidAttributes');
                testCase.verifyFalse(isfile(path));
            end

        end

        function invalidLabelsAndAttributesPreserveExistingFile(testCase)
            path = fullfile(testCase.Folder, 'preserved.nc');
            dates = datetime(2003, 1, 1) + days((0:1)');
            good = cat(2, repmat(testCase.Labels, 1, 1, 2), ones(6, 2, 2));
            writeshnc(path, good, [], dates, 'GRAV');
            changed = good;
            changed(1, 1, 2) = 1;
            testCase.verifyError(@() writeshnc(path, changed, [], dates, 'GRAV'), ...
            'ULMO:writeshnc:InvalidLabels');
            testCase.verifyError(@() writeshnc(path, good, changed, dates, 'GRAV'), ...
            'ULMO:writeshnc:InvalidLabels');
            testCase.verifyError(@() writeshnc(path, good, [], dates, 'GRAV', ...
                'Labels', testCase.Labels + 1), 'ULMO:writeshnc:InvalidLabels');
            testCase.verifyError(@() writeshnc(path, ones(6, 2, 2), [], dates, 'GRAV'), ...
            'ULMO:writeshnc:InvalidLabels');
            testCase.verifyError(@() writeshnc(path, good, [], dates, 'GRAV', ...
                'Attributes', {'source'}), 'ULMO:createshnc:InvalidAttributes');
            testCase.verifyEqual(readshnc(path), good);
            testCase.verifyNumElements(dir(fullfile(testCase.Folder, '*.nc')), 1);
        end

        function uncertaintyAxesMustMatchEvenWhenSizesAgree(testCase)
            path = fullfile(testCase.Folder, 'wrong-axes.nc');
            dates = datetime(2003, 1, 1) + days((0:5)');
            createshnc(path, testCase.Labels, dates, 'GRAV');
            nccreate(path, 'uncertainty', 'Dimensions', {'time', 6, 'cs', 2, 'lm', 6});
            testCase.verifyError(@() readshnc(path), 'ULMO:readshnc:InvalidDimensions');
        end

        function exclusiveUpperBoundOmitsNextEpochSample(testCase)
            dates = datetime(2003, 1, 1) + hours([0; 6; 12]);
            path = fullfile(testCase.Folder, 'bounds.nc');
            writeshnc(path, ones(6, 2, 3), [], dates, 'GRAV', 'Labels', testCase.Labels);
            [c, ~, d] = readshnc(path, dates([1, 3]), [], 'EndExclusive', true, 'OutputFormat', 'compact');
            testCase.verifySize(c, [6, 2, 2]);
            testCase.verifyEqual(d, dates(1:2));
        end

    end

    methods (Test)

        function compactReadSelectsCoefficientAndUncertaintySlabs(testCase)
            dates = datetime(2003, 1, 1) + days((0:2)');
            c = reshape(1:36, 6, 2, 3);
            path = fullfile(testCase.Folder, 'slabs.nc');
            writeshnc(path, c, c / 10, dates, 'GRAV', 'Labels', testCase.Labels);
            testCase.recordReads();
            [p, s, d] = readshnc(path, dates(2) + hours([-1 1]), 1, 'OutputFormat', 'compact');
            testCase.verifyEqual(p, c(1:3, :, 2));
            testCase.verifyEqual(s, c(1:3, :, 2) / 10);
            testCase.verifyEqual(d, dates(2));
            testCase.verifySlab('coefficients', [1, 1, 2], [3, 2, 1]);
            testCase.verifySlab('uncertainty', [1, 1, 2], [3, 2, 1]);
        end

    end

    methods (Access = private)

        function recordReads(testCase)
            global ULMO_NC_READ_LOG ULMO_ORIGINAL_NCREAD
            ULMO_NC_READ_LOG = {};
            ULMO_ORIGINAL_NCREAD = @ncread;
            shadow = fullfile(testCase.Scratch, 'spy');
            mkdir(shadow);
            fid = fopen(fullfile(shadow, 'ncread.m'), 'w');
            fprintf(fid, '%s\n', ...
                'function result = ncread(varargin)', ...
                'global ULMO_NC_READ_LOG ULMO_ORIGINAL_NCREAD', ...
                'ULMO_NC_READ_LOG{end + 1} = varargin;', ...
                'result = ULMO_ORIGINAL_NCREAD(varargin{:});', ...
            'end');
            fclose(fid);
            oldPath = path;
            addpath(shadow, '-begin');
            testCase.addTeardown(@() path(oldPath));
            testCase.addTeardown(@() clearReadLog());
        end

        function verifySlab(testCase, variable, start, count)
            calls = readLog();
            names = cellfun(@(args) string(args{2}), calls);
            testCase.verifyEqual(names(1), "time");
            calls = calls(names == string(variable));
            testCase.assertNumElements(calls, 1);
            testCase.verifyEqual(calls{1}{3}, start);
            testCase.verifyEqual(calls{1}{4}, count);
        end

    end

end

function calls = readLog()
    global ULMO_NC_READ_LOG
    calls = ULMO_NC_READ_LOG;
end

function clearReadLog()
    clear global ULMO_NC_READ_LOG ULMO_ORIGINAL_NCREAD
end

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
            [p, d] = esm2plmt('O', dates([3, 4]), '', 'Quantity', 'GRAV', 'Loutput', 1);
            testCase.verifyEqual(p(:, :, 3), modes([1, 3, 2], 3:4).');
            testCase.verifyEqual(p(:, :, 4), [zeros(2, 2), modes(4, 3:4).']);
            testCase.verifyEqual(d, dates(3:4));
            testCase.verifySlab('esm_stokes', [1, 3], [4, 2]);
            testCase.verifyEqual(readVariableNames(), ["time", "equator_radius", "esm_stokes"]);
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
            testCase.verifyEqual(readVariableNames(), ["time", "equator_radius", "esm_stokes"]);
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
            testCase.verifyEqual(readVariableNames(), ["time", "equator_radius", "esm_stokes"]);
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
            testCase.verifyEqual(readVariableNames(), ["time", "equator_radius"]);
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

function names = readVariableNames()
    names = cellfun(@(args) string(args{2}), readLog());
end

function clearReadLog()
    clear global ULMO_NC_READ_LOG ULMO_ORIGINAL_NCREAD
end

%% IMPORTDT2024TEST - Checks the daily DUACS importer with packed multi-day subsets.
%
% Last modified
%   2026/12/26, En-Chi Lee (williameclee@gmail.com)

classdef importDt2024Test < matlab.unittest.TestCase
    methods (TestMethodSetup)
        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            for folder = [string(root), fullfile(root, "toolbox"), fullfile(root, "aux"), ...
                    fullfile(root, "aux", "validation")]
                testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
            end
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', pwd));
            mkdir('input');
        end
    end

    methods (Test)
        function readsPackedFieldsByDate(testCase)
            % Source slices can be out of order. Only the anomaly overlaps.
            dates = [18262 18263 18265 18266];
            fill = int32(-2147483647);
            sla = reshape(int32(-12:11), 3, 2, []);
            sla(1, 2, 1) = fill;
            sla(:, :, 3) = fill;
            err = reshape(int32(1:24), 3, 2, []);
            err(2, 1, 2) = fill;
            order = [4 2 3];
            writeSubset("sla", "a", dates(order), sla(:, :, order));
            writeSubset("sla", "b", dates(1:2), sla(:, :, 1:2));
            writeSubset("err_sla", "a", dates(1:3), err(:, :, 1:3));
            writeSubset("err_sla", "b", dates(4), err(:, :, 4));
            [messages, path] = evalc('ulmo.ssh.importDt2024("input", BeQuiet=true)');
            testCase.verifyEmpty(messages);
            testCase.verifyEqual(path, fullfile(pwd, "SSH", "DT2024.nc"));
            [time, bounds] = ulmo.nc.readTimeCoordinate(path);
            testCase.verifyEqual(time, datetime(2000, 1, 1) + days([0; 1; 3; 4]));
            testCase.verifyEmpty(bounds);
            testCase.verifyNotEmpty(ulmo.nc.readCreationTime(path));
            testCase.verifyEqual(ncreadatt(path, 'ssh', 'ancillary_variables'), 'ssh_std');
            for name = ["ssh", "ssh_std"]
                info = ncinfo(path, name);
                testCase.verifyEqual({info.Dimensions.Name}, {'lat', 'lon', 'time'});
                testCase.verifyEqual(info.Size, [2 3 4]);
                testCase.verifyEqual(info.ChunkSize, [2 3 1]);
                testCase.verifyGreaterThan(info.DeflateLevel, 0);
                testCase.verifyEqual(ncreadatt(path, name, 'data_type'), 'single');
                testCase.verifyEqual(info.Datatype, 'int32');
                testCase.verifyEqual(info.FillValue, fill);
                testCase.verifyEqual(ncreadatt(path, name, 'scale_factor'), 1e-4);
                testCase.verifyEqual(ncreadatt(path, name, 'units'), 'm');
            end

            % Read the stored integers directly, including the source fill values.
            ncId = netcdf.open(path, 'NOWRITE');
            closeFile = onCleanup(@() netcdf.close(ncId));
            testCase.verifyEqual(netcdf.getVar(ncId, netcdf.inqVarID(ncId, 'ssh')), permute(sla, [2 1 3]));
            testCase.verifyEqual(netcdf.getVar(ncId, netcdf.inqVarID(ncId, 'ssh_std')), permute(err, [2 1 3]));
            clear closeFile

            % Decode both native fields in metres before casting to the declared precision.
            [ssh, sshStd, actual, lon, lat, timeInfo] = ulmo.ssh.ssh2lonlatt("DT2024", time([2 4]), BeQuiet=true);
            testCase.verifyEqual(actual, time(2:4).');
            testCase.verifyEqual(timeInfo.timeBound, NaT(2, 0));
            testCase.verifyFalse(timeInfo.isTimeMean);
            testCase.verifyEqual(lon, single([-0.0625 0.0625 0.1875]));
            testCase.verifyEqual(lat, single([-0.0625; 0.0625]));
            expected = permute(double(sla), [2 1 3]);
            expected(expected == fill) = NaN;
            expectedStd = permute(double(err), [2 1 3]);
            expectedStd(expectedStd == fill) = NaN;
            testCase.verifyEqual(ncread(path, 'ssh'), expected * 1e-4);
            testCase.verifyEqual(ncread(path, 'ssh_std'), expectedStd * 1e-4);
            testCase.verifyClass(ssh, 'single');
            testCase.verifyClass(sshStd, 'single');
            testCase.verifyEqual(ssh, single(expected(:, :, 2:4) * 1e-4));
            testCase.verifyEqual(sshStd, single(expectedStd(:, :, 2:4) * 1e-4));
        end

        function preservesDecodedMeansAndRmsOnCacheHits(testCase)
            % Each field has its own missing sample in the second two-day window.
            dates = 18262:18265;
            fill = int32(-2147483647);
            sla = reshape(int32(-12:11), 3, 2, 4);
            err = reshape(int32(1:24), 3, 2, 4);
            sla(1, 2, 3) = fill;
            err(3, 1, 4) = fill;
            writeSubset("sla", "a", dates, sla);
            writeSubset("err_sla", "a", dates, err);
            path = ulmo.ssh.importDt2024("input", BeQuiet = true);

            % Average in metres on the native grid before converting to millimetres.
            height = single(double(sla) * 1e-4);
            sigma = single(double(err) * 1e-4);
            height(sla == fill) = NaN;
            sigma(err == fill) = NaN;
            expected = mean(height(:, :, 3:4), 3, 'omitmissing') * 1000;
            expectedStd = sqrt(mean(sigma(:, :, 3:4).^2, 3, 'omitmissing')) * 1000;
            target = datetime(2000, 1, 4);
            args = {'DT2024', [target target], 'TimeStep', days(2), 'Interpolation', 'mean', ...
                'OutputFormat', 'ndgrid', 'Unit', 'mm', 'BeQuiet', true};
            [ssh, sshStd, time, lon, lat] = ulmo.ssh.ssh2lonlatt(args{:});
            testCase.verifyEqual(ssh, expected);
            testCase.verifyEqual(sshStd, expectedStd);
            testCase.verifyEqual(time, target);
            testCase.verifyEqual(lon, single([-0.0625; 0.0625; 0.1875]));
            testCase.verifyEqual(lat, single([-0.0625 0.0625]));

            delete(path);
            [cached, cachedStd, cachedTime] = ulmo.ssh.ssh2lonlatt(args{:}, SaveData = false);
            testCase.verifyEqual(cached, ssh);
            testCase.verifyEqual(cachedStd, sshStd);
            testCase.verifyEqual(cachedTime, time);
            for field = {ssh, sshStd, cached, cachedStd}
                testCase.verifyClass(field{1}, 'single');
            end
        end

        function replacesOnlyAfterSuccess(testCase)
            % A conflict in the second field must leave the old aggregate intact.
            maps = ones(3, 2, 2, 'int32');
            writeSubset("sla", "a", [1 2], maps);
            writeSubset("err_sla", "a", [1 2], maps);
            path = ulmo.ssh.importDt2024("input");
            writeSubset("sla", "b", [2 3], maps);
            maps(1, 1, 1) = 2;
            second = writeSubset("err_sla", "b", [2 3], maps);
            testCase.verifyError(@() ulmo.ssh.importDt2024("input"), ...
                'ULMO:importDt2024:ConflictingMaps');
            testCase.verifyEqual(ncread(path, 'ssh'), 1e-4 * ones(2, 3, 2));
            testCase.verifyEqual(ncread(path, 'ssh_std'), 1e-4 * ones(2, 3, 2));
            testCase.verifyEqual({dir(fullfile('SSH', '*.nc')).name}, {'DT2024.nc'});
            ncwrite(second, 'err_sla', 1e-4 * ones(3, 2, 2));
            testCase.verifyEqual(ulmo.ssh.importDt2024("input"), path);
            testCase.verifyEqual(ncread(path, 'ssh_std'), 1e-4 * ones(2, 3, 3));
        end

        function rejectsInconsistentCoordinates(testCase)
            % The two fields must refer to the same dates and grid cells.
            runImport = @() ulmo.ssh.importDt2024("input");
            maps = ones(3, 2, 2, 'int32');
            writeSubset("sla", "a", [1 2], maps);
            testCase.verifyError(runImport, 'ULMO:importDt2024:MissingData');
            err = writeSubset("err_sla", "a", [1 3], maps);
            testCase.verifyError(runImport, 'ULMO:importDt2024:InvalidTime');
            ncwrite(err, 'time', [1; 2]);
            ncwrite(err, 'latitude', [-1; 1]);
            testCase.verifyError(runImport, 'ULMO:importDt2024:InvalidGrid');
            testCase.verifyEmpty(dir(fullfile('SSH', '*.nc')));
        end

        function checksUnitsOnFirstFileOfEachField(testCase)
            % Reject an incorrect time origin or mapping error unit.
            runImport = @() ulmo.ssh.importDt2024("input");
            maps = ones(3, 2, 'int32');
            sla = writeSubset("sla", "a", 1, maps);
            err = writeSubset("err_sla", "a", 1, maps);
            ncwriteatt(sla, 'time', 'units', 'days since 2000-01-01');
            testCase.verifyError(runImport, 'ULMO:importDt2024:InvalidUnits');
            ncwriteatt(sla, 'time', 'units', 'days since 1950-01-01');
            ncwriteatt(err, 'err_sla', 'units', 'cm');
            testCase.verifyError(runImport, 'ULMO:importDt2024:InvalidUnits');
        end

        function rejectsInconsistentPacking(testCase)
            % Aligned dates and coordinates isolate changes in integer packing.
            runImport = @() ulmo.ssh.importDt2024("input");
            maps = ones(3, 2, 'int32');
            writeSubset("sla", "a", 1, maps);
            second = writeSubset("sla", "b", 2, maps);
            err = writeSubset("err_sla", "a", [1 2], cat(3, maps, maps));
            ncwriteatt(second, 'sla', 'scale_factor', 0.01);
            testCase.verifyError(runImport, 'ULMO:importDt2024:InvalidPacking');
            ncwriteatt(second, 'sla', 'scale_factor', 1e-4);
            ncwriteatt(err, 'err_sla', 'add_offset', 1);
            testCase.verifyError(runImport, 'ULMO:importDt2024:InvalidPacking');
            testCase.verifyEmpty(dir(fullfile('SSH', '*.nc')));
        end

        function rejectsDirectoryTarget(testCase)
            % movefile must not place the temporary file inside a directory.
            maps = ones(3, 2, 'int32');
            writeSubset("sla", "a", 1, maps);
            writeSubset("err_sla", "a", 1, maps);
            mkdir(fullfile('SSH', 'DT2024.nc'));
            testCase.verifyError(@() ulmo.ssh.importDt2024("input"), ...
                'ULMO:importDt2024:OutputExists');
        end
    end
end

function path = writeSubset(name, suffix, dates, maps)
% Write raw integer maps before adding the scale factor.
prefix = "cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D_";
path = fullfile("input", prefix + name + "_" + suffix + ".nc");
nccreate(path, 'longitude', Dimensions = {'longitude', 3}, Datatype = 'single');
ncwrite(path, 'longitude', single([-0.0625; 0.0625; 0.1875]));
ncwriteatt(path, 'longitude', 'units', 'degrees_east');
nccreate(path, 'latitude', Dimensions = {'latitude', 2}, Datatype = 'single');
ncwrite(path, 'latitude', single([-0.0625; 0.0625]));
ncwriteatt(path, 'latitude', 'units', 'degrees_north');
nccreate(path, 'time', Dimensions = {'time', numel(dates)}, Datatype = 'single');
ncwrite(path, 'time', dates(:));
ncwriteatt(path, 'time', 'units', 'days since 1950-01-01');
ncwriteatt(path, 'time', 'calendar', 'gregorian');
nccreate(path, name, Dimensions = {'longitude', 3, 'latitude', 2, 'time', numel(dates)}, ...
    Datatype = 'int32', FillValue = int32(-2147483647));
ncwrite(path, name, maps);
ncwriteatt(path, name, 'scale_factor', 1e-4);
ncwriteatt(path, name, 'units', 'm');
end

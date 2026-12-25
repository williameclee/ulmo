%% SSH2SLEPT - Fits monthly sea surface height anomalies to regional Slepian functions.
%
% Syntax
%   [sshSlep, time, fit, GVN] = ulmo.ssh.ssh2slept("NASASSH", region, Lmax)
%   [__] = ulmo.ssh.ssh2slept(__, timeRange, Unit="m", Truncation=J)
%   [__] = ulmo.ssh.ssh2slept(__, TimeStep="midmonth")
%   [__] = ulmo.ssh.ssh2slept(__, GVN={G, V, N})
%   [__] = ulmo.ssh.ssh2slept(__, DimensionOrder="timefirst")
%
% Input arguments
%   product - Product name.
%   region - Region of localisation.
%   Lmax - Maximum spherical harmonic degree.
%       The fit includes cells up to 90/Lmax degrees outside the target for
%       positive Lmax. At degree zero it uses only the target.
%   timeRange (optional) - Inclusive limits on monthly midpoints as finite datetimes or
%       serial date numbers in chronological order. Equal bounds select one epoch.
%       Size: two elements.
%       Default range: [] (full record).
%   TimeStep (name-value) - Calendar-month means from ulmo.ssh.ssh2lonlatt.
%       The reader includes a month if its midpoint falls within the range
%       of native timestamps, even if coverage is incomplete.
%       An empty value also selects calendar months.
%       Default time step: "midmonth".
%   Unit (name-value) - Height unit for coefficients and residual RMS, "mm" or "m".
%       Default unit: "mm".
%   DimensionOrder (name-value) - Position of time in the coefficient matrix.
%       Supported values: "timelast" and "timefirst".
%       Default order: "timelast".
%   Truncation (name-value) - Number of leading basis functions to retain.
%       With a full basis, [] uses round(N) bounded by 1 and the column count.
%       With a truncated basis, [] retains all supplied columns.
%       Default count: [].
%   GVN (name-value) - Supplied basis {G, V, N}, as in prepareslepianbasis.
%       A supplied basis bypasses projection cache reads and writes.
%       Default basis: {} (compute or load the region basis).
%   ForceNew (name-value) - Whether to refit the projection.
%       To refresh the monthly grids, call ulmo.ssh.ssh2lonlatt separately.
%       Default flag: false.
%   SaveData (name-value) - Whether to save the projection and any missing
%       monthly grids, bases and masks eligible for caching.
%       Default flag: true.
%
% Output arguments
%   sshSlep - Slepian coefficients.
%       Size: (J, nTime) for "timelast" or (nTime, J) for "timefirst".
%       Unit: m or mm, as specified by Unit.
%   time - timestamps.
%       Size: (nTime, 1).
%   fit - Diagnostic table with one row per returned date. nObs counts observed
%       cells in the target and buffer. areaFraction measures observed area
%       within the target. condNum is the fit condition number, residualRms
%       is the weighted residual RMS in the requested unit.
%   GVN - Retained basis {G, V, N}, with harmonic coefficients G, concentration
%       eigenvalues V and the full Shannon number N.
%       Size: G is ((Lmax+1)^2, J), V is (J, 1) and N is scalar.
%
% Output files
%   IFILES/SSH/SlepianExpansions/ssh2slept-<product>-Tmidmonth-<regionId>-<Lmax>-<J>-m.nc
%       Stores the full record before time selection.
%   ssh - Fitted Slepian coefficients.
%       netCDF size: (time, slep_mode).
%       Unit: m.
%   slep_mode - One-based indices of the retained modes.
%       netCDF size: (slep_mode).
%   time, time_bounds - Monthly midpoints and calendar-month bounds.
%       netCDF sizes: (time) and (time, bnds).
%       Unit: seconds since 2000-01-01 00:00:00.
%   max_sh_degree, max_slep_mode, shannon_number - Maximum degree, retained
%       mode count and full Shannon number.
%       netCDF size: scalar.
%   fit_observation_count, observed_target_area_fraction, fit_condition_number,
%       residual_rms - Diagnostics corresponding to the columns of fit.
%       netCDF size: (time).
%       Unit: 1 for the count, fraction and condition number, m for the RMS.
%   Global attributes record the product, observation_buffer_degrees and date_created.
%
% Notes
%   The fit uses cell areas on the native grid and preserves the source
%   reference level. SSH uncertainties do not enter the fit.
%   Months with fewer than J positive-weight observations retain nObs and
%   areaFraction but have NaN coefficients, condition number and residual RMS.
%   At least one month in the full record must have J or more observations.
%   A rank-deficient fit with enough observations raises an error.
%
% See also
%   ulmo.ssh.ssh2lonlatt, prepareslepianbasis, fitgriddedslepian
%
% Created by
%   2026/11/08, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/25, En-Chi Lee (williameclee@gmail.com)

function [sshSlep, time, fit, GVN] = ssh2slept(product, region, Lmax, timeRange, options)

    arguments (Input)
        product (1, 1) ulmo.ssh.SSHProduct
        region
        Lmax (1, 1) double {mustBeFinite, mustBeInteger, mustBeNonnegative}
        timeRange {mustBeTimeRange} = []
        options.TimeStep {mustBeTimeStep} = "midmonth"
        options.Unit (1, 1) string {mustBeMember(options.Unit, ["m", "mm"])} = "mm"
        options.DimensionOrder (1, 1) string ...
            {mustBeMember(options.DimensionOrder, ["timelast", "timefirst"])} = "timelast"
        options.Truncation double ...
            {mustBeScalarOrEmpty, mustBeFinite, mustBeInteger, mustBePositive} = []
        options.GVN cell = {}
        options.ForceNew (1, 1) logical = false
        options.SaveData (1, 1) logical = true
    end

    if isempty(options.TimeStep) || isequal(options.TimeStep, "")
        options.TimeStep = "midmonth";
    end
    assert(strcmpi(options.TimeStep, 'midmonth'), 'ULMO:ssh2slept:TimeStep', ...
        'SSH projections support only calendar-month means.');

    assert(isempty(timeRange) || all(isfinite(timeRange(:))), 'ULMO:notValidTimeRange', ...
        'Projection time limits must be finite.');

    if iscell(region)
        region = ulmo.GeoRegion(region{:});
    elseif ischar(region) || isstring(region)
        region = ulmo.GeoRegion(region);
    end

    assert((isa(region, 'ulmo.region.GeoRegion') && isscalar(region)) || ...
        (isnumeric(region) && ismatrix(region) && size(region, 2) == 2), ...
        'ULMO:ssh2slept:Domain', 'Supply a ulmo.GeoRegion, region name, or polygon.');

    % Only the standard basis has a corresponding projection cache.
    standardBasis = isempty(options.GVN);
    path = "";
    if standardBasis && ~options.ForceNew
        path = locateProjectionFile(product, region, Lmax, options.Truncation);
    end

    if path ~= "" && isCompleteProjection(path)
        [sshSlep, time, fit] = readCache(path, timeRange, nargout);
        if nargout >= 4
            GVN = prepareslepianbasis(region, Lmax, size(sshSlep, 1), {}, SaveData = options.SaveData);
        end
    else
        [sshSlep, time, fit, GVN, obsBuf] = fitRecord(product, region, Lmax, options);
        if standardBasis && options.SaveData
            path = locateProjectionFile(product, region, Lmax, size(sshSlep, 1));
            writeCache(path, product, Lmax, GVN{3}, obsBuf, sshSlep, time, fit);
        end

        [time, rows] = ulmo.time.selectTimeRange(time, timeRange);
        sshSlep = sshSlep(:, rows);
        fit = fit(rows, :);
    end

    if options.Unit == "mm"
        sshSlep = sshSlep * 1000;

        if nargout >= 3
            fit.residualRms = fit.residualRms * 1000;
        end

    end

    if options.DimensionOrder == "timefirst"
        sshSlep = sshSlep.';
    end

end

%% Subfunctions
function path = locateProjectionFile(product, region, Lmax, truncation)
    folder = fullfile(getenv('IFILES'), 'SSH', 'SlepianExpansions');
    if isa(region, 'ulmo.region.GeoRegion')
        regionId = region.Id;
        % Earlier polar projections selected observations in rotated coordinates.
        if ismember(region.Name, ["arctic", "antarctica"])
            regionId = [regionId, '-rotb'];
        end
    else
        regionId = hash(region, 'sha1');
    end

    stem = sprintf("ssh2slept-%s-Tmidmonth-%s-%d", char(product), regionId, Lmax);
    if isempty(truncation)
        % Any complete projection for this basis supplies the full Shannon number.
        files = dir(fullfile(folder, stem + "-*-m.nc"));
        names = string({files.name});
        for name = names(matches(names, stem + "-" + digitsPattern + "-m.nc"))
            candidate = fullfile(folder, name);
            if isCompleteProjection(candidate)
                shannonNum = ncread(candidate, 'shannon_number');
                truncation = min((Lmax + 1)^2, max(1, round(shannonNum)));
                break
            end
        end

        if isempty(truncation)
            path = "";
            return
        end
    end

    path = fullfile(folder, stem + "-" + truncation + "-m.nc");
end

function complete = isCompleteProjection(path)
    complete = ulmo.nc.hasVariables(path, ["ssh", "time", "time_bounds", "slep_mode", ...
        "max_sh_degree", "max_slep_mode", "shannon_number", "fit_observation_count", ...
        "observed_target_area_fraction", "fit_condition_number", "residual_rms"]);
end

function [sshSlep, time, fit, basis, obsBuf] = fitRecord(product, region, Lmax, options)
    [sshLonlat, ~, time, lon, lat] = ulmo.ssh.ssh2lonlatt(product, TimeStep = options.TimeStep, ...
        OutputFormat = 'ndgrid', Unit = 'm', BeQuiet = true, SaveData = options.SaveData);
    lon = lon(:);
    lat = lat(:);
    nTime = numel(time);
    assert(isdatetime(time) && ~isempty(time) && all(isfinite(time)) && ...
        issorted(time, 'strictascend'), ...
        'ULMO:ssh2slept:SourceDates', 'Invalid monthly dates.');
    assert(isequal(size(sshLonlat, 1:3), [numel(lon), numel(lat), nTime]), ...
        'ULMO:ssh2slept:SourceGrid', 'Expected a longitude-by-latitude-by-time source grid.');

    try
        basis = prepareslepianbasis(region, Lmax, options.Truncation, options.GVN, ...
            SaveData = options.SaveData);
        [coeffs, fits, obsBuf] = fitgriddedslepian(struct('ssh', sshLonlat), time, lon, lat, ...
            region, Lmax, basis, SkipUnderdeterminedEpochs = true, ...
            SaveData = options.SaveData && isempty(options.GVN));
    catch cause
        errId = 'ULMO:ssh2slept:FitFailed';

        if ismember(string(cause.identifier), ...
                ["ULMO:fitgriddedslepian:EmptyRecord", "ULMO:fitgriddedslepian:EmptyTarget"])
            errId = strrep(cause.identifier, 'fitgriddedslepian', 'ssh2slept');
        elseif strcmp(cause.identifier, 'ULMO:preparegridcoordinates:InvalidGrid')
            errId = 'ULMO:ssh2slept:SourceGrid';
        end

        throwAsCaller(addCause(MException(errId, '%s', cause.message), cause));
    end

    sshSlep = coeffs.ssh.';
    fit = fits.ssh;
end

function writeCache(path, product, Lmax, shannonNum, obsBuf, sshSlep, time, fit)
    folder = fileparts(path);
    if ~isfolder(folder)
        mkdir(folder);
    end
    tmp = string(tempname(folder)) + ".nc";
    cleanup = onCleanup(@() deletefileifpresent(tmp));

    monthStart = dateshift(time, 'start', 'month');
    ulmo.nc.writeTimeCoordinate(tmp, time, [monthStart, monthStart + calmonths(1)]);
    truncation = size(sshSlep, 1);
    ulmo.nc.writeCoordinate(tmp, 'slep_mode', int32((1:truncation).'), 'real Slepian basis mode index');
    ulmo.nc.writeVariable(tmp, 'max_sh_degree', int32(Lmax), ...
        Attributes = {'long_name', 'maximum spherical harmonic degree'});
    ulmo.nc.writeVariable(tmp, 'max_slep_mode', int32(truncation), ...
        Attributes = {'long_name', 'maximum retained Slepian mode index'});
    ulmo.nc.writeVariable(tmp, 'shannon_number', double(shannonNum), ...
        Attributes = {'long_name', 'Shannon number'});
    ulmo.nc.writeVariable(tmp, 'ssh', sshSlep, Dimensions = {'slep_mode', 'time'}, ...
        Attributes = {'long_name', 'geocentric sea level above mean sea level', ...
        'units', 'm', 'cell_methods', 'time: mean'});

    ulmo.nc.writeVariable(tmp, 'fit_observation_count', fit.nObs, Dimensions = {'time'}, ...
        Attributes = {'long_name', 'number of observations in the target and buffer', 'units', '1'});
    ulmo.nc.writeVariable(tmp, 'observed_target_area_fraction', fit.areaFraction, Dimensions = {'time'}, ...
        Attributes = {'long_name', 'observed fraction of the target area', 'units', '1'});
    ulmo.nc.writeVariable(tmp, 'fit_condition_number', fit.condNum, Dimensions = {'time'}, ...
        Attributes = {'long_name', 'condition number of the weighted fit', 'units', '1'});
    ulmo.nc.writeVariable(tmp, 'residual_rms', fit.residualRms, Dimensions = {'time'}, ...
        Attributes = {'long_name', 'weighted root mean square residual', 'units', 'm'});

    ncwriteatt(tmp, '/', 'product', char(product));
    ncwriteatt(tmp, '/', 'observation_buffer_degrees', obsBuf);
    ulmo.nc.writeCreationTime(tmp);
    movefile(tmp, path, 'f');
end

function [sshSlep, time, fit] = readCache(path, timeRange, outputCount)
    [time, rows] = ulmo.time.selectTimeRange(ulmo.nc.readTimeCoordinate(path), timeRange);
    truncation = double(ncread(path, 'max_slep_mode'));
    nTime = numel(rows);
    if nTime == 0
        sshSlep = zeros(truncation, 0);
    else
        sshSlep = ncread(path, 'ssh', [1, rows(1)], [truncation, nTime]);
    end

    fit = table();
    if outputCount >= 3
        names = ["fit_observation_count", "observed_target_area_fraction", ...
            "fit_condition_number", "residual_rms"];
        values = zeros(nTime, numel(names));
        if nTime > 0
            for iVar = 1:numel(names)
                values(:, iVar) = ncread(path, names(iVar), rows(1), nTime);
            end
        end
        fit = array2table(values, VariableNames = ["nObs", "areaFraction", "condNum", "residualRms"]);
    end
end

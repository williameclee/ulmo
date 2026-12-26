%% SSH2SLEPT - Fits sea surface height anomalies to regional Slepian functions.
%
% Syntax
%   [sshSlep, time, fit, GVN] = ulmo.ssh.ssh2slept(product, region, Lmax)
%   [__] = ulmo.ssh.ssh2slept(__, timeRange, Unit="m", Truncation=J)
%   [__] = ulmo.ssh.ssh2slept(__, TimeStep="midmonth")
%   [__] = ulmo.ssh.ssh2slept(__, TimeStep="GRACE")
%   [__] = ulmo.ssh.ssh2slept(__, TimeStep=days(14), Interpolation="mean")
%   [__] = ulmo.ssh.ssh2slept(__, GVN={G, V, N})
%   [__] = ulmo.ssh.ssh2slept(__, DimensionOrder="timefirst")
%
% Input arguments
%   product - Name of a prepared SSH product.
%   region - Region of localisation.
%   Lmax - Maximum spherical harmonic degree.
%       The fit includes cells up to 90/Lmax degrees outside the target for
%       positive Lmax. At degree zero it uses only the target.
%   timeRange (optional) - Inclusive limits on output timestamps or epoch midpoints.
%       Infinite limits are allowed. The fit always uses the full record.
%       An empty selection raises an error.
%       Default range: [] (full record).
%   TimeStep (name-value) - Time step, "midmonth" or "GRACE".
%       "midmonth" averages calendar months. "GRACE" averages over the
%       CSR RL06.3 degree-60 reference epochs.
%       Default interval: [] (native timestamps, also selected by "").
%   Interpolation (name-value) - Fixed-step temporal interpolation method.
%       "mean" averages grids over consecutive fixed-step windows before fitting.
%       Default method: "linear".
%   Unit (name-value) - Height unit for coefficients and residual RMS, "mm" or "m".
%       Default unit: "mm".
%   DimensionOrder (name-value) - Position of time in the coefficient matrix.
%       Default order: "timelast".
%   Truncation (name-value) - Number of leading basis functions to retain.
%       With a full basis, [] uses round(N) bounded by 1 and the column count.
%       With a truncated basis, [] retains all supplied columns.
%       Default count: [].
%   GVN (name-value) - Supplied basis {G, V, N}, as in prepareslepianbasis.
%       A supplied basis bypasses projection cache reads and writes.
%       Default basis: {} (compute or load the region basis).
%   ForceNew (name-value) - Whether to refit the projection.
%       This does not affect the grid used for fitting. Regenerate the grid
%       independently through ulmo.ssh.ssh2lonlatt.
%       Default flag: false.
%   SaveData (name-value) - Whether to save the projection result.
%       Default flag: true.
%
% Output arguments
%   sshSlep - Slepian mode coefficients of the sea level field.
%       Size: (J, nTime) for "timelast" or (nTime, J) for "timefirst".
%       Unit: m or mm, as specified by Unit.
%   time - Sample times or epoch midpoints as datetime values.
%       Size: (1, nTime).
%   fit - Diagnostic table with one row per epoch in either dimension order.
%       nObs counts positive-weight observations in the target and buffer.
%       areaFraction is the observed fraction of the target area.
%       condNum is the condition number of the weighted fit.
%       residualRms is the weighted root mean square residual in the requested unit.
%   GVN - Retained basis {G, V, N}, with harmonic coefficients G, concentration
%       eigenvalues V and the full Shannon number N.
%       Size: G is ((Lmax+1)^2, J), V is (J, 1) and N is scalar.
%
% Output files
%   IFILES/SSH/SlepianExpansions/ssh2slept-<product>-<timeConfig>-<regionId>-<Lmax>-<J>-m.nc
%       Stores the full record before time selection, unit conversion and
%       dimension ordering.
%       timeConfig is Tnative, Tmidmonth, Tgrace or T<seconds>s_<method>.
%       Equivalent numeric and duration steps share a cache.
%   ssh - Fitted Slepian coefficients.
%       The cell_methods attribute records "time: mean" for computed means
%       and for native grids that declare a time mean.
%       netCDF size: (time, slep_mode).
%       Unit: m.
%   slep_mode - One-based indices of the retained modes.
%       netCDF size: (slep_mode).
%   time, time_bounds - Output timestamps and optional epoch bounds.
%       Bounds preserve native coverage or the full averaging intervals.
%       Interpolated samples have no bounds.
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
%   Observation coverage can change between epochs.
%   The fit uses cell areas on the native grid without spatial interpolation.
%   Epochs with fewer than J usable observations are not fitted.
%   At least one epoch in the full record must have J or more observations.
%
% See also
%   ulmo.ssh.ssh2lonlatt, fitgriddedslepian
%
% Created by
%   2026/11/08, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/26, En-Chi Lee (williameclee@gmail.com)

function [sshSlep, time, fit, GVN] = ssh2slept(product, region, Lmax, timeRange, options)

    arguments (Input)
        product (1, 1) ulmo.ssh.SSHProduct
        region
        Lmax (1, 1) double {mustBeFinite, mustBeInteger, mustBeNonnegative}
        timeRange {mustBeTimeRange} = []
        options.TimeStep {mustBeTimeStep} = []
        options.Interpolation (1, 1) string = "linear"
        options.Unit (1, 1) string {mustBeMember(options.Unit, ["m", "mm"])} = "mm"
        options.DimensionOrder (1, 1) string ...
            {mustBeMember(options.DimensionOrder, ["timelast", "timefirst"])} = "timelast"
        options.Truncation double ...
            {mustBeScalarOrEmpty, mustBeFinite, mustBeInteger, mustBePositive} = []
        options.GVN cell = {}
        options.ForceNew (1, 1) logical = false
        options.SaveData (1, 1) logical = true
    end

    [~, ~, ~, timeConfig] = normalisetimeconfig(options.TimeStep, options.Interpolation);

    if iscell(region)
        region = ulmo.GeoRegion(region{:});
    elseif ischar(region) || isstring(region)
        region = ulmo.GeoRegion(region);
    end

    assert((isa(region, 'ulmo.region.GeoRegion') && isscalar(region)) || ...
        (isnumeric(region) && ismatrix(region) && size(region, 2) == 2), ...
        'ULMO:ssh2slept:InvalidRegion', 'Supply a ulmo.GeoRegion, region name, or polygon.');

    % Only the standard basis has a corresponding projection cache.
    standardBasis = isempty(options.GVN);
    path = "";
    if standardBasis && ~options.ForceNew
        path = locateProjectionFile(product, timeConfig, region, Lmax, options.Truncation);
    end

    if path ~= "" && isCompleteProjection(path)
        [sshSlep, time, fit] = readCache(path, timeRange, nargout);
        if nargout >= 4
            GVN = prepareslepianbasis(region, Lmax, size(sshSlep, 1), {}, SaveData = options.SaveData);
        end
    else
        saveProjection = standardBasis && options.SaveData;
        [sshSlep, time, fit, GVN, obsBuf, timeInfo] = fitRecord(product, region, Lmax, options, saveProjection);
        if saveProjection
            path = locateProjectionFile(product, timeConfig, region, Lmax, size(sshSlep, 1));
            writeCache(path, product, Lmax, GVN{3}, obsBuf, sshSlep, time, fit, timeInfo);
        end

        [time, rows] = ulmo.time.selectTimeRange(time, timeRange, AllowEmpty = false);
        sshSlep = sshSlep(:, rows);
        fit = fit(rows, :);
    end

    if options.Unit == "mm"
        sshSlep = sshSlep * 1000;

        if nargout >= 3
            fit.residualRms = fit.residualRms * 1000;
        end

    end

    time = time.';
    if options.DimensionOrder == "timefirst"
        sshSlep = sshSlep.';
    end
end

%% Subfunctions
function path = locateProjectionFile(product, timeConfig, region, Lmax, truncation)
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

    stem = sprintf("ssh2slept-%s-%s-%s-%d", char(product), timeConfig, regionId, Lmax);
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
    reqVars = ["ssh", "time", "slep_mode", "max_sh_degree", "max_slep_mode", ...
        "shannon_number", "fit_observation_count", "observed_target_area_fraction", ...
        "fit_condition_number", "residual_rms"];
    complete = ulmo.nc.hasVariables(path, reqVars);
end

function [sshSlep, time, fit, basis, obsBuf, timeInfo] = fitRecord(...
        product, region, Lmax, options, saveProjection)
    gridArgs = {product, 'TimeStep', options.TimeStep, 'Interpolation', options.Interpolation, ...
        'OutputFormat', 'ndgrid', 'Unit', 'm', 'BeQuiet', true, 'SaveData', options.SaveData};
    if saveProjection
        [sshLonlat, ~, time, lon, lat, timeInfo] = ulmo.ssh.ssh2lonlatt(gridArgs{:});
    else
        [sshLonlat, ~, time, lon, lat] = ulmo.ssh.ssh2lonlatt(gridArgs{:});
        timeInfo = [];
    end
    lon = lon(:);
    lat = lat(:);
    nTime = numel(time);
    assert(isdatetime(time) && ~isempty(time) && all(isfinite(time)) && ...
        issorted(time, 'strictascend'), ...
        'ULMO:ssh2slept:SourceDates', 'Invalid SSH timestamps.');
    assert(isequal(size(sshLonlat, 1:3), [numel(lon), numel(lat), nTime]), ...
        'ULMO:ssh2slept:SourceGrid', 'Expected a longitude-by-latitude-by-time source grid.');

    try
        basis = prepareslepianbasis(region, Lmax, options.Truncation, options.GVN, ...
            SaveData = options.SaveData);
        [coeffs, fits, obsBuf] = fitgriddedslepian(struct('ssh', sshLonlat), time, lon, lat, ...
            region, Lmax, basis, SkipUnderdeterminedEpochs = true, ...
            SaveData = saveProjection);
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

function writeCache(path, product, Lmax, shannonNum, obsBuf, sshSlep, time, fit, timeInfo)
    folder = fileparts(path);
    if ~isfolder(folder)
        mkdir(folder);
    end
    tmp = string(tempname(folder)) + ".nc";
    cleanup = onCleanup(@() deletefileifpresent(tmp));

    % The shared netCDF writer expects one epoch per row.
    ulmo.nc.writeTimeCoordinate(tmp, time(:), timeInfo.timeBound.');
    truncation = size(sshSlep, 1);
    ulmo.nc.writeCoordinate(tmp, 'slep_mode', int32((1:truncation).'), 'real Slepian basis mode index');
    ulmo.nc.writeVariable(tmp, 'max_sh_degree', int32(Lmax), ...
        Attributes = {'long_name', 'maximum spherical harmonic degree'});
    ulmo.nc.writeVariable(tmp, 'max_slep_mode', int32(truncation), ...
        Attributes = {'long_name', 'maximum retained Slepian mode index'});
    ulmo.nc.writeVariable(tmp, 'shannon_number', double(shannonNum), ...
        Attributes = {'long_name', 'Shannon number'});
    attrs = {'long_name', 'geocentric sea level above mean sea level', 'units', 'm'};
    if timeInfo.isTimeMean
        attrs = [attrs, {'cell_methods', 'time: mean'}];
    end
    ulmo.nc.writeVariable(tmp, 'ssh', sshSlep, Dimensions = {'slep_mode', 'time'}, Attributes = attrs);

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
    [time, rows] = ulmo.time.selectTimeRange(ulmo.nc.readTimeCoordinate(path), timeRange, AllowEmpty = false);
    truncation = double(ncread(path, 'max_slep_mode'));
    nTime = numel(rows);
    sshSlep = ncread(path, 'ssh', [1, rows(1)], [truncation, nTime]);

    fit = table();
    if outputCount >= 3
        names = ["fit_observation_count", "observed_target_area_fraction", ...
            "fit_condition_number", "residual_rms"];
        values = zeros(nTime, numel(names));
        for iVar = 1:numel(names)
            values(:, iVar) = ncread(path, names(iVar), rows(1), nTime);
        end
        fit = array2table(values, VariableNames = ["nObs", "areaFraction", "condNum", "residualRms"]);
    end
end

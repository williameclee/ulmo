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
%       A supplied basis forces a fresh fit and disables cache writes.
%       Default basis: {} (compute or load the region basis).
%   ForceNew (name-value) - Whether to recompute the monthly grids and refit.
%       Use this after replacing the source product.
%       Default flag: false.
%   SaveData (name-value) - Whether to save monthly grids, a new projection and eligible
%       basis and mask files.
%       Default flag: true.
%
% Output arguments
%   sshSlep - Slepian coefficients.
%       Size: (J, nTime) for "timelast" or (nTime, J) for "timefirst".
%       Unit: m or mm, as specified by Unit.
%   time - timestamps.
%       Size: (nTime, 1).
%   fit - Diagnostic table with one row per returned date. nObs counts fitted
%       cells in the target and buffer. areaFraction measures observed area
%       within the target. condNum is the fit condition number, residualRms
%       is the weighted residual RMS in the requested unit.
%   GVN - Retained basis {G, V, N}, with harmonic coefficients G, concentration
%       eigenvalues V and the full Shannon number N.
%       Size: G is ((Lmax+1)^2, J), V is (J, 1) and N is scalar.
%
% Output file content
%   IFILES/SSH/SlepianExpansions/ssh2slept-<product>-Tmidmonth-<regionId>-<Lmax>-<J>-m.nc
%       stores the full record before date selection.
%   coefficients - Fitted heights in metres, ordered by mode then time in MATLAB.
%   time - Monthly midpoints in seconds since 2000-01-01 00:00:00.
%   nObs, areaFraction, condNum, residualRms - One value per
%       source month, with residualRms in metres.
%   date_created - Global attribute with the cache creation time in ISO 8601 UTC text.
%
% Notes
%   The fit uses cell areas on the native grid and preserves the source
%   reference level. SSH uncertainties do not enter the fit.
%   An empty month has NaN coefficients, condition number and residual RMS.
%   A wholly empty record or an underdetermined nonempty month raises an error.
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

    if ~isempty(options.GVN)
        options.ForceNew = true;
        options.SaveData = false;
    end

    obsBuf = 0;

    if Lmax > 0
        obsBuf = 90 / Lmax;
    end

    cacheHit = false;

    if ~options.ForceNew
        [path, tmp, cacheHit] = getoutputfile(product, region, Lmax, options.Truncation, options.SaveData, false);
    end

    if cacheHit
        [sshSlep, time, fit] = readCache(path, timeRange, nargout);

        if nargout >= 4
            J = size(sshSlep, 2);
            GVN = prepareslepianbasis(region, Lmax, J, {}, SaveData = options.SaveData);
        end

    else
        [sshSlep, time, fit, GVN] = fitRecord(product, region, Lmax, options);

        if options.SaveData
            % A forced fit skips lookup. A first default fit determines J here.
            if options.ForceNew || isempty(path)
                [path, tmp] = getoutputfile(product, region, Lmax, size(sshSlep, 2), true, true);
            end

            defaultJ = min((Lmax + 1) ^ 2, max(1, round(GVN{3})));
            writeCache(path, tmp, product, Lmax, obsBuf, sshSlep, time, fit, defaultJ);
        end

        [time, rows] = ulmo.time.selectTimeRange(time, timeRange);
        sshSlep = sshSlep(rows, :);
        fit = fit(rows, :);
    end

    if options.Unit == "mm"
        sshSlep = sshSlep * 1000;

        if nargout >= 3
            fit.residualRms = fit.residualRms * 1000;
        end

    end

    if options.DimensionOrder == "timelast"
        sshSlep = sshSlep.';
    end

end

%% Subfunctions
function [path, tmp, cacheHit] = getoutputfile(product, domain, L, J, saveData, forceNew)
    cacheHit = false;
    tmp = '';
    folder = fullfile(getenv('IFILES'), 'SSH', 'SlepianExpansions');

    if isa(domain, 'ulmo.region.GeoRegion')
        domainId = domain.Id;
        % Earlier polar projections selected observations in rotated coordinates.
        if ismember(domain.Name, ["arctic", "antarctica"])
            domainId = [domainId, '-rotb'];
        end

    else
        domainId = hash(domain, 'sha1');
    end

    stem = sprintf('ssh2slept-%s-Tmidmonth-%s-%d', char(product), domainId, L);

    if isempty(J)
        % Every truncation for this projection records the same default mode count.
        files = dir(fullfile(folder, [stem, '-*-m.nc']));
        names = string({files.name});
        first = find(matches(names, stem + "-" + digitsPattern + "-m.nc"), 1);

        if isempty(first)
            path = '';
            return
        end

        J = ncreadatt(fullfile(folder, names(first)), '/', 'defaultTruncation');
    end

    path = fullfile(folder, sprintf('%s-%d-m.nc', stem, J));
    cacheHit = ~forceNew && ulmo.nc.hasVariables(path, ...
        ["coefficients", "time", "nObs", "areaFraction", "condNum", "residualRms"]);

    if saveData && ~cacheHit

        if ~isfolder(folder)
            mkdir(folder);
        end

        tmp = [tempname(folder), '.nc'];
    end

end

function [coeffs, dates, fit, basis] = fitRecord(product, domain, L, options)
    [values, ~, dates, lon, lat] = ulmo.ssh.ssh2lonlatt(product, TimeStep = options.TimeStep, ...
        OutputFormat = 'ndgrid', Unit = 'm', BeQuiet = true, ...
        SaveData = options.SaveData, ForceNew = options.ForceNew);
    lon = lon(:);
    lat = lat(:);
    nTime = numel(dates);
    assert(isdatetime(dates) && ~isempty(dates) && all(isfinite(dates)) && ...
        issorted(dates, 'strictascend'), ...
        'ULMO:ssh2slept:SourceDates', 'Invalid monthly dates.');
    assert(isequal(size(values, 1:3), [numel(lon), numel(lat), nTime]), ...
        'ULMO:ssh2slept:SourceGrid', 'Expected a longitude-by-latitude-by-time source grid.');

    try
        basis = prepareslepianbasis(domain, L, options.Truncation, options.GVN, ...
            SaveData = options.SaveData);
        [coeffs, fits] = fitgriddedslepian(struct('ssh', values), dates, lon, lat, ...
            domain, L, basis, SaveData = options.SaveData, ForceNew = options.ForceNew);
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

    coeffs = coeffs.ssh;
    fit = fits.ssh;
end

function writeCache(path, tmpPath, product, L, buf, coeffs, dates, fit, defaultJ)
    % Publish only after every variable is complete.
    cleanup = onCleanup(@() deletefileifpresent(tmpPath));
    % NetCDF dimension order here follows MATLAB; time is the last coefficient axis.
    ulmo.nc.writeVariable(tmpPath, 'coefficients', coeffs.', ...
        Dimensions = {'mode', 'time'}, Attributes = {'units', 'm'});
    ulmo.nc.writeTimeCoordinate(tmpPath, dates);

    for name = string(fit.Properties.VariableNames)
        ulmo.nc.writeVariable(tmpPath, name, fit.(name), Dimensions = {'time'});
    end

    ncwriteatt(tmpPath, 'residualRms', 'units', 'm');
    ncwriteatt(tmpPath, '/', 'product', char(product));
    ncwriteatt(tmpPath, '/', 'L', L);
    ncwriteatt(tmpPath, '/', 'observationBufferDegrees', buf);
    ncwriteatt(tmpPath, '/', 'defaultTruncation', defaultJ);
    ulmo.nc.writeCreationTime(tmpPath);
    movefile(tmpPath, path, 'f');
end

function [coeffs, dates, fit] = readCache(path, timeRange, outputCount)
    [dates, rows] = ulmo.time.selectTimeRange(ulmo.nc.readTimeCoordinate(path), timeRange);
    info = ncinfo(path, 'coefficients');
    J = info.Size(1);
    nEpochs = numel(rows);
    coeffs = zeros(nEpochs, J);

    if nEpochs > 0
        coeffs = reshape(ncread(path, 'coefficients', [1, rows(1)], [J, nEpochs]), J, nEpochs).';
    end

    fit = table();

    if outputCount >= 3

        for name = ["nObs", "areaFraction", "condNum", "residualRms"]
            vals = zeros(nEpochs, 1);

            if nEpochs > 0
                vals = ncread(path, name, rows(1), nEpochs);
            end

            fit.(name) = vals;
        end

    end

end

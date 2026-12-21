%% SSH2SLEPT - Fits monthly sea surface height anomalies to regional Slepian functions.
%
% Syntax
%   [sshSlept, dates, fit, GVN] = ssh2slept("NASASSH", domain, L)
%   [__] = ssh2slept(__, timelim, unit="m", truncation=J)
%   [__] = ssh2slept(__, TimeStep="midmonth")
%   [__] = ssh2slept(__, GVN={G, V, N})
%   [__] = ssh2slept(__, OutputFormat="traditional")
%
% Input arguments
%   product - "NASASSH" or SSHProduct.NASASSH, prepared by
%       ulmo.ssh.importNasassh.
%   domain - ulmo.GeoRegion, region name, cell of ulmo.GeoRegion constructor arguments,
%       or a two-column polygon of longitude and latitude in degrees.
%   L - Nonnegative integer maximum spherical harmonic degree.
%       The fit includes cells up to 90/L degrees outside the target for
%       positive L. At degree zero it uses only the target.
%   timelim (optional) - Inclusive start and end dates as finite datetimes or
%       serial date numbers in chronological order. Equal bounds select one epoch.
%       Size: two elements.
%       Default range: [] (full record).
%   TimeStep (name-value) - Calendar-month means from ssh2lonlatt.
%       The reader includes a month if its midpoint falls within the range
%       of weekly timestamps, even if coverage is incomplete.
%       Default: "midmonth". An empty value also selects calendar months.
%   unit (name-value) - Height unit for coefficients and residual RMS, "mm" or "m".
%       Default unit: "mm".
%   OutputFormat (name-value) - Coefficient orientation, "timefirst" or "traditional".
%       Default format: "timefirst".
%   truncation (name-value) - Number of leading basis functions to retain.
%       With a full basis, [] uses round(N) bounded by 1 and the column count.
%       With a truncated basis, [] retains all supplied columns.
%       Default count: [].
%   GVN (name-value) - Supplied basis {G, V, N}, as in prepareslepianbasis.
%       A supplied basis forces a fresh fit and disables cache writes.
%       Default basis: {} (compute or load the domain basis).
%   ForceNew (name-value) - Whether to recompute the monthly grids and refit.
%       Use this after replacing the source product.
%       Default flag: false.
%   SaveData (name-value) - Whether to save monthly grids, a new projection and eligible
%       basis and mask files.
%       Default flag: true.
%
% Input file content
%   ssh2lonlatt averages the weekly maps in IFILES/SSH/NASASSH.nc by
%   central timestamp. The projection uses the native grid in metres.
%
% Output arguments
%   sshSlept - Slepian coefficients in the requested height unit.
%       Size: (nDates, J) for "timefirst" or (J, nDates) for "traditional".
%   dates - Selected monthly midpoints as datetimes.
%       Size: (nDates, 1).
%   fit - Diagnostic table with one row per returned date. nObs counts fitted
%       cells in the target and buffer. areaFraction measures observed area
%       within the target. condNum is the fit condition number, residualRms
%       is the weighted residual RMS in the requested unit.
%   GVN - Retained basis {G, V, N}, with harmonic coefficients G, concentration
%       eigenvalues V and the full Shannon number N.
%       Size: G is ((L+1)^2, J), V is (J, 1) and N is scalar.
%
% Output file content
%   IFILES/SSH/SlepianExpansions/ssh2slept-<product>-Tmidmonth-<domainId>-<L>-<J>-m.nc
%       stores the full record before date selection.
%   coefficients - Fitted heights in metres, ordered by mode then time in MATLAB.
%   time - Monthly midpoints in seconds since 2000-01-01 00:00:00.
%   nObs, areaFraction, condNum, residualRms - One value per
%       source month, with residualRms in metres.
%   creation_time - File creation time in seconds since 1970-01-01 00:00:00 UTC.
%
% Notes
%   An empty month has NaN coefficients, condition number and residual RMS.
%   A wholly empty record or an underdetermined nonempty month raises an error.
%
% See also
%   ssh2lonlatt, ulmo.ssh.importNasassh, prepareslepianbasis, fitgriddedslepian
%
% Created by
%   2026/11/08, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/21, En-Chi Lee (williameclee@gmail.com)

function [sshSlept, dates, fit, GVN] = ssh2slept(product, domain, L, timelim, options)

    arguments (Input)
        product (1, 1) string {mustBeMember(product, "NASASSH")}
        domain
        L (1, 1) double {mustBeFinite, mustBeInteger, mustBeNonnegative}
        timelim {mustBeTimeRange} = []
        options.TimeStep {mustBeTimeStep} = "midmonth"
        options.unit ...
            {mustBeTextScalar, mustBeMember(options.unit, ["m", "mm"])} = "mm"
        options.OutputFormat ...
            {mustBeTextScalar, mustBeMember(options.OutputFormat, ["timefirst", "traditional"])} = "timefirst"
        options.truncation double ...
            {mustBeScalarOrEmpty, mustBeFinite, mustBeInteger, mustBePositive} = []
        options.GVN cell = {}
        options.ForceNew (1, 1) logical = false
        options.SaveData (1, 1) logical = true
    end

    if isempty(options.TimeStep) || isequal(options.TimeStep, "")
        options.TimeStep = "midmonth";
    end
    assert(strcmpi(options.TimeStep, 'midmonth'), 'ULMO:ssh2slept:TimeStep', ...
        'NASA-SSH projections support only calendar-month means.');

    if ~isempty(timelim)
        if isnumeric(timelim)
            timelim = datetime(timelim, 'ConvertFrom', 'datenum');
        end
        if any(~isfinite(timelim(:)))
            error('ULMO:notValidTimeRange', 'Projection time limits must be finite.');
        end
    end

    if iscell(domain)
        domain = ulmo.GeoRegion(domain{:});
    elseif ischar(domain) || isstring(domain)
        domain = ulmo.GeoRegion(domain);
    end

    assert((isa(domain, 'ulmo.region.GeoRegion') && isscalar(domain)) || ...
        (isnumeric(domain) && ismatrix(domain) && size(domain, 2) == 2), ...
        'ULMO:ssh2slept:Domain', 'Supply a ulmo.GeoRegion, region name, or polygon.');

    if ~isempty(options.GVN)
        options.ForceNew = true;
        options.SaveData = false;
    end

    obsBuf = 0;

    if L > 0
        obsBuf = 90 / L;
    end

    cacheHit = false;

    if ~options.ForceNew
        [path, tmp, cacheHit] = getoutputfile(product, domain, L, options.truncation, options.SaveData, false);
    end

    if cacheHit
        [sshSlept, dates, fit] = readCache(path, timelim, nargout);

        if nargout >= 4
            J = size(sshSlept, 2);
            GVN = prepareslepianbasis(domain, L, J, {}, SaveData = options.SaveData);
        end

    else
        [sshSlept, dates, fit, GVN] = fitRecord(product, domain, L, options);

        if options.SaveData
            % A forced fit skips lookup. A first default fit determines J here.
            if options.ForceNew || isempty(path)
                [path, tmp] = getoutputfile(product, domain, L, size(sshSlept, 2), true, true);
            end

            defaultJ = min((L + 1) ^ 2, max(1, round(GVN{3})));
            writeCache(path, tmp, product, L, obsBuf, sshSlept, dates, fit, defaultJ);
        end

        rows = selectDates(dates, timelim);
        sshSlept = sshSlept(rows, :);
        fit = fit(rows, :);
        dates = dates(rows);
    end

    if strcmpi(options.unit, "mm")
        sshSlept = sshSlept * 1000;

        if nargout >= 3
            fit.residualRms = fit.residualRms * 1000;
        end

    end

    if strcmpi(options.OutputFormat, "traditional")
        sshSlept = permute(sshSlept, [2, 1]);
    end

end

function [path, tmp, cacheHit] = getoutputfile(product, domain, L, J, saveData, forceNew)
    root = getenv('IFILES');
    assert(isfolder(root), 'ULMO:ssh2slept:MissingRoot', 'Set IFILES to the data directory.');
    cacheHit = false;
    tmp = '';
    folder = fullfile(root, 'SSH', 'SlepianExpansions');

    if isa(domain, 'ulmo.region.GeoRegion')
        domainId = domain.Id;
        % Earlier polar projections selected observations in rotated coordinates.
        if ismember(domain.Name, ["arctic", "antarctica"])
            domainId = [domainId, '-rotb'];
        end

    else
        domainId = hash(domain, 'sha1');
    end

    stem = sprintf('ssh2slept-%s-Tmidmonth-%s-%d', product, domainId, L);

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
    [values, ~, dates, lon, lat] = ssh2lonlatt(product, TimeStep = options.TimeStep, ...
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
        basis = prepareslepianbasis(domain, L, options.truncation, options.GVN, ...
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
    ulmo.nc.writeTimeAxis(tmpPath, dates);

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
    dates = ulmo.nc.readTimeAxis(path);
    rows = find(selectDates(dates, timeRange));
    dates = dates(rows);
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

function rows = selectDates(dates, timeRange)
    rows = true(size(dates));

    if ~isempty(timeRange)
        rows = dates >= timeRange(1) & dates <= timeRange(2);
    end

end

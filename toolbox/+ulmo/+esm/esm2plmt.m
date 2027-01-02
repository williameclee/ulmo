%% ESM2PLMT - Loads ESAESM2 fields.
%
% Syntax
%   [esm, time] = ulmo.esm.esm2plmt(comp)
%   [esm, time] = ulmo.esm.esm2plmt(comp, timeRange, timeStep)
%   [esm, time] = ulmo.esm.esm2plmt("H", timeRange, "GRACE", Quantity="GRAV", Loutput=60)
%   [esm, time] = ulmo.esm.esm2plmt("O", [], days(1), Interpolation="mean")
%
% Input arguments
%   comp - ESAESM2 component identifier.
%       Options: 'A', 'O', 'H', 'I', 'S', 'AOHIS'.
%   timeRange (optional) - Inclusive time range applied to returned timestamps.
%       Two finite, unzoned datetime values in UTC. Empty returns all dates.
%       Default range: [].
%   timeStep (optional) - Temporal sampling interval or averaging schedule.
%       [] or "" returns native six-hour samples. "midmonth" averages calendar
%       months. "GRACE" uses CSR RL06 degree-60 epochs with synthetic gaps.
%       Supply a positive number of days or a duration for a fixed step.
%       Default step: [].
%   Interpolation (name-value) - INTERP1 method or "mean" for fixed steps.
%       Fixed steps start at the first native timestamp. Means use half-open
%       windows and return their midpoints. Named schedules always use means.
%       Default method: "linear".
%   Quantity (name-value) - Physical quantity represented by the coefficients.
%       'GRAV' returns dimensionless Stokes coefficients.
%       'POT' returns geoid height in metres.
%       'SD' returns surface load in kg/m^2, equivalent to mm of fresh water.
%       Default quantity: 'SD'.
%   Loutput (name-value) - Maximum output degree, an integer from 0 to 180.
%       Default degree: 180 (native six-hour ESAESM2 degree).
%   OutputFormat (name-value) - 'timefirst' or 'traditional'.
%       Default format: 'timefirst'.
%   ForceNew (name-value) - Whether to rebuild resampled caches from the prepared NetCDF file.
%       Default option: false.
%   SaveData (name-value) - Whether to save resampled NetCDF caches.
%       Default option: true.
%   BeQuiet (name-value) - Whether to suppress cache progress messages.
%       Default option: 0.5 (report cache reads and writes).
%
% Input file content
%   $IFILES/ESM/ESAESM2/ESAESM2_COMPONENT.nc, written by ulmo.esm.importEsm:
%   esm_stokes - Dimensionless Stokes coefficients in signed order.
%       Size in file: (time, sh_mode).
%   time - Timestamps.
%   equator_radius - Equatorial reference radius in metres.
%
% Output arguments
%   esm - Degree, order, cosine, sine coefficient columns.
%       Size: (N, M, 4), or (M, 4, N) for 'traditional'.
%       M = (Loutput + 1) * (Loutput + 2) / 2.
%   time - Timestamps or epoch midpoints as datetime values.
%       Size: (N, 1).
%
% Output file content
%   $IFILES/ESM/ESAESM2/ESAESM2_COMPONENT-T*.nc stores resampled Stokes
%   coefficients for the full record at native degree, with the same layout
%   and reference radius as the prepared input.
%   time_bounds - Start and exclusive end of each epoch, for means only.
%   date_created - Global attribute with the cache creation time in ISO 8601 UTC text.
%
% Data sources
%   ESAESM2. https://isdc-data.gfz.de/future_missions/esaesm/ESAESM2/
%
% See also
%   ulmo.esm.importEsm
%
% Created by
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

function [esm, time] = esm2plmt(comp, timeRange, timeStep, options)

arguments (Input)
    comp (1, 1) string {mustBeMember(comp, ["A", "O", "H", "I", "S", "AOHIS"])}
    timeRange {mustBeTimeRange} = []
    timeStep = []
    options.Interpolation (1, 1) string = "linear"
    options.Quantity (1, 1) string {mustBeMember(options.Quantity, ["GRAV", "POT", "SD"])} = "SD"
    options.Loutput (1, 1) double ...
        {mustBeInteger, mustBeNonnegative, mustBeLessThanOrEqual(options.Loutput, 180)} = 180
    options.OutputFormat (1, 1) string ...
        {mustBeMember(options.OutputFormat, ["timefirst", "traditional"])} = "timefirst"
    options.ForceNew (1, 1) logical = false
    options.SaveData (1, 1) logical = true
    options.BeQuiet (1, 1) {mustBeNumericOrLogical} = 0.5
end

if ~isempty(timeRange)
    assert(isdatetime(timeRange) && isvector(timeRange) && all(isfinite(timeRange)) && isempty(timeRange.TimeZone), ...
        'ULMO:esm2plmt:InvalidTimeRange', 'Supply two finite, unzoned datetime values in UTC.');
end

[timeStep, method, ~, timeConfig] = normalisetimeconfig(timeStep, options.Interpolation);

% Resolve prepared inputs and derived products under the configured data root
dataFolder = fullfile(getenv('IFILES'), 'ESM', 'ESAESM2');
product = fullfile(dataFolder, "ESAESM2_" + comp);
inPath = product + ".nc";
outPath = product + "-" + timeConfig + ".nc";
required = ["time", "esm_stokes", "equator_radius"];

if isempty(timeStep)
    assert(isfile(inPath), 'ULMO:esm2plmt:MissingPreparedData', ...
        'Prepared ESM file is missing: %s. Import the source folder with ulmo.esm.importEsm first.', inPath);
    assert(ulmo.nc.hasVariables(inPath, required), 'ULMO:esm2plmt:InvalidPreparedData', ...
        'Required ESM variables are missing from %s. Convert the file or reimport with ulmo.esm.importEsm.', inPath);
    [esm, time, equatorRadius] = readCache(inPath, timeRange, options.Loutput);
elseif ~options.ForceNew && ulmo.nc.hasVariables(outPath, required)
    if options.BeQuiet <= 0.5
        fprintf('[ULMO>%s] Loading %s\n', ...
            ulmo.util.formatCallChain('ulmo.esm.esm2plmt'), ...
            ulmo.util.formatFileLink(outPath, sprintf('ESAESM2 %s', comp)));
    end
    [esm, time, equatorRadius] = readCache(outPath, timeRange, options.Loutput);
else
    assert(isfile(inPath), 'ULMO:esm2plmt:MissingPreparedData', ...
        'Prepared ESM file is missing: %s. Import the source folder with ulmo.esm.importEsm first.', inPath);
    assert(ulmo.nc.hasVariables(inPath, required), 'ULMO:esm2plmt:InvalidPreparedData', ...
        'Required ESM variables are missing from %s. Convert the file or reimport with ulmo.esm.importEsm.', inPath);
    inTime = ulmo.nc.readTimeCoordinate(inPath);
    equatorRadius = ncread(inPath, 'equator_radius');
    assert(all(mod(hours(inTime - datetime(2000, 1, 1)), 6) == 0), ...
        'ULMO:esm2plmt:InvalidPreparedData', 'Prepared samples must lie on the six-hour grid.');

    esmShmode = ulmo.nc.readShmodeVariable(inPath, "esm_stokes");
    nModes = size(esmShmode, 1);
    esmShmode = reshape(esmShmode, nModes, 1, []);
    [time, timeBound, esmShmode] = processfieldtime(inTime, esmShmode, ...
        TimeStep = timeStep, Method = method);
    esmShmode = reshape(esmShmode, nModes, []);

    if options.SaveData && ~isempty(time)
        saveCache(outPath, esmShmode, time, timeBound, equatorRadius);
        if options.BeQuiet <= 0.5
            fprintf('[ULMO>%s] Saved %s\n', ...
                ulmo.util.formatCallChain('ulmo.esm.esm2plmt'), ...
                ulmo.util.formatFileLink(outPath, sprintf('ESAESM2 %s', comp)));
        end
    end

    % Select the requested times and degrees before restoring [l, m, C, S].
    if ~isempty(timeRange)
        [time, idxs] = ulmo.time.selectTimeRange(time, timeRange);
        esmShmode = esmShmode(:, idxs);
    end
    nOutputModes = (options.Loutput + 1)^2;
    if nOutputModes < nModes
        esmShmode = esmShmode(1:nOutputModes, :);
    end
    esm = ulmo.sh.shmode2shlmcs(esmShmode);
end

[esm, time] = formatOutput(esm, time, equatorRadius, options);
end

%% Subfunctions
% Prepared samples and temporal caches share the same signed-order layout.
function [esm, time, equatorRadius] = readCache(path, timeRange, Loutput)
[time, idxs] = ulmo.time.selectTimeRange(ulmo.nc.readTimeCoordinate(path), timeRange);
equatorRadius = ncread(path, 'equator_radius');

if isempty(idxs)
    timeSlice = [1, 0];
else
    timeSlice = [idxs(1), numel(idxs)];
end

esm = ulmo.nc.readShmodeVariable(path, "esm_stokes", TimeSlice = timeSlice, ...
    Lmax = Loutput, ShFormat = "lmcs", DimensionOrder = "timefirst");
end

% Replace the cache only after writing the complete native Stokes record.
function saveCache(path, esm, time, timeBound, equatorRadius)
tmpPath = string(tempname(fileparts(path))) + ".nc";
cleanup = onCleanup(@() ulmo.util.deleteFileIfPresent(tmpPath));
[nModes, nTimes] = size(esm);
ulmo.nc.writeTimeCoordinate(tmpPath, time, timeBound);
ulmo.nc.writeShCoordinate(tmpPath, sqrt(nModes) - 1);
ulmo.nc.writeVariable(tmpPath, "equator_radius", equatorRadius, ...
    Attributes = {'long_name', 'equatorial reference radius', 'units', 'm'});
ulmo.nc.writeShmodeVariable(tmpPath, "esm_stokes", esm, ...
    LongName = "ESAESM2 Stokes coefficients", Units = "1", ...
    ChunkSize = [min(nModes, 1024), min(nTimes, 8)], DeflateLevel = 4, Shuffle = true);
if ~isempty(timeBound)
    ncwriteatt(tmpPath, 'esm_stokes', 'cell_methods', 'time: mean');
end
ulmo.nc.writeCreationTime(tmpPath);
movefile(tmpPath, path, 'f');
end

function [esm, time] = formatOutput(esm, time, equatorRadius, options)
if options.Quantity ~= "GRAV" && ~isempty(time)
    esm = convertgravity(esm, "GRAV", options.Quantity, ...
        EquatorRadius=equatorRadius, LoveNumSource="ISSM");
end

time = time(:);

if options.OutputFormat == "traditional"
    esm = permute(esm, [2, 3, 1]);
end
end

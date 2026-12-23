%% AVERAGETEMPORALTOFILE - Computes a mean or root mean square for each target epoch.
% Work in progress. This step computes each grid without writing it.
% Timestamps have equal weights and missing samples are omitted per cell.
% Input epoch means are weighted by overlap duration. Incomplete coverage
% gives an all-NaN grid. A missing input epoch mean propagates per cell.
%
% Input arguments
%   inPath - Path to the source netCDF file.
%   inVar - Numeric variable with time along the third dimension.
%       Size: (nX, nY, nTime).
%   inTime - Sample timestamps or input epoch bounds.
%       Use datetime values or serial date numbers.
%       A vector always contains timestamps, including a 1-by-2 row.
%       Size: (nTime, 1), (1, nTime) or (nTime, 2).
%   timeBound - Start and exclusive end of each target epoch.
%       Use datetime values or serial date numbers.
%       Size: (nEpochs, 2).
%   Method (name-value) - Arithmetic mean ("mean") or root mean square ("rms").
%       Default method: "mean".
%
% See also
%   ulmo.time.selectTimeRange, ulmo.time.averageTemporal, ulmo.nc.readVariable

function averageTemporalToFile(inPath, inVar, outPath, outVar, inTime, timeBound, options)

arguments (Input)
    inPath (1, 1) string {mustBeFile}
    inVar (1, 1) string {mustBeNonzeroLengthText}
    outPath (1, 1) string {mustBeFile}
    outVar (1, 1) string {mustBeNonzeroLengthText}
    inTime {mustBeA(inTime, {'datetime', 'numeric'})}
    timeBound {mustBeA(timeBound, {'datetime', 'numeric'}), mustBeTimeBounds}
    options.Method (1, 1) string ...
        {mustBeMember(options.Method, ["mean", "rms"])} = "mean"
end

info = ncinfo(inPath, inVar);
assert(isfield(info, 'Datatype') && ~ismember(info.Datatype, ["char", "string"]), ...
    'ULMO:averageTemporalToFile:InvalidVariable', 'Supply the name of a numeric variable.');
assert(numel(info.Dimensions) == 3, 'ULMO:Epochs:DimensionMismatch', ...
    'Supply a three-dimensional variable with time along dimension three.');

if isvector(inTime)
    inTime = inTime(:);
else
    mustBeTimeBounds(inTime);
end
assert(size(inTime, 1) == info.Size(3), 'ULMO:Epochs:DimensionMismatch', ...
    'Supply one timestamp or one pair of bounds for each grid along dimension three.');

if isnumeric(inTime)
    inTime = datetime(inTime, 'ConvertFrom', 'datenum');
end
if isnumeric(timeBound)
    timeBound = datetime(timeBound, 'ConvertFrom', 'datenum');
end

isRms = options.Method == "rms";

for iEpoch = 1:size(timeBound, 1)
    target = timeBound(iEpoch, :);
    [~, idxs] = ulmo.time.selectTimeRange(inTime, target);
    if isempty(idxs)
        values = nan(info.Size(1:2));
    else
        first = idxs(1);
        last = idxs(end);
        values = ulmo.nc.readVariable(inPath, inVar, [1, 1, first], [Inf, Inf, last - first + 1]);

        if isRms
            % Promote integers before squaring to avoid saturation
            if isinteger(values), values = double(values); end
            values = values .^ 2;
        end
        values = ulmo.time.averageTemporal(inTime(first:last, :), values, target);
        if isRms, values = sqrt(values); end
    end
end
end

%% Subfunctions
function mustBeTimeBounds(bounds)
if ~ismatrix(bounds) || size(bounds, 2) ~= 2
    error('ULMO:Epochs:InvalidTimeBound', ...
        'Epoch time bounds must be specified as an N-by-2 array.');
elseif (isnumeric(bounds) && ~isreal(bounds)) || any(~isfinite(bounds), 'all') || ...
        any(~isfinite(bounds(:, 2) - bounds(:, 1))) || any(bounds(:, 2) <= bounds(:, 1))
    error('ULMO:Epochs:InvalidTimeBound', ...
        'Epochs must have two finite bounds with end > start.');
end
end

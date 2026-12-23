%% AVERAGETEMPORALTOFILE - Writes a mean or root mean square to netCDF for each target epoch.
% Input and target epochs must have nondecreasing start times.
% Sample timestamps can be in any order.
%
% Syntax
%   ulmo.time.averageTemporalToFile(inPath, inVar, outPath, outVar, inTime, timeBound)
%   ulmo.time.averageTemporalToFile(__, Method = "rms")
%
% Input arguments
%   inPath - Path to the source netCDF file.
%   inVar - Numeric variable with time along the third dimension.
%       Size: (nX, nY, nTime).
%   outPath - Path to the existing destination netCDF file.
%   outVar - Numeric variable to receive the results in target order.
%       Size: (nX, nY, nEpochs) or larger along the third dimension.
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
% Output file content
%   The caller defines the variable, storage precision, coordinates and metadata.
%   For missing integer results, define a _FillValue that ncwrite can convert
%   to the packing precision and back without changing the stored code.
%   Otherwise, readers may interpret missing cells as valid values.
%
% See also
%   ulmo.time.selectTimeRange, ulmo.time.averageTemporal, ulmo.nc.readVariable, ulmo.nc.createVariable

function averageTemporalToFile(inPath, inVar, outPath, outVar, inTime, timeBound, options)

arguments (Input)
    inPath (1, 1) string {mustBeFile}
    inVar (1, 1) string {mustBeNonzeroLengthText}
    outPath (1, 1) string {mustBeFile}
    outVar (1, 1) string {mustBeNonzeroLengthText}
    inTime {mustBeA(inTime, {'datetime', 'numeric'})}
    timeBound (:, 2) {ulmo.time.mustBeTimeBounds(timeBound, RequireSorted = 1), ...
        mustBeA(timeBound, {'datetime', 'numeric'})}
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
    ulmo.time.mustBeTimeBounds(inTime, RequireSorted = true);
end
assert(size(inTime, 1) == info.Size(3), 'ULMO:Epochs:DimensionMismatch', ...
    'Supply one timestamp or one pair of bounds for each grid along dimension three.');

if isnumeric(inTime)
    inTime = datetime(inTime, 'ConvertFrom', 'datenum');
end
if isnumeric(timeBound)
    timeBound = datetime(timeBound, 'ConvertFrom', 'datenum');
end
if isempty(timeBound), return; end

% Check the destination before writing
outInfo = ncinfo(outPath, outVar);
assert(isfield(outInfo, 'Datatype') && ~ismember(outInfo.Datatype, ["char", "string"]), ...
    'ULMO:averageTemporalToFile:InvalidVariable', 'Supply a numeric destination variable.');
assert(numel(outInfo.Dimensions) == 3 && isequal(outInfo.Size(1:2), info.Size(1:2)) && ...
    (outInfo.Dimensions(3).Unlimited || outInfo.Size(3) >= size(timeBound, 1)), ...
    'ULMO:Epochs:DimensionMismatch', ...
    'The destination must match the input grid and have room for every target epoch.');

% Empty targets produce double grids even when the source decodes to single
% NCWRITE packs mixed types in double before inserting the fill code
checkSingle = false;
checkDouble = false;
if startsWith(outInfo.Datatype, ["int", "uint"])
    attrs = outInfo.Attributes;
    hasFill = ~isempty(attrs) && any(strcmp({attrs.Name}, '_FillValue'));
    fill = outInfo.FillValue;
    checkDouble = ~hasFill || cast(double(fill), 'like', fill) ~= fill;
    checkSingle = checkDouble;
    if hasFill
        packing = attrs(ismember({attrs.Name}, {'scale_factor', 'add_offset'}));
        if all(arrayfun(@(attr) isa(attr.Value, 'single'), packing))
            checkSingle = cast(single(fill), 'like', fill) ~= fill;
        end
    end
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

    scanForNaN = (checkSingle && isa(values, 'single')) || (checkDouble && isa(values, 'double'));
    if scanForNaN && any(isnan(values), 'all')
        assert(hasFill, 'ULMO:averageTemporalToFile:MissingFillValue', ...
            'Define a _FillValue on the integer destination to store missing cells.');
        error('ULMO:averageTemporalToFile:IncompatibleFillValue', ...
            'Choose a _FillValue that can be stored without loss at the packing precision.');
    end

    ncwrite(outPath, outVar, values, [1, 1, iEpoch]);
end
end

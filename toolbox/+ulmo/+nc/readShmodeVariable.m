%% READSHMODEVARIABLE - Reads selected timestamps and degrees of a real harmonic field.
%
% Syntax
%   values = ulmo.nc.readShmodeVariable(path, name)
%   values = ulmo.nc.readShmodeVariable(path, name, TimeSlice = [first, count])
%   values = ulmo.nc.readShmodeVariable(path, name, Lmax = 60)
%   values = ulmo.nc.readShmodeVariable(path, name, TimeSlice = [5, 3], Lmax = 60)
%   values = ulmo.nc.readShmodeVariable(path, name, ShFormat = "lmcs", DimensionOrder = "timefirst")
%
% Input arguments
%   path - NetCDF file containing the field.
%   name - Name of the data variable.
%   TimeSlice (name-value) - [first, count] gives the one-based start index
%       and number of consecutive timestamps. Use Inf to read to the end
%       or zero to return an empty selection. [5, 3] reads indices 5 to 7.
%       Default selection: [1, Inf] (all timestamps).
%   Lmax (name-value) - Highest degree to read, limited to the stored degree.
%       Default degree: [] (all modes).
%   ShFormat (name-value) - "mode" for signed orders or "lmcs" for [l, m, C, S] rows.
%       Default format: "mode".
%   DimensionOrder (name-value) - Position of the time dimension, "timefirst" or "timelast".
%       Default order: "timelast".
%
% Input file content
%   The named variable has dimensions (time, sh_mode) in netCDF, with
%   complete degrees from zero and signed orders from -l through l.
%
% Output arguments
%   values - Coefficients for the selected degrees and timestamps.
%       "mode", "timelast": (nModes, nTimes).
%       "mode", "timefirst": (nTimes, nModes).
%       "lmcs", "timelast": (nRows, 4, nTimes).
%       "lmcs", "timefirst": (nTimes, nRows, 4).
%
% See also
%   ulmo.nc.readTimeAxis, ulmo.nc.readTimeBound, ulmo.nc.writeShmodeVariable, ulmo.sh.shmode2shlmcs
%
% Created by
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

function values = readShmodeVariable(path, name, options)

arguments (Input)
    path (1, 1) string {mustBeFile}
    name (1, 1) string {mustBeNonzeroLengthText}
    options.TimeSlice double {mustBeTimeSlice} = [1, Inf]
    options.Lmax double {mustBeScalarOrEmpty, mustBeInteger, mustBeNonnegative} = []
    options.ShFormat (1, 1) string {mustBeMember(options.ShFormat, ["mode", "lmcs"])} = "mode"
    options.DimensionOrder (1, 1) string ...
        {mustBeMember(options.DimensionOrder, ["timefirst", "timelast"])} = "timelast"
end

first = options.TimeSlice(1);
count = options.TimeSlice(2);
% Complete degrees form a contiguous prefix in signed order.
fieldSize = ncinfo(path, name).Size;
nModes = fieldSize(1);
if ~isempty(options.Lmax)
    nModes = min(nModes, (options.Lmax + 1)^2);
end
if count == 0
    values = zeros(nModes, 0);
else
    values = ncread(path, name, [1, first], [nModes, count]);
    values = reshape(values, nModes, []);
end

if options.ShFormat == "lmcs"
    values = ulmo.sh.shmode2shlmcs(values, DimensionOrder = options.DimensionOrder);
elseif options.DimensionOrder == "timefirst"
    values = values.';
end
end

%% Subfunctions
function mustBeTimeSlice(timeSlice)
assert(isvector(timeSlice) && numel(timeSlice) == 2 && isreal(timeSlice) && ...
    isfinite(timeSlice(1)) && timeSlice(1) >= 1 && timeSlice(2) >= 0 && ...
    all(timeSlice == fix(timeSlice)), 'ULMO:readShmodeVariable:InvalidTimeSlice', ...
    'Supply [first, count] with a positive integer index and a nonnegative integer count or Inf.');
end

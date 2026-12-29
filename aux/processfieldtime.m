%% PROCESSFIELDTIME - Averages or interpolates fields in time.
%
% Syntax
%   [time, timeBound, a] = PROCESSFIELDTIME(inTime, a, TimeStep = step, Method = method)
%   [time, ~, a, b] = PROCESSFIELDTIME(inTime, a, b, TimeStep = step, Method = method, TimeRange = limits)
%
% Input arguments
%   inTime - Native sample timestamps.
%       Supply a nonempty datetime vector of finite, strictly increasing values.
%   fields (repeating) - One or more numeric fields with time on the third dimension.
%       Size of each field: (nX, nY, nNativeTime). Spatial sizes may differ.
%   TimeStep (required name-value) - Native sampling ([]), a positive scalar number of days or
%       duration, or one of the names 'midmonth' and 'GRACE'.
%   Method (required name-value) - Interpolation method or 'mean' for fixed-step averaging.
%       Named steps always use epoch means. Native sampling returns all
%       fields and timestamps directly, regardless of Method or TimeRange.
%   TimeRange (name-value) - Inclusive time limits for temporal processing.
%       Monthly and GRACE means select epochs by midpoint. Fixed-step
%       means start at the lower limit and include epoch starts up to
%       the upper limit. Each epoch uses all its available native samples.
%       Size: two-element vector or empty.
%       Default range: [] (full native date range).
%
% Output arguments
%   time - Processed datetime column vector.
%       Size: (nTime, 1).
%   timeBound - Start and exclusive end of each averaging epoch.
%       Size: (nTime, 2) for means or (0, 2) for native and interpolated samples.
%   fields (repeating) - Processed fields in input order with their original units.
%       Size of each field: (nX, nY, nTime).
%       All fields are processed even if fewer outputs are requested.
%
% See also
%   normalisetimeconfig, interptemporal, ulmo.time.buildEpochBounds, ulmo.time.averageTemporal
%
% Created by
%   2026/11/06, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

function [time, timeBound, fields] = processfieldtime(inTime, fields, options)
arguments (Input)
    inTime (:, 1) datetime {mustBeNonempty, mustBeFinite}
end

arguments (Input, Repeating)
    fields {mustBeNumeric}
end

arguments (Input)
    options.TimeStep {mustBeTimeStep}
    options.Method {mustBeTextScalar}
    options.TimeRange = []
end

arguments (Output)
    time (:, 1) datetime
    timeBound (:, 2) datetime
end

arguments (Output, Repeating)
    fields {mustBeNumeric}
end

assert(isfield(options, 'TimeStep'), 'ULMO:processfieldtime:MissingTimeStep', 'Specify TimeStep.');
assert(isfield(options, 'Method'), 'ULMO:processfieldtime:MissingMethod', 'Specify Method.');
assert(issorted(inTime, 'strictascend'), 'ULMO:processfieldtime:InvalidTime', ...
    'Input timestamps must be strictly increasing.');
assert(~isempty(fields), 'ULMO:processfieldtime:EmptyFields', 'Supply at least one field.');

for iField = 1:numel(fields)
    assert(ndims(fields{iField}) <= 3 && size(fields{iField}, 3) == numel(inTime), ...
        'ULMO:processfieldtime:DimensionMismatch', ...
        'Field %d must have at most three dimensions and one time slice per timestamp.', iField);
end

[timeStep, method, useMean] = normalisetimeconfig(options.TimeStep, options.Method);
timeBound = NaT(0, 2);

if isempty(timeStep), time = inTime; return; end

if useMean
    timeBound = ulmo.time.buildEpochBounds(inTime, timeStep, options.TimeRange);
end

for iField = 1:numel(fields)
    if useMean
        [fields{iField}, time] = ulmo.time.averageTemporal(inTime, fields{iField}, timeBound);
    else
        [fields{iField}, time] = interptemporal(inTime, fields{iField}, ...
            timeStep, method, TimeRange = options.TimeRange, BeQuiet = true);
    end
end
end

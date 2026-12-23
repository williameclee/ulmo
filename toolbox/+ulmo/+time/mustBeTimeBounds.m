%% MUSTBETIMEBOUNDS - Validates epoch bounds and their correspondence to observations.
%
% Syntax
%   ulmo.time.mustBeTimeBounds(bounds)
%   ulmo.time.mustBeTimeBounds(bounds, t)
%   ulmo.time.mustBeTimeBounds(__, RequireSorted = true)
%
% Input arguments
%   bounds - Start and end of each epoch.
%       Size: (nEpoch, 2).
%   t (optional) - Observation times.
%       Supply one row of bounds per observation using the same time type as t.
%       Size: (nEpoch, 1) or (1, nEpoch).
%   RequireSorted (name-value) - Whether to require nondecreasing epoch starts.
%       Equal starts and overlapping epochs are permitted.
%       Default value: false.
%
% Created by
%   2026/12/23, En-Chi Lee (williameclee@gmail.com)

function mustBeTimeBounds(bounds, t, options)

arguments (Input)
    bounds
    t = []
    options.RequireSorted (1, 1) logical = false
end

if isempty(bounds), return; end

errorId = 'ULMO:mustBeTimeBounds:InvalidTimeBounds';
if ~ismatrix(bounds) || size(bounds, 2) ~= 2
    error(errorId, 'Supply epoch bounds as an N-by-2 array.');
end

if ~((isnumeric(bounds) && isreal(bounds)) || isdatetime(bounds) || isduration(bounds))
    error(errorId, 'Supply real numeric, datetime or duration bounds.');
end

if nargin == 2
    sameType = (isnumeric(bounds) && isnumeric(t)) ...
        || (isdatetime(bounds) && isdatetime(t)) || (isduration(bounds) && isduration(t));
    if ~sameType || size(bounds, 1) ~= numel(t)
        error(errorId, ...
            'Supply one pair of bounds per observation using the same time type as t.');
    end
end

if any(~isfinite(bounds), 'all') || any(bounds(:, 2) <= bounds(:, 1)) ...
        || any(~isfinite(bounds(:, 2) - bounds(:, 1)))
    error(errorId, 'Epochs must have finite endpoints and finite, positive widths.');
end

if options.RequireSorted && ~issorted(bounds(:, 1))
    error(errorId, 'Epoch start times must be nondecreasing.');
end
end

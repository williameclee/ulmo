%% ulmo.slepian.resolveSlepianModeCount - Resolves the number of modes to retain.
%
% Syntax
%   J = ulmo.slepian.resolveSlepianModeCount(request, available)
%   J = ulmo.slepian.resolveSlepianModeCount(request, available, shannonNum)
%   J = ulmo.slepian.resolveSlepianModeCount(__, SuppliedBasis=true)
%
% Input arguments
%   request - Positive integer, "all" or "Shannon".
%   available - Number of columns in the basis before selection.
%   shannonNum (optional) - Shannon number of the full basis.
%       Required only for "Shannon". Round to the nearest integer and
%       retain at least one mode, up to the available count.
%   SuppliedBasis (name-value) - Whether the caller supplied the basis.
%       If a numeric or rounded Shannon count exceeds the supplied width,
%       warn and retain all supplied columns. For a computed basis, an
%       excessive numeric count raises an error.
%       Default flag: false.
%
% Output arguments
%   J - Number of retained modes.
%
% See also
%   ulmo.slepian.selectSlepianModes
%
% Created by
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function J = resolveSlepianModeCount(request, available, shannonNum, options)
arguments (Input)
    request
    available (1, 1) double {mustBeFinite, mustBeInteger, mustBePositive}
    shannonNum {mustBeNumeric, mustBeScalarOrEmpty, mustBeReal, mustBeFinite, mustBeNonnegative} = []
    options.SuppliedBasis (1, 1) logical = false
end

isText = isStringScalar(request) || (ischar(request) && isrow(request));
if isText && strcmpi(request, "all")
    J = available;
    return
elseif isText && strcmpi(request, "Shannon")
    assert(~isempty(shannonNum), 'ULMO:resolveSlepianModeCount:MissingShannonNumber', ...
        'Supply the full Shannon number for a "Shannon" request.');
    J = max(1, round(double(shannonNum)));
else
    assert(isnumeric(request) && isscalar(request) && isreal(request) && ...
        isfinite(request) && request > 0 && request == fix(request), ...
        'ULMO:resolveSlepianModeCount:InvalidTruncation', ...
        'Specify a positive integer, "all" or "Shannon".');
    J = double(request);
    assert(options.SuppliedBasis || J <= available, ...
        'ULMO:resolveSlepianModeCount:TooManyModes', ...
        'Requested %d modes, but only %d are available.', J, available);
end

if options.SuppliedBasis && J > available
    warning('ULMO:resolveSlepianModeCount:InsufficientModes', ...
        'Requested %d modes. Retaining all %d supplied modes.', J, available);
end
J = min(J, available);
end

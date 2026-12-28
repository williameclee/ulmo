%% MUSTBETRUNCATION - Validates a Slepian mode count or selection keyword.
%
% Syntax
%   ulmo.slepian.mustBeTruncation(request)
%
% Input arguments
%   request - Positive integer, "all" or "Shannon".
%       Text is case-insensitive.
%
% See also
%   ulmo.slepian.resolveSlepianModeCount
%
% Created by
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function mustBeTruncation(request)
if isnumeric(request)
    valid = isscalar(request) && isreal(request) && isfinite(request) && ...
        request > 0 && request == fix(request);
else
    valid = (isStringScalar(request) || (ischar(request) && isrow(request))) && ...
        any(strcmpi(request, {'all', 'Shannon'}));
end

% Keep the count resolver's error identifier for all callers.
assert(valid, 'ULMO:resolveSlepianModeCount:InvalidTruncation', ...
    'Specify a positive integer, "all" or "Shannon".');
end

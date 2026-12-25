%% PARSEGRACEHEADER - Extracts one reference parameter from a GRACE header.
%
% Syntax
%   value = parseGraceHeader(header, parameter)
%
% Input arguments
%   header - Text preceding the first GRCOF2 record in an RL05 or RL06 file.
%   parameter - Name of the requested parameter.
%       Supported values: "earth_gravity_param" and "mean_equator_radius".
%
% Output arguments
%   value - Earth's gravitational parameter or mean equatorial radius.
%       Unit: m^3/s^2 for the gravitational parameter or m for the radius.
%
% See also
%   readGraceStokes, readGraceEpochs
%
% Created by
%   2026/12/25, En-Chi Lee (williameclee@gmail.com)

function value = parseGraceHeader(header, parameter)

arguments (Input)
    header (1, :) char
    parameter (1, 1) string {mustBeMember(parameter, ["earth_gravity_param", "mean_equator_radius"])}
end

arguments (Output)
    value (1, 1) double
end

% Legacy support for RL05, whose header looks like:
% EARTH 0.3986004415E+15 0.6378136300E+07
earth = regexp(header, '(?m)^EARTH[ \t]+([^\r\n]+)', 'tokens', 'once');

if ~isempty(earth)
    % RL05 stores GM first and radius second, extract the requested one
    fields = regexp(earth{1}, '\S+', 'match');
    iField = 1 + (parameter == "mean_equator_radius");
    token = '';
    if numel(fields) >= iField
        token = fields{iField};
    end
else
    % RL06
    token = extractRl06Value(header, parameter);
end

% Both formats can use Fortran D exponents
value = str2double(regexprep(token, '[dD]', 'E'));
assert(isreal(value) && isfinite(value) && value > 0, ...
    'ULMO:parseGraceHeader:InvalidHeader', 'Missing or invalid %s in GRACE header.', parameter);
end

%% Subfunctions
function token = extractRl06Value(header, param)
% RL06 header looks like:
%     earth_gravity_param   :
%       long_name           : gravitational constant times mass of Earth
%       units               : m3/s2
%       value               : 3.9860044150E+14
%     mean_equator_radius   :
%       long_name           : mean equator radius
%       units               : meters
%       value               : 6.3781363000E+06

token = '';
key = ['(?m)^([ \t]*)', char(param), '[ \t]*:[^\r\n]*'];
[keyEnd, indent] = regexp(header, key, 'end', 'tokens', 'once');
if isempty(keyEnd)
    return
end

lines = regexp(header(keyEnd + 1:end), '\r?\n', 'split');
for iLine = 1:numel(lines)
    line = lines{iLine};
    first = regexp(line, '\S', 'once');
    if isempty(first) || line(first) == '#'
        continue
    end

    % A sibling or parent attribute ends the search for this value
    if first - 1 <= numel(indent{1})
        return
    end

    match = regexp(line, '^\s*value\s*:\s*(\S+)', 'tokens', 'once');
    if ~isempty(match)
        token = match{1};
        return
    end
end
end

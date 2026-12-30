%% RESOLVEEARTHQUAKESPECS - Resolves earthquake names, epicentres, origin times, and relaxation timescales.
%
% Syntax
%   [coords, ids, origins, timescales] = ulmo.seismic.processing.resolveEarthquakeSpecs(eqs)
%   [__] = ulmo.seismic.processing.resolveEarthquakeSpecs(eqs, Origins = origins)
%   [__] = ulmo.seismic.processing.resolveEarthquakeSpecs(eqs, Origins = origins, ...
%       RelaxationTimescales = years([2, NaN]))
%
% Input arguments
%   eqs - Earthquake names, aliases, [longitude, latitude] pairs in degrees,
%       or a cell vector mixing names and pairs.
%       Text matching ignores case, spaces and punctuation.
%   Origins (name-value) - Origin times.
%       A supplied origin overrides the catalogue origin. NaT keeps the catalogue origin.
%       Supply an origin for every epicentre without a catalogue origin.
%       Default origin: catalogue origin.
%   RelaxationTimescales (name-value) - Relaxation timescale shared by
%       all earthquakes or relaxation timescales per earthquake.
%       A missing entry keeps that earthquake's catalogue value. For multiple
%       earthquakes, supply a full vector when any entry is missing.
%       Use [] to fit co-seismic steps alone for all earthquakes.
%       Default timescales: matched catalogue values.
%
% Output arguments
%   coords - Epicentre coordinates in [longitude, latitude] order.
%       Size: (nEqs, 2).
%       Unit: degree.
%   ids - Earthquake identifiers.
%       Catalogue names with yyyyMMdd appended for a different
%       origin day, or X<lon>Y<lat>O<yyyyMMdd> for unmatched epicentres.
%       Size: (nEqs, 1).
%   origins - Origin times rounded to the nearest UTC day.
%       Size: (nEqs, 1).
%   timescales - Resolved post-seismic relaxation timescales.
%       A blank catalogue value or unmatched epicentre without an override
%       gives years(NaN), which selects a co-seismic step alone.
%       Size: (nEqs, 1).
%
% Input files
%   earthquake_catalogue.csv
%       Earthquake names, aliases, epicentres, origin times and optional
%       relaxation timescales in years.
%
% See also
%   ulmo.seismic.grace2seismic
%
% Created by
%   2026/12/16, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/25, En-Chi Lee (williameclee@gmail.com)

function [coords, ids, origins, timescales] = resolveEarthquakeSpecs(eqs, options)

arguments (Input)
    eqs
    options.Origins (:, 1) datetime = NaT(0, 1)
    options.RelaxationTimescales
end

arguments (Output)
    coords (:, 2) double
    ids (:, 1) string
    origins (:, 1) datetime
    timescales (:, 1) duration
end

if isnumeric(eqs)
    assert(ismatrix(eqs) && size(eqs, 2) == 2, ...
        'ULMO:resolveEarthquakeSpecs:InvalidInput', 'Epicentres must have two columns.');
    eqs = num2cell(eqs, 2);
elseif ischar(eqs)
    eqs = {eqs};
elseif isstring(eqs)
    eqs = num2cell(eqs);
end

assert(iscell(eqs) && isvector(eqs) && ~isempty(eqs), ...
    'ULMO:resolveEarthquakeSpecs:InvalidInput', 'Supply a nonempty earthquake vector.');

[catalog, aliases] = loadCatalogue();

coords = zeros(numel(eqs), 2);
ids = strings(numel(eqs), 1);
catOrigins = NaT(numel(eqs), 1);
timescales = years(NaN(numel(eqs), 1));

for iEq = 1:numel(eqs)
    [coords(iEq, :), ids(iEq), catOrigins(iEq), timescales(iEq)] = resolveOneEarthquake( ...
        eqs{iEq}, catalog, aliases);
end

origins = catOrigins;
userOrigins = options.Origins;
if ~isempty(userOrigins)
    % Preserve the public error identifiers for invalid origin times.
    assert(numel(userOrigins) == numel(eqs), 'ULMO:grace2seismic:EventCount', ...
        'Supply one origin time per earthquake or omit the argument to use catalogue origins.');

    supplied = ~isnat(userOrigins);
    assert(all(isfinite(userOrigins(supplied))), 'ULMO:grace2seismic:InvalidDates', ...
        'Supplied origin times must be finite.');
    if ~isempty(userOrigins.TimeZone)
        userOrigins.TimeZone = 'UTC';
        userOrigins.TimeZone = '';
    end
    origins(supplied) = dateshift(userOrigins(supplied) + hours(12), 'start', 'day');
end

if isfield(options, 'RelaxationTimescales')
    timescales = applyTimescaleOverrides(timescales, options.RelaxationTimescales);
end
assert(all(ismissing(timescales) | (isfinite(timescales) & timescales > seconds(0))), ...
    'ULMO:grace2seismic:InvalidRelaxationTimescales', ...
    'Each resolved relaxation timescale must be finite and positive.');

unresolved = find(isnat(origins), 1);
assert(isempty(unresolved), ...
    'ULMO:resolveEarthquakeSpecs:MissingOriginTime', ...
    'Supply an origin time for earthquake %d at [%g, %g]. No catalogue origin is available.', ...
    unresolved, coords(unresolved, 1), coords(unresolved, 2));

% Append the origin day for unmatched epicentres and overrides on a different day.
needsOrigin = isnat(catOrigins) | origins ~= catOrigins;
ids(needsOrigin) = ids(needsOrigin) + string(origins(needsOrigin), 'yyyyMMdd');
end

%% Subfunctions
function timescales = applyTimescaleOverrides(timescales, overrides)
if isempty(overrides) && (isnumeric(overrides) || isduration(overrides))
    timescales(:) = years(NaN);
    return
end

assert(isduration(overrides) && isvector(overrides), ...
    'ULMO:grace2seismic:InvalidRelaxationTimescales', ...
    'Supply a duration scalar, a duration vector or [].');
if isscalar(overrides) && ~ismissing(overrides)
    timescales(:) = overrides;
else
    assert(numel(overrides) == numel(timescales), 'ULMO:grace2seismic:EventCount', ...
        'Supply one timescale per earthquake or a shared timescale.');
    supplied = ~ismissing(overrides);
    timescales(supplied) = overrides(supplied);
end
end

function names = normaliseName(names)
names = regexprep(replace(lower(names), "ō", "o"), '[^a-z0-9]', '');
end

function [catalog, aliases] = loadCatalogue()
folder = fileparts(fileparts(mfilename('fullpath')));
path = fullfile(folder, "earthquake_catalogue.csv");
opts = detectImportOptions(path, TextType = "string");
opts = setvartype(opts, "time", "string");
% Read blank timescales as NaN even when the entire column is empty.
opts = setvartype(opts, "relaxation_timescale_yr", "double");
opts.ImportErrorRule = "error";
catalog = readtable(path, opts);
catalog.time = datetime(catalog.time, InputFormat = "yyyy-MM-dd");
aliases = cell(height(catalog), 1);

for iEq = 1:height(catalog)
    eqAliases = normaliseName(...
        [catalog.name(iEq); split(catalog.aliases(iEq), "/")]);
    aliases{iEq} = eqAliases(strlength(eqAliases) > 0);
end
end

function [coord, id, origin, timescale] = resolveOneEarthquake(eq, catalogue, aliases)
if ischar(eq)
    assert(isrow(eq), ...
        'ULMO:resolveEarthquakeSpecs:InvalidInput', 'Each name must be scalar text.');
    eq = string(eq);
end

if isstring(eq)
    assert(isscalar(eq) && ~ismissing(eq), ...
        'ULMO:resolveEarthquakeSpecs:InvalidInput', 'Each name must be a nonmissing string scalar.');
    iCatEq = find(cellfun(@(list) any(list == normaliseName(eq)), aliases), 1);
    assert(~isempty(iCatEq), ...
        'ULMO:resolveEarthquakeSpecs:UnknownName', ...
        'Unknown earthquake "%s". Supply a catalogue name, alias or [longitude, latitude].', ...
        eq);
else
    assert(isnumeric(eq) && isreal(eq) && isequal(size(eq), [1, 2]) && ...
        all(isfinite(eq)) && abs(eq(2)) <= 90, ...
        'ULMO:resolveEarthquakeSpecs:InvalidInput', ...
        'Each coordinate entry must be a finite [longitude, latitude] pair with latitude in [-90, 90].');
    coord = double(eq);

    % Standardise coordinates
    if coord(1) < -180 || coord(1) >= 180
        coord(1) = mod(coord(1) + 180, 360) - 180;
    end

    if abs(coord(2)) == 90
        coord(1) = 0;
    end

    iCatEq = find(all(abs([catalogue.longitude, catalogue.latitude] - coord) <= 1e-10, 2), 1);
end

% Build the identifier
if isempty(iCatEq) % No catalogue match
    id = "X" + num2filename(coord(1)) + "Y" + num2filename(coord(2)) + "O";
    origin = NaT;
    timescale = years(NaN);
else
    coord = [catalogue.longitude(iCatEq), catalogue.latitude(iCatEq)];
    id = catalogue.name(iCatEq);
    assert(~contains(id, "_"), 'ULMO:resolveEarthquakeSpecs:InvalidCatalogueName', ...
        'Catalogue names must not contain underscores.');
    origin = catalogue.time(iCatEq);
    timescale = years(catalogue.relaxation_timescale_yr(iCatEq));
end
end

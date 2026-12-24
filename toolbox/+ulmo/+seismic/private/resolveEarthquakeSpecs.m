%% RESOLVEEARTHQUAKESPECS - Resolves earthquake names, epicentres, dates and relaxation timescales.
%
% Syntax
%   [coords, names, times, timescales, isCanonical] = resolveEarthquakeSpecs(events)
%   [__] = resolveEarthquakeSpecs(events, eqTimes)
%
% Input arguments
%   events - Event names, aliases, [longitude, latitude] pairs in degrees,
%       or a cell vector mixing names and pairs. Text matching ignores case,
%       spaces and punctuation.
%   eqTimes (optional) - Datetime vector, one time per event.
%       Supplied times override catalogue dates.
%       Default value: NaT(0, 1).
%   MustHaveTime (name-value) - Whether all events must have a resolved time.
%       Default flag: false.
%
% Output arguments
%   coords - Epicentre coordinates.
%   names - Normalised event names or encoded coordinates.
%   times - Resolved UTC days, or NaT if neither input nor catalogue gives a date.
%   timescales - Post-seismic relaxation durations in event order.
%       A blank catalogue value or unmatched epicentre gives years(NaN).
%       Overriding an event date preserves its catalogue timescale.
%   isCanonical - Logical column vector. True when the epicentre matches a
%       catalogue entry and the resolved day equals its catalogue date.
%
% Created by
%   2026/12/16, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/24, En-Chi Lee (williameclee@gmail.com)

function [coords, names, times, timescales, isCanonical] = resolveEarthquakeSpecs(events, eqTimes, options)

arguments (Input)
    events
    eqTimes (:, 1) datetime = NaT(0, 1)
    options.MustHaveTime (1, 1) logical = false
end

arguments (Output)
    coords (:, 2) double
    names (:, 1) string
    times (:, 1) datetime
    timescales (:, 1) duration
    isCanonical (:, 1) logical
end

if isnumeric(events)
    assert(ismatrix(events) && size(events, 2) == 2, ...
        'ULMO:resolveEarthquakeSpecs:InvalidInput', 'Epicentres must have two columns.');
    events = num2cell(events, 2);
elseif ischar(events)
    events = {events};
elseif isstring(events)
    events = num2cell(events);
end

assert(iscell(events) && isvector(events) && ~isempty(events), ...
    'ULMO:resolveEarthquakeSpecs:InvalidInput', 'Supply a nonempty event vector.');

[catalog, aliases] = loadEqCatelogue();

coords = zeros(numel(events), 2);
names = strings(numel(events), 1);
catTimes = NaT(numel(events), 1);
timescales = years(NaN(numel(events), 1));

for iEvent = 1:numel(events)
    [coords(iEvent, :), names(iEvent), catTimes(iEvent), timescales(iEvent)] = resolveoneearthquake( ...
        events{iEvent}, catalog, aliases);
end

times = catTimes;
if ~isempty(eqTimes)
    % Preserve the public error identifiers for invalid event dates.
    assert(numel(eqTimes) == numel(events), 'ULMO:grace2seismic:EventCount', ...
        'Supply one time per event or omit eqTimes to use catalogue dates.');

    supplied = ~isnat(eqTimes);
    assert(all(isfinite(eqTimes(supplied))), 'ULMO:grace2seismic:InvalidDates', ...
        'Supplied event times must be finite.');
    times(supplied) = dateshift(eqTimes(supplied) + hours(12), 'start', 'day');
end

isCanonical = ~isnat(catTimes) & times == catTimes;

unresolved = find(isnat(times), 1);
if options.MustHaveTime && ~isempty(unresolved)
    error('ULMO:resolveEarthquakeSpecs:MissingEventTime', ...
        'Supply a date for event %d at [%g, %g]. No catalogue date is available.', ...
        unresolved, coords(unresolved, 1), coords(unresolved, 2));
end
end

%% Subfunctions
function names = normalisename(names)
names = regexprep(replace(lower(names), "ō", "o"), '[^a-z0-9]', '');
end

function [catalog, aliases] = loadEqCatelogue()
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

for iEvent = 1:height(catalog)
    eventAliases = normalisename(...
        [catalog.name(iEvent); split(catalog.aliases(iEvent), "/")]);
    aliases{iEvent} = eventAliases(strlength(eventAliases) > 0);
end
end

function [coord, name, time, timescale] = resolveoneearthquake(event, catalog, aliases)
if ischar(event)
    assert(isrow(event), ...
        'ULMO:resolveEarthquakeSpecs:InvalidInput', 'Each name must be scalar text.');
    event = string(event);
end

if isstring(event)
    assert(isscalar(event) && ~ismissing(event), ...
        'ULMO:resolveEarthquakeSpecs:InvalidInput', 'Each name must be a nonmissing string scalar.');
    iCatEvent = find(cellfun(@(list) any(list == normalisename(event)), aliases), 1);
    assert(~isempty(iCatEvent), ...
        'ULMO:resolveEarthquakeSpecs:UnknownName', ...
        'Unknown earthquake "%s". Supply a catalogue name, alias or [longitude, latitude].', ...
        event);
else
    assert(isnumeric(event) && isreal(event) && isequal(size(event), [1, 2]) && ...
        all(isfinite(event)) && abs(event(2)) <= 90, ...
        'ULMO:resolveEarthquakeSpecs:InvalidInput', ...
        'Each coordinate entry must be a finite [longitude, latitude] pair with latitude in [-90, 90].');
    coord = double(event);

    % Standardise coordinates
    if coord(1) < -180 || coord(1) >= 180
        coord(1) = mod(coord(1) + 180, 360) - 180;
    end

    if abs(coord(2)) == 90
        coord(1) = 0;
    end

    iCatEvent = find(all(abs([catalog.longitude, catalog.latitude] - coord) <= 1e-10, 2), 1);
end

if isempty(iCatEvent)
    % Doesn't match any earthquake in the catalogue:
    % Use the epicentre as the name
    name = string(num2filename(coord(1))) + "_" + num2filename(coord(2));
    time = NaT;
    timescale = years(NaN);
else
    coord = [catalog.longitude(iCatEvent),catalog.latitude(iCatEvent)];
    name = catalog.name(iCatEvent);
    time = catalog.time(iCatEvent);
    timescale = years(catalog.relaxation_timescale_yr(iCatEvent));
end
end

%% RESOLVEEARTHQUAKES - Resolves event names and mixed epicentre inputs.
%
% Syntax
%   [coords, names, times] = resolveearthquakes(events)
%
% Input arguments
%   events - Event names, aliases, [longitude, latitude] pairs in degrees,
%       or a cell vector mixing names and pairs. Text matching ignores case,
%       spaces and punctuation.
%
% Output arguments
%   coords - Epicentre coordinates.
%   names - Normalised event names or encoded coordinates.
%   times - Event dates, or NaT for unnamed coordinates.
%
% Created by
%   2026/12/16, En-Chi Lee (williameclee@gmail.com)

function [coords, names, times] = resolveearthquakes(events)

arguments (Output)
    coords (:, 2) double
    names (:, 1) string
    times (:, 1) datetime
end

if isnumeric(events)
    assert(ismatrix(events) && size(events, 2) == 2, ...
        'ULMO:resolveearthquakes:InvalidInput', 'Epicentres must have two columns.');
    events = num2cell(events, 2);
elseif ischar(events)
    events = {events};
elseif isstring(events)
    events = num2cell(events);
end

assert(iscell(events) && isvector(events) && ~isempty(events), ...
    'ULMO:resolveearthquakes:InvalidInput', 'Supply a nonempty event vector.');

[catalog, aliases] = loadEqCatelogue();

coords = zeros(numel(events), 2);
names = strings(numel(events), 1);
times = NaT(numel(events), 1);

for iEvent = 1:numel(events)
    [coords(iEvent,:), names(iEvent), times(iEvent)] = resolveoneearthquake(...
        events(iEvent), catalog, aliases);
end

end

%% Subfunctions
function names = normalisename(names)
names = regexprep(replace(lower(names), "ō", "o"), '[^a-z0-9]', '');
end

function [catalog, aliases] = loadEqCatelogue()
folder = fileparts(fileparts(mfilename('fullpath')));
catalog = readtable(fullfile(folder, "earthquake_catalogue.csv"), ...
    TextType = "string", DatetimeType = "text");
catalog.time = datetime(catalog.time, InputFormat = "yyyy-MM-dd");
aliases = cell(height(catalog), 1);

for iEvent = 1:height(catalog)
    eventAliases = normalisename(...
        [catalog.name(iEvent); split(catalog.aliases(iEvent), "/")]);
    aliases{iEvent} = eventAliases(strlength(eventAliases) > 0);
end
end

function [coord, name, time] = resolveoneearthquake(event, catalog, aliases)
if ischar(event)
    assert(isrow(event), ...
        'ULMO:resolveearthquakes:InvalidInput', 'Each name must be scalar text.');
    event = string(event);
end

if isstring(event)
    assert(isscalar(event) && ~ismissing(event), ...
        'ULMO:resolveearthquakes:InvalidInput', 'Each name must be a nonmissing string scalar.');
    iCatEvent = find(cellfun(@(list) any(list == normalisename(event)), aliases), 1);
    assert(~isempty(iCatEvent), ...
        'ULMO:resolveearthquakes:UnknownName', ...
        'Unknown earthquake "%s". Supply a catalogue name, alias or [longitude, latitude].', ...
        event);
else
    assert(isnumeric(event) && isreal(event) && isequal(size(event), [1, 2]) && ...
        all(isfinite(event)) && abs(event(2)) <= 90, ...
        'ULMO:resolveearthquakes:InvalidInput', ...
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
else
    coord = [catalog.longitude(iCatEvent),catalog.latitude(iCatEvent)];
    name = catalog.name(iCatEvent);
    time = catalog.time(iCatEvent);
end
end
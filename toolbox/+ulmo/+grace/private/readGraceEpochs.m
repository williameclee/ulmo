%% READGRACEEPOCHS - Reads epoch bounds and optional radii from GRACE files.
% Reads through the first GRCOF2 record of each file and preserves input order.
%
% Syntax
%   timeBound = readGraceEpochs(dataPaths)
%   [timeBound, eqRad] = readGraceEpochs(dataPaths)
%
% Input arguments
%   dataPaths - Paths to RL05 or RL06 GSM or GSU text files.
%       Size: (nFiles, 1).
%
% Output arguments
%   timeBound - Start and end times of each epoch.
%       Size: (nFiles, 2).
%   eqRad - Mean equatorial radius from each file header.
%       Size: (nFiles, 1).
%       Unit: m.
%
% See also
%   ulmo.grace.graceepochs, readGraceStokes
%
% Created by
%   2026/12/25, En-Chi Lee (williameclee@gmail.com)

function [timeBound, eqRad] = readGraceEpochs(dataPaths)

arguments (Input)
    dataPaths (:, 1) string
end

arguments (Output)
    timeBound (:, 2) datetime {ulmo.time.mustBeTimeBounds}
    eqRad (:, 1) double
end

nFiles = numel(dataPaths);
dateText = strings(nFiles, 2);
if nargout == 2
    eqRad = zeros(nFiles, 1);
end

for iFile = 1:nFiles
    if nargout == 2
        [dateText(iFile, :), eqRad(iFile)] = readFirstRecord(dataPaths(iFile));
    else
        dateText(iFile, :) = readFirstRecord(dataPaths(iFile));
    end
end

% Convert both timestamp columns in one call, including sub-day bounds.
timeBound = datetime(dateText, "InputFormat", "yyyyMMdd.HHmm", "Format", "yyyy/MM/dd HH:mm");
end

%% Subfunctions
function [dateText, eqRad] = readFirstRecord(dataPath)
[fid, message] = fopen(dataPath, 'r');
assert(fid ~= -1, 'ULMO:readGraceEpochs:FileOpen', 'Cannot open %s. %s', dataPath, message);
cleanup = onCleanup(@() fclose(fid));

% Find the first GRCOF2 record in the file
headerLines = {};
line = fgetl(fid);
while ischar(line)
    if startsWith(line, 'GRCOF2') && (numel(line) == 6 || isspace(line(7)))
        break
    end

    if nargout == 2
        headerLines{end + 1} = line; %#ok<AGROW>
    end
    line = fgetl(fid);
end

% Extract the text pieces corresponding to the epoch start and end
assert(ischar(line), 'ULMO:readGraceEpochs:InvalidFormat', ...
    'No GRCOF2 record found in %s.', dataPath);
fields = regexp(line, '\S+', 'match');
assert(numel(fields) >= 9, 'ULMO:readGraceEpochs:InvalidFormat', ...
    'Missing epoch bounds in the first GRCOF2 record in %s.', dataPath);
dateText = string(fields(8:9));

% Also parse the header to get the Earth radius
if nargout == 2
    header = strjoin(headerLines, newline);
    eqRad = parseGraceHeader(header, "mean_equator_radius");
end
end

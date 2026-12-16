%% LOCATERAWGLDASFILES - Locates monthly GLDAS files and computes their calendar intervals.
% Searches only the product folder under GLDASDATA or, if unset,
% IFILES/GLDAS/GLDAS2.1. Missing months leave gaps in the returned dates.
%
% Syntax
%   [filePaths, timeBounds, times] = locateRawGldasFiles(product)
%
% Input arguments
%   product (optional) - GLDAS product identifier.
%       Default product: "NOAH21" (monthly 1-degree Noah 2.1).
%
% Output arguments
%   filePaths - File paths in chronological order.
%       Size: (nMonths, 1).
%   timeBounds - Calendar month starts and exclusive ends in UTC.
%       Size: (nMonths, 2).
%   times - Midpoints of the calendar intervals in UTC.
%       Size: (nMonths, 1).
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function [filePaths, timeBounds, times] = locateRawGldasFiles(product)

arguments (Input)
    product (1, 1) ulmo.hydrology.GLDASProduct = "NOAH21"
end

arguments (Output)
    filePaths (:, 1) string
    timeBounds (:, 2) datetime
    times (:, 1) datetime
end

dataFolder = getenv('GLDASDATA');
if isempty(dataFolder)
    rootFolder = getenv('IFILES');
    assert(~isempty(rootFolder), 'ULMO:locateRawGldasFiles:MissingRoot', ...
        'Set GLDASDATA or IFILES to locate the GLDAS files.');
    dataFolder = fullfile(rootFolder, 'GLDAS', 'GLDAS2.1');
end

switch product
    case ulmo.hydrology.GLDASProduct.NOAH21
        files = dir(fullfile(dataFolder, char(product), 'GLDAS_NOAH10_M.A*.021.nc4'));
        fnamePattern = '^GLDAS_NOAH10_M\.A([0-9]{4}(?:0[1-9]|1[0-2]))\.021\.nc4$';
end

files = files(~[files.isdir]);
assert(~isempty(files), 'ULMO:locateRawGldasFiles:MissingData', ...
    'No monthly %s files found under %s.', char(product), dataFolder);

stamps = strings(numel(files), 1);
for iFile = 1:numel(files)
    token = regexp(files(iFile).name, fnamePattern, 'tokens', 'once');
    assert(~isempty(token), 'ULMO:locateRawGldasFiles:InvalidFilename', ...
        'Invalid monthly %s filename %s.', char(product), files(iFile).name);
    stamps(iFile) = token{1};
end

% The file time can label the month start instead of the midpoint.
[timeBoundStarts, order] = sort(datetime(stamps, 'InputFormat', 'yyyyMM'));
timeBoundEnds = timeBoundStarts + calmonths(1);
assert(all(timeBoundStarts(2:end) > timeBoundStarts(1:end-1)), ...
    'ULMO:locateRawGldasFiles:DuplicateMonth', 'Multiple GLDAS files cover the same month.');

files = files(order);
filePaths = fullfile(string({files.folder}).', string({files.name}).');
timeBounds = [timeBoundStarts, timeBoundEnds];
times = timeBoundStarts + (timeBoundEnds - timeBoundStarts) / 2;
end

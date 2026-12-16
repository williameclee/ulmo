%% GLDASMONTHS - Locates monthly GLDAS files and computes their calendar intervals.
% Searches GLDASDATA recursively. If unset, searches GLDAS/GLDAS2.1
% under IFILES. The native record must have one file per calendar month
% from the first available month through the last.
%
% Syntax
%   [paths, intervals, dates] = gldasmonths(product)
%
% Input arguments
%   product (optional) - GLDAS product identifier.
%       Default product: "NOAH21" (monthly 1-degree Noah 2.1).
%
% Output arguments
%   paths - File paths in chronological order.
%       Size: (nMonths, 1).
%   intervals - Calendar month starts and exclusive ends in UTC.
%       Size: (nMonths, 2).
%   dates - Midpoints of the calendar intervals in UTC.
%       Size: (nMonths, 1).
%
% See also
%   GLDASProduct

function [paths, intervals, dates] = gldasmonths(product)

    arguments (Input)
        product (1, 1) GLDASProduct = "NOAH21"
    end

    root = getenv('GLDASDATA');
    if isempty(root)
        base = getenv('IFILES');
        assert(~isempty(base), 'ULMO:gldasmonths:MissingRoot', ...
            'Set GLDASDATA or IFILES to locate the GLDAS files.');
        root = fullfile(base, 'GLDAS', 'GLDAS2.1');
    end

    switch product
        case GLDASProduct.NOAH21
            files = dir(fullfile(root, '**', 'GLDAS_NOAH10_M.A*.021.nc4'));
            pattern = '^GLDAS_NOAH10_M\.A([0-9]{4}(?:0[1-9]|1[0-2]))\.021\.nc4$';
    end

    files = files(~[files.isdir]);
    assert(~isempty(files), 'ULMO:gldasmonths:MissingData', ...
        'No monthly %s files found under %s.', char(product), root);

    stamps = strings(numel(files), 1);
    for iFile = 1:numel(files)
        token = regexp(files(iFile).name, pattern, 'tokens', 'once');
        assert(~isempty(token), 'ULMO:gldasmonths:InvalidFilename', ...
            'Invalid monthly %s filename %s.', char(product), files(iFile).name);
        stamps(iFile) = token{1};
    end

    % The file time can label the month start instead of the midpoint.
    [starts, order] = sort(datetime(stamps, 'InputFormat', 'yyyyMM'));
    ends = starts + calmonths(1);
    assert(all(starts(2:end) > starts(1:end-1)), ...
        'ULMO:gldasmonths:DuplicateMonth', 'Multiple GLDAS files cover the same month.');
    assert(all(starts(2:end) == ends(1:end-1)), ...
        'ULMO:gldasmonths:MissingMonth', 'The monthly GLDAS record contains a gap.');

    files = files(order);
    paths = fullfile(string({files.folder}).', string({files.name}).');
    intervals = [starts, ends];
    dates = starts + (ends - starts) / 2;
end

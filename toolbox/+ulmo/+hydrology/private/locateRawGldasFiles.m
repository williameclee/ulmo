%% LOCATERAWGLDASFILES - Locates monthly GLDAS files.
% Searches only the product folder under GLDASDATA or, if unset,
% IFILES/GLDAS/GLDAS2.1. The reader determines the order from the time bounds.
%
% Syntax
%   filePaths = locateRawGldasFiles(product)
%
% Input arguments
%   product (optional) - GLDAS product identifier.
%       Default product: "NOAH21" (monthly 1-degree Noah 2.1).
%
% Output arguments
%   filePaths - Paths to the matching NetCDF files.
%       Size: (nMonths, 1).
%
% See also
%   readGldas
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function filePaths = locateRawGldasFiles(product)

arguments (Input)
    product (1, 1) ulmo.hydrology.GLDASProduct = "NOAH21"
end

arguments (Output)
    filePaths (:, 1) string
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

for iFile = 1:numel(files)
    assert(~isempty(regexp(files(iFile).name, fnamePattern, 'once')), ...
        'ULMO:locateRawGldasFiles:InvalidFilename', ...
        'Invalid monthly %s filename %s.', char(product), files(iFile).name);
end

filePaths = fullfile(string({files.folder}).', string({files.name}).');
end

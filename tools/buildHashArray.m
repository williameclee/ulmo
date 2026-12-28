%% BUILDHASHARRAY - Compiles the MEX function for ulmo.util.hashArray.
%
% Syntax
%   buildHashArray
%
% Output files
%   toolbox/+ulmo/+util/hashArray.<mexext> - MEX binary for the current platform.
%
% Notes
%   Requires a supported C compiler. Run mex -setup C if needed.
%   The source includes the unmodified xxhash.h from xxHash v0.8.4.
%   The BSD 2-Clause licence is in xxhash-LICENSE.txt.
%
% References
%   - https://github.com/Cyan4973/xxHash/tree/v0.8.4
%
% See also
%   ulmo.util.hashArray
%
% Created by
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function buildHashArray()
toolFolder = fileparts(mfilename('fullpath'));
source = fullfile(toolFolder, 'hashArray.c');
toolboxFolder = fullfile(fileparts(toolFolder), 'toolbox');
dest = fullfile(toolboxFolder, '+ulmo', '+util');
assert(isfile(source), 'ULMO:buildHashArray:MissingSource', ...
    'Cannot find the MEX source file %s.', source);

% Release the loaded binary before rebuilding it
clear(fullfile(dest, ['hashArray.' mexext]))
mex('-R2018a', '-outdir', dest, source)
rehash

% MATLAB can keep resolving the help file after the first build
% Refresh the toolbox folder only in that case and preserve the search order
resolved = which('ulmo.util.hashArray');
if endsWith(resolved, [filesep 'hashArray.m'], 'IgnoreCase', ispc || ismac) && ...
        isfile(fullfile(fileparts(resolved), ['hashArray.' mexext]))
    resolvedToolbox = fileparts(fileparts(fileparts(resolved)));
    originalPath = path;
    pathEntries = strsplit(originalPath, pathsep);
    if ispc || ismac
        isToolboxEntry = strcmpi(pathEntries, resolvedToolbox);
    else
        isToolboxEntry = strcmp(pathEntries, resolvedToolbox);
    end
    if any(isToolboxEntry)
        restorePath = onCleanup(@() path(originalPath));
        rmpath(pathEntries{isToolboxEntry})
        delete(restorePath)
    end
end
end

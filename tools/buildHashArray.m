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
%   2026/12/27, En-Chi Lee (williameclee@gmail.com)

function buildHashArray()
toolFolder = fileparts(mfilename('fullpath'));
source = fullfile(toolFolder, 'hashArray.c');
toolboxFolder = fullfile(fileparts(toolFolder), 'toolbox');
dest = fullfile(toolboxFolder, '+ulmo', '+util');
assert(isfile(source), 'ULMO:buildHashArray:MissingSource', ...
    'Cannot find the MEX source file %s.', source);

% Release the loaded binary before rebuilding it.
clear('ulmo.util.hashArray')
mex('-R2018a', '-outdir', dest, source)
rehash

% MATLAB can keep resolving the help file after the first build. Refresh
% the toolbox folder only in that case and preserve the search order.
if strcmp(which('ulmo.util.hashArray'), fullfile(dest, 'hashArray.m'))
    originalPath = path;
    rmpath(toolboxFolder)
    path(originalPath)
end
end

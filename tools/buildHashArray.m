%% BUILDHASHARRAY - Compiles the MEX function for ulmo.hashArray.
%
% Syntax
%   buildHashArray
%
% Output files
%   toolbox/+ulmo/hashArray.<mexext> - MEX binary for the current platform.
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
%   ulmo.hashArray
%
% Created by
%   2026/12/27, En-Chi Lee (williameclee@gmail.com)

function buildHashArray()
toolFolder = fileparts(mfilename('fullpath'));
source = fullfile(toolFolder, 'hashArray.c');
dest = fullfile(fileparts(toolFolder), 'toolbox', '+ulmo');
assert(isfile(source), 'ULMO:buildHashArray:MissingSource', ...
    'Cannot find the MEX source file %s.', source);

% Release the loaded binary before rebuilding it.
clear('ulmo.hashArray')
mex('-R2018a', '-outdir', dest, source)
rehash
end

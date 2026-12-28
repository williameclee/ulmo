%% HASHARRAY - Computes an identifier for a real, dense array.
%
% Syntax
%   digest = ulmo.util.hashArray(A)
%
% Input arguments
%   A - Array to hash.
%       Supports single, double and signed or unsigned integers of
%       width 8, 16, 32 or 64 bits.
%
% Output arguments
%   digest - Scalar string of 32 lowercase hexadecimal characters.
%
% Notes
%   Run BUILDHASHARRAY to compile the MEX function for your platform.
%   This requires a supported C compiler and a 64-bit little-endian system.
%   Use this non-cryptographic identifier to compare trusted data.
%
% See also
%   BUILDHASHARRAY
%
% Created by
%   2026/12/27, En-Chi Lee (williameclee@gmail.com)

function digest = hashArray(~) %#ok<STOUT>
% Only the MEX file returns a digest. This file always raises an error
error('ULMO:hashArray:MissingMex', ...
    ['Missing hashArray.%s. From the ULMO root, run addpath(''tools'') ' ...
    'and then buildHashArray. To select a C compiler, run mex -setup C.'], mexext);
end

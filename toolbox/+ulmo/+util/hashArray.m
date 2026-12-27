%% HASHARRAY - Computes an identifier for a real, dense array.
%
% Syntax
%   digest = ulmo.util.hashArray(A)
%
% Input arguments
%   A - In-memory array of any shape, including empty arrays.
%       Supports single, double and signed or unsigned integers of
%       width 8, 16, 32 or 64 bits.
%
% Output arguments
%   digest - Scalar string of 32 lowercase hexadecimal characters.
%
% Notes
%   Run BUILDHASHARRAY to compile the MEX function for your platform.
%   This requires a supported C compiler and a 64-bit little-endian system.
%
%   The first XXH3-128 hash covers the exact element bits in MATLAB column
%   order, including the sign of zero and NaN payloads. The second covers
%   the ASCII class name followed by a zero byte, ndims(A) and size(A) as
%   little-endian uint64 values, then the 16 canonical bytes of the first
%   hash. Both calls use the default seed.
%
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

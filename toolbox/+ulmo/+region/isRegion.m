%% ulmo.region.isRegion - Checks whether MATLAB finds a file for a named geographical region.
%
% Syntax
%   tf = ulmo.region.isRegion(name)
%
% Input arguments
%   name - Name of the region boundary function.
%       Accepts a short name or a namespace-qualified name.
%       Type: string.
%       Size: (1, 1).
%
% Output arguments
%   tf - True if the resolved file has MATLAB file type 2, false otherwise.
%       Type: logical.
%       Size: (1, 1).
%
% Notes
%   The lookup uses ulmo.region.regionFuncName to resolve the name, then
%   applies exist(file, 'file') == 2 to the path returned by which.
%
% See also
%   ulmo.region.regionFuncName, GeoDomain
%
% Created by
%   2026/12/10, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/10, En-Chi Lee (williameclee@gmail.com)

function tf = isRegion(name)
    arguments (Input)
        name (1, 1) string
    end
    arguments (Output)
        tf (1, 1) logical
    end

    file = which(ulmo.region.regionFuncName(name));
    tf = exist(file, 'file') == 2;
end

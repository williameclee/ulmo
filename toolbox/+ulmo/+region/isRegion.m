%% ulmo.region.isRegion - Checks whether MATLAB finds a file for a named geographical region.
%
% Syntax
%   tf = ulmo.region.isRegion(name)
%
% Input arguments
%   name - Name of the region boundary function.
%       Accepts a short name or a namespace-qualified name.
%
% Output arguments
%   tf - Whether the resolved file has MATLAB file type 2.
%
% See also
%   ulmo.region.regionFuncName, GeoDomain
%
% Created by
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

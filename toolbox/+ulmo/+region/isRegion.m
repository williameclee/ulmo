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
%   tf - Whether the name resolves to a function file.
%
% See also
%   ulmo.region.regionFuncName, ulmo.GeoRegion
%
% Created by
%   2026/12/10, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/20, En-Chi Lee (williameclee@gmail.com)

function tf = isRegion(name)
    arguments (Input)
        name (1, 1) string
    end
    arguments (Output)
        tf (1, 1) logical
    end

    if startsWith(name, "ulmo.region.geometry.")
        tf = false;
        return
    end

    if startsWith(name, "ulmo.region.") && count(name, ".") == 2
        % A qualified helper name cannot refer to a user-supplied boundary.
        resolved = ulmo.region.regionFuncName(extractAfter(name, "ulmo.region."));
        if resolved ~= name
            tf = false;
            return
        end
    else
        resolved = ulmo.region.regionFuncName(name);
    end
    tf = exist(which(resolved), 'file') == 2 && exist(resolved, 'class') ~= 8;
end

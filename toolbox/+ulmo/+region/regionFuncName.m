%% ulmo.region.regionFuncName - Resolves the boundary function name for a geographical region.
%
% Syntax
%   resolved = ulmo.region.regionFuncName(name)
%
% Input arguments
%   name - Name of the region boundary function.
%       Accepts a short name or a namespace-qualified name.
%
% Output arguments
%   resolved - Function name to use when requesting the region boundary.
%
% Notes
%   For a short name, the lookup returns "ulmo.region." + name when MATLAB
%   finds that member. Otherwise it returns the input name so MATLAB can
%   find upstream and user-supplied functions on the search path.
%
% See also
%   ulmo.region.isRegion, ulmo.GeoRegion
%
% Created by
%   2026/12/10, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/11, En-Chi Lee (williameclee@gmail.com)

function resolved = regionFuncName(name)
    arguments (Input)
        name (1, 1) string
    end
    arguments (Output)
        resolved (1, 1) string
    end

    resolved = name;
    if isvarname(name) && ~any(strcmpi(name, ...
            ["regionFuncName", "isRegion", "GeoRegion", "mustBeRegionSpec", "resolveRegionSpec", ...
            "regionmask", "regionname", "region2geopoly", "regionspecs"]))
        % Leave short helper and class names available to user-supplied boundaries.
        qualified = "ulmo.region." + name;
        if ~isempty(which(qualified))
            resolved = qualified;
        end
    end
end

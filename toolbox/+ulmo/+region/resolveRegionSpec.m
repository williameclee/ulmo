%% ulmo.region.resolveRegionSpec - Constructs a named region for GRACE analysis.
%
% Input arguments
%   regionSpec - Boundary-function name, cell of constructor arguments,
%       ulmo.GeoRegion object, polar-cap radius or longitude-latitude outline.
%       The two-element cell {name, buffer} sets the boundary buffer in degrees.
%   varargin - Additional constructor arguments for a name or constructor cell.
%
% Output arguments
%   region - Constructed region, or the original object or numeric input.
%
% See also
%   ulmo.GeoRegion, ulmo.region.mustBeRegionSpec
%
% Created by
%   2026/12/11, En-Chi Lee (williameclee@gmail.com)

function region = resolveRegionSpec(regionSpec, varargin)
    if iscell(regionSpec)
        if numel(regionSpec) == 2
            region = ulmo.GeoRegion(regionSpec{1}, "Buffer", regionSpec{2}, varargin{:});
        else
            region = ulmo.GeoRegion(regionSpec{:}, varargin{:});
        end
    elseif ischar(regionSpec) || isstring(regionSpec)
        region = ulmo.GeoRegion(regionSpec, varargin{:});
    else
        region = regionSpec;
    end
end

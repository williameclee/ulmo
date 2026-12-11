%% ulmo.region.resolveRegionSpec - Resolves a region specification.
%
% Input arguments
%   regionSpec - Boundary-function name, cell of constructor arguments,
%       ulmo.GeoRegion object, polar-cap radius or longitude-latitude outline.
%       The two-element cell {name, buffer} sets the boundary buffer in degrees.
%   constructorArgs - Additional arguments forwarded to the constructor
%       after any arguments supplied in regionSpec.
%   DefaultUpscale (name-value) - Boundary upscaling for a named region
%       when the constructor arguments omit Upscale. Defaults to the
%       ulmo.GeoRegion constructor's own setting.
%
% Output arguments
%   region - Constructed region, or the original object or numeric input.
%
% See also
%   ulmo.GeoRegion, ulmo.region.mustBeRegionSpec
%
% Created by
%   2026/12/11, En-Chi Lee (williameclee@gmail.com)

function region = resolveRegionSpec(regionSpec, constructorArgs, options)
    arguments (Input)
        regionSpec
    end
    arguments (Repeating)
        constructorArgs
    end
    arguments (Input)
        options.DefaultUpscale = []
    end

    if iscell(regionSpec)
        name = regionSpec{1};
        if numel(regionSpec) == 2
            constructorArgs = [{'Buffer', regionSpec{2}}, constructorArgs];
        else
            constructorArgs = [reshape(regionSpec(2:end), 1, []), constructorArgs];
        end
    elseif ischar(regionSpec) || isstring(regionSpec)
        name = regionSpec;
    else
        region = regionSpec;
        return
    end

    % The first positional constructor argument is Upscale. A later named
    % Upscale overrides the default by the constructor's usual precedence.
    if ~isempty(options.DefaultUpscale) && (isempty(constructorArgs) || ...
            ischar(constructorArgs{1}) || isStringScalar(constructorArgs{1}))
        constructorArgs = [{options.DefaultUpscale}, constructorArgs];
    end
    region = ulmo.GeoRegion(name, constructorArgs{:});
end

%% ulmo.region.mustBeRegionSpec - Validates a geographical region specification.
%
% Input arguments
%   regionSpec - Boundary-function name or ulmo.GeoRegion object.
%   AcceptLonLat (name-value) - Whether to accept an N-by-2 numeric
%       outline with columns [longitude, latitude] in degrees.
%   AcceptPolyshape (name-value) - Whether to accept a polyshape object.
%   AcceptCapRadius (name-value) - Whether to accept a scalar numeric
%       polar-cap radius in degrees.
%   AcceptConstructorCell (name-value) - Whether to accept a cell array
%       starting with a boundary-function name. The constructor processes
%       the remaining arguments.
%   AcceptBoundaryCell (name-value) - Whether to accept a boundary-function
%       name followed by zero, one or two numeric positional arguments in a cell.
%   All options default to false.
%
% See also
%   ulmo.region.isRegion, ulmo.region.resolveRegionSpec
%
% Created by
%   2026/12/11, En-Chi Lee (williameclee@gmail.com)

function mustBeRegionSpec(regionSpec, options)
    arguments (Input)
        regionSpec
        options.AcceptLonLat (1, 1) logical = false
        options.AcceptPolyshape (1, 1) logical = false
        options.AcceptCapRadius (1, 1) logical = false
        options.AcceptConstructorCell (1, 1) logical = false
        options.AcceptBoundaryCell (1, 1) logical = false
    end

    if isa(regionSpec, 'ulmo.region.GeoRegion') || ...
            (options.AcceptPolyshape && isa(regionSpec, 'polyshape'))
        return
    end

    if isnumeric(regionSpec) && ...
            ((options.AcceptLonLat && ismatrix(regionSpec) && size(regionSpec, 2) == 2) || ...
            (options.AcceptCapRadius && isscalar(regionSpec)))
        return
    end

    if iscell(regionSpec) && ~isempty(regionSpec)
        if options.AcceptConstructorCell || (options.AcceptBoundaryCell && ...
                numel(regionSpec) <= 3 && all(cellfun(@isnumeric, regionSpec(2:end))))
            regionSpec = regionSpec{1};
        end
    end
    if (ischar(regionSpec) && isrow(regionSpec)) || isStringScalar(regionSpec)
        if ~ismissing(string(regionSpec)) && ulmo.region.isRegion(regionSpec)
            return
        end
        error('ULMO:mustBeRegionSpec:UnknownRegion', ...
            'Cannot find a region boundary function named "%s".', string(regionSpec));
    end
    error('ULMO:mustBeRegionSpec:InvalidRegionSpec', ...
        'Specify a region in a form supported by this function.');
end

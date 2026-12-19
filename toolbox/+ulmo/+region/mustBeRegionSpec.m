%% MUSTBEREGIONSPEC - Validates a geographical region specification.
%
% Input arguments
%   region - Boundary-function name or ulmo.GeoRegion object.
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

function mustBeRegionSpec(region, options)

    arguments (Input)
        region
        options.AcceptLonLat (1, 1) logical = false
        options.AcceptPolyshape (1, 1) logical = false
        options.AcceptCapRadius (1, 1) logical = false
        options.AcceptConstructorCell (1, 1) logical = false
        options.AcceptBoundaryCell (1, 1) logical = false
    end

    % GeoRegion object and polyshape don't need additional checks
    if isa(region, 'ulmo.region.GeoRegion')
        return
    elseif options.AcceptPolyshape && isa(region, 'polyshape')
        return
    end

    % If input is numeric, it could be: longitude-latitude coordinate matrix or a scalar cap
    if isnumeric(region) && ...
            ((options.AcceptLonLat && ismatrix(region) && size(region, 2) == 2) || ...
            (options.AcceptCapRadius && isscalar(region)))
        return
    end

    if iscell(region) && ~isempty(region)

        if options.AcceptConstructorCell || (options.AcceptBoundaryCell && ...
                numel(region) <= 3 && all(cellfun(@isnumeric, region(2:end))))
            region = region{1};
        end

    end

    if (ischar(region) && isrow(region)) || isStringScalar(region)

        if ~ismissing(string(region)) && ulmo.region.isRegion(region)
            return
        end

        error('ULMO:mustBeRegionSpec:UnknownRegion', ...
            'Cannot find a region boundary function named "%s".', string(region));
    end

    error('ULMO:mustBeRegionSpec:InvalidRegionSpec', ...
    'Specify a region in a form supported by this function.');
end

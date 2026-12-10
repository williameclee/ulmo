%% ISREGION - Checks whether a region name resolves to a callable function.
% Accepts a short or qualified function name. The operation that calls the
% function checks its boundary arguments and coordinates.
function tf = isRegion(name)
    arguments (Input)
        name {mustBeTextScalar}
    end
    arguments (Output)
        tf (1, 1) logical
    end

    [~, tf] = ulmo.region.regionFuncName(name);
end

%% REGIONFUNCNAME - Resolves the boundary function for a named geographical region.
% A short name selects a matching ulmo.region function first, then follows
% the MATLAB search path. Qualified names and function handles pass through.
function resolved = regionFuncName(name)
    arguments (Input)
        name {mustBeFunctionNameOrHandle}
    end
    arguments (Output)
        resolved {mustBeFunctionNameOrHandle}
    end

    resolved = name;
    if ~isa(name, 'function_handle') && isvarname(name) && ...
            ~any(strcmpi(name, ["regionFuncName", "isRegion"]))
        % The two lookup helpers are not boundary functions.
        qualified = "ulmo.region." + name;
        if ~isempty(which(qualified))
            resolved = qualified;
        end
    end
end

function mustBeFunctionNameOrHandle(value)
    if ~isa(value, 'function_handle')
        mustBeTextScalar(value);
    end
end

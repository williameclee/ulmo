%% REGIONFUNCNAME - Resolves the boundary function for a named geographical region.
% A short name selects a matching ulmo.region function first, then follows
% the MATLAB search path. Qualified names pass through.
function resolved = regionFuncName(name)
    arguments (Input)
        name (1, 1) string
    end
    arguments (Output)
        resolved (1, 1) string
    end

    resolved = name;
    if isvarname(name) && ~any(strcmpi(name, ["regionFuncName", "isRegion"]))
        % The two lookup helpers are not boundary functions.
        qualified = "ulmo.region." + name;
        if ~isempty(which(qualified))
            resolved = qualified;
        end
    end
end

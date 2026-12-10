%% REGIONFUNCNAME - Resolves the boundary function for a named geographical region.
% A short name selects a callable ulmo.region member first, then follows
% the MATLAB search path. Qualified names and function handles pass through.
% The optional second output reports whether the function can be called.
function [resolved, callable] = regionFuncName(name)
    arguments (Input)
        name {mustBeFunctionNameOrHandle}
    end
    arguments (Output)
        resolved {mustBeFunctionNameOrHandle}
        callable (1, 1) logical
    end

    resolved = name;
    if ~isa(name, 'function_handle') && isvarname(name) && ...
            ~any(strcmpi(name, ["regionFuncName", "isRegion"]))
        % The two lookup helpers are not boundary functions.
        qualified = "ulmo.region." + name;
        if canCallFunction(qualified)
            resolved = qualified;
            callable = true;
            return
        end
    end

    if nargout > 1
        callable = canCallFunction(resolved);
    end
end

function mustBeFunctionNameOrHandle(value)
    if ~isa(value, 'function_handle')
        mustBeTextScalar(value);
    end
end

function callable = canCallFunction(name)
    callable = false;
    if ~isa(name, 'function_handle')
        parts = strsplit(char(name), '.', 'CollapseDelimiters', false);
        if ~all(cellfun(@isvarname, parts)) || isempty(which(name))
            return
        end
        name = str2func(char(name));
    end

    % Inspect the signature without running the function or a same-named script.
    try
        nargin(name);
        callable = true;
    catch exception
        % Some built-ins and MEX functions do not publish a signature.
        callable = strcmp(exception.identifier, 'MATLAB:narginout:doesNotApply');
    end
end

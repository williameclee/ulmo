%% REGIONFUNCTIONNAME - Resolves a boundary function for a named geographical region.
% For a short name, prefer the function in ulmo.region when available.
% Otherwise use the MATLAB search path, including upstream and user-supplied
% functions. Explicitly qualified names and function handles pass through.
% Keep the original region name when constructing identifiers or cache paths.
function name = regionFunctionName(name)
    if (ischar(name) || isStringScalar(name)) && isvarname(name)
        % These package members perform lookup and cannot supply a boundary.
        if any(strcmpi(name, ["regionFunctionName", "regionFunctionFileType"]))
            return
        end

        qualifiedName = "ulmo.region." + name;
        if ~isempty(which(qualifiedName))
            name = qualifiedName;
        end
    end
end

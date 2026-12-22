%% HASVARIABLES - Checks whether a netCDF file contains all requested variables.
%
% Syntax
%   complete = ulmo.nc.hasVariables(path, names)
%
% Input arguments
%   path - Path to a netCDF file.
%   names - Names of the required variables in the root group.
%
% Output arguments
%   complete - False if the file or any required variable is missing.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function complete = hasVariables(path, names)

arguments (Input)
    path (1, 1) string
    names (1, :) string {mustBeNonempty, mustBeNonmissing, mustBeNonzeroLengthText}
end

complete = isfile(path);
if complete
    info = ncinfo(path);
    % A file with only global attributes has an empty numeric Variables field.
    complete = ~isempty(info.Variables) && all(ismember(names, string({info.Variables.Name})));
end
end

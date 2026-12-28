%% HASVARIABLES - Checks whether a netCDF file contains all requested variables.
%
% Syntax
%   complete = ulmo.nc.hasVariables(path, names)
%   complete = ulmo.nc.hasVariables(fileId, names)
%
% Input arguments
%   path - Path to a netCDF file.
%   fileId - Identifier of an open netCDF file from netcdf.open.
%       The caller retains responsibility for closing the file.
%   names - Names of the required variables in the root group.
%
% Output arguments
%   complete - False if the file or any required variable is missing.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function complete = hasVariables(source, names)
arguments (Input)
    source
    names (1, :) string {mustBeNonempty, mustBeNonmissing, mustBeNonzeroLengthText}
end

if isnumeric(source)
    validateattributes(source, {'numeric'}, {'scalar', 'real', 'finite', 'integer'});
    fileId = source;
else
    mustBeTextScalar(source);
    if ~isfile(source)
        complete = false; return
    end

    fileId = netcdf.open(source, 'NOWRITE');
    closeFile = onCleanup(@() netcdf.close(fileId));
end

varIds = netcdf.inqVarIDs(fileId);
available = strings(size(varIds));
for iVar = 1:numel(varIds)
    available(iVar) = netcdf.inqVar(fileId, varIds(iVar));
end
complete = all(ismember(names, available));
end

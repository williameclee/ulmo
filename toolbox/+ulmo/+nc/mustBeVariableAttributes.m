%% MUSTBEVARIABLEATTRIBUTES - Validates netCDF attribute pairs before variable creation.
%
% Syntax
%   ulmo.nc.mustBeVariableAttributes(attributes)
%
% Input arguments
%   attributes - Alternating names and numeric or text values.
%
% Created by
%   2026/12/22, En-Chi Lee (williameclee@gmail.com)

function mustBeVariableAttributes(attributes)

arguments (Input)
    attributes (1, :) cell
end

errorId = 'ULMO:mustBeVariableAttributes:InvalidAttributes';
if mod(numel(attributes), 2) ~= 0
    error(errorId, 'Supply attribute names and values in pairs.');
end

for iAttr = 1:2:numel(attributes)
    name = attributes{iAttr};
    mustBeTextScalar(name);
    mustBeNonmissing(name);
    mustBeNonzeroLengthText(name);

    if strcmp(name, '_FillValue')
        error(errorId, 'Use the FillValue option to set _FillValue.');
    end
    value = attributes{iAttr + 1};
    if ~isvector(value) || ~(ischar(value) || isstring(value) || (isnumeric(value) && isreal(value)))
        error(errorId, 'Supply a numeric or text vector for each attribute.');
    end
end
end

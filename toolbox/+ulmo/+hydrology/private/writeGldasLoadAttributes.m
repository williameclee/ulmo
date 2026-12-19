%% WRITEGLDASLOADATTRIBUTES - Describes the surface load in a GLDAS grid or harmonic cache.
%
% Syntax
%   writeGldasLoadAttributes(path, component, isMean)
%
% Input arguments
%   path - Path to a netCDF file containing gldas_load.
%   component - "soil", "canopy", "snow" or "total" for their sum.
%   isMean - Whether to identify the epochs as time means.
%
% Output file content
%   gldas_load - The source_variables attribute lists the raw Noah variable
%       names separated by spaces. The comment attribute describes their contribution.
%       Unit: kg/m^2.
%
% See also
%   resolveGldasComponent
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function writeGldasLoadAttributes(path, component, isMean)

arguments (Input)
    path (1, 1) string
    component (1, 1) string
    isMean (1, 1) logical
end

[sourceVariables, comment] = resolveGldasComponent(component);
ncwriteatt(path, 'gldas_load', 'long_name', 'water mass per unit area over land from GLDAS');
ncwriteatt(path, 'gldas_load', 'units', 'kg m-2');
ncwriteatt(path, 'gldas_load', 'source_variables', char(join(sourceVariables, " ")));
ncwriteatt(path, 'gldas_load', 'comment', char(comment));
if isMean
    ncwriteatt(path, 'gldas_load', 'cell_methods', 'time: mean');
end
end

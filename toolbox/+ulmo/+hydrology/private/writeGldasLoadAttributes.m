%% WRITEGLDASLOADATTRIBUTES - Records GLDAS source variables and temporal averaging.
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
%       Epoch means also have cell_methods set to "time: mean".
%
% See also
%   resolveGldasComponent
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

function writeGldasLoadAttributes(path, component, isMean)

arguments (Input)
    path (1, 1) string
    component (1, 1) string
    isMean (1, 1) logical
end

[sourceVariables, comment] = resolveGldasComponent(component);
ncwriteatt(path, 'gldas_load', 'source_variables', char(join(sourceVariables, " ")));
ncwriteatt(path, 'gldas_load', 'comment', char(comment));
if isMean
    ncwriteatt(path, 'gldas_load', 'cell_methods', 'time: mean');
end
end

%% RESOLVEGLDASCOMPONENT - Identifies the Noah variables that contribute to a GLDAS surface load.
%
% Syntax
%   [sourceVariables, comment] = resolveGldasComponent(component)
%
% Input arguments
%   component - "soil", "canopy", "snow" or "total" for their sum.
%
% Output arguments
%   sourceVariables - Names of the monthly Noah 2.1 variables in summation order.
%       Size: (1, nVariables).
%   comment - Description of the selected water storage component.
%
% See also
%   readGldas, writeGldasLoadAttributes
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function [sourceVariables, comment] = resolveGldasComponent(component)

arguments (Input)
    component (1, 1) string {mustBeMember(component, ["total", "soil", "canopy", "snow"])}
end

arguments (Output)
    sourceVariables (1, :) string
    comment (1, 1) string
end

soil = ["SoilMoi0_10cm_inst", "SoilMoi10_40cm_inst", "SoilMoi40_100cm_inst", "SoilMoi100_200cm_inst"];
canopy = "CanopInt_inst";
snow = "SWE_inst";
switch component
    case "soil"
        sourceVariables = soil;
        comment = "Sum of soil moisture in the four layers from the surface to 2 m depth.";
    case "canopy"
        sourceVariables = canopy;
        comment = "Water stored in the vegetation canopy.";
    case "snow"
        sourceVariables = snow;
        comment = "Snow water equivalent.";
    case "total"
        sourceVariables = [soil, canopy, snow];
        comment = "Sum of soil moisture in the upper 2 m, canopy water storage and snow water equivalent. " + ...
            "This sum excludes groundwater and surface water storage.";
end
end

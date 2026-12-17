%% RESOLVEGRIDSPATIALCONFIG - Resolves grid spacing and longitude centre.
% Resolve both options before cache lookup. Two empty outputs request the native grid.
%
% Syntax
%   [meshSize, lonOrigin] = resolveGridSpatialConfig(meshSize, lonOrigin)
%
% Input arguments
%   meshSize - Grid spacing in degrees or [spacing, longitudeCentre] when lonOrigin is empty.
%       Use [] for native spacing or 1 degree when only lonOrigin is given.
%   lonOrigin - Longitude at the centre of the grid in degrees east.
%       Use [] for the native grid or 180 degrees when only spacing is given.
%
% Output arguments
%   meshSize - Grid spacing in degrees or [] for the native grid.
%   lonOrigin - Longitude centre in degrees east or [] for the native grid.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function [meshSize, lonOrigin] = resolveGridSpatialConfig(meshSize, lonOrigin)

arguments (Input)
    meshSize double {mustBeReal, mustBeFinite}
    lonOrigin double {mustBeReal, mustBeFinite, mustBeScalarOrEmpty}
end

if isempty(meshSize) && isempty(lonOrigin)
    return
elseif isempty(meshSize)
    meshSize = 1;
elseif numel(meshSize) == 2 && isempty(lonOrigin)
    lonOrigin = meshSize(2);
    meshSize = meshSize(1);
end

assert(isscalar(meshSize) && meshSize > 0, ...
    'ULMO:resolveGridSpatialConfig:InvalidMeshSize', ...
    'Specify a positive spacing or [spacing, longitudeCentre] with an empty LonOrigin.');

if isempty(lonOrigin)
    lonOrigin = 180;
end
end

%% RESOLVEGRIDSPECS - Resolves grid spacing and longitude centre.
% Resolve both options before cache lookup. Two empty outputs request the native grid.
%
% Syntax
%   [gridSize, lonOrigin] = ulmo.grid.resolveGridSpecs(gridSize, lonOrigin)
%
% Input arguments
%   gridSize - Grid spacing in degrees or [spacing, longitudeCentre] when lonOrigin is empty.
%       Leave both inputs empty for native sampling. When only a longitude centre
%       is requested, the caller supplies its grid spacing here.
%   lonOrigin - Longitude at the centre of the grid in degrees east.
%       Use [] for the native grid or 180 degrees when only spacing is given.
%
% Output arguments
%   gridSize - Grid spacing in degrees or [] for the native grid.
%   lonOrigin - Longitude centre in degrees east or [] for the native grid.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/18, En-Chi Lee (williameclee@gmail.com)

function [gridSize, lonOrigin] = resolveGridSpecs(gridSize, lonOrigin)

arguments (Input)
    gridSize double {mustBeReal, mustBeFinite}
    lonOrigin double {mustBeReal, mustBeFinite, mustBeScalarOrEmpty}
end

if isempty(gridSize) && isempty(lonOrigin)
    return
elseif numel(gridSize) == 2 && isempty(lonOrigin)
    lonOrigin = gridSize(2);
    gridSize = gridSize(1);
end

assert(isscalar(gridSize) && gridSize > 0, ...
    'ULMO:resolveGridSpecs:InvalidGridSize', ...
    'Specify a positive spacing or [spacing, longitudeCentre] with an empty LonOrigin.');

if isempty(lonOrigin)
    lonOrigin = 180;
end
end

%% RESOLVEGRIDSPECS - Validates and unpacks grid spacing and longitude centre.
% Omitted values stay empty so each reader can apply its defaults when needed.
%
% Syntax
%   [gridSize, lonOrigin] = ulmo.grid.resolveGridSpecs(gridSize, lonOrigin)
%
% Input arguments
%   gridSize - Positive, finite grid spacing in degrees.
%       Use [] to omit the spacing. NaN and Inf are invalid.
%       When lonOrigin is empty, you can supply [spacing, longitudeCentre].
%   lonOrigin - Finite longitude at the centre of the grid in degrees east.
%       Use [] to omit the centre or to specify it in gridSize.
%
% Output arguments
%   gridSize - Grid spacing in degrees or [] if omitted.
%   lonOrigin - Longitude centre in degrees east or [] if omitted.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/21, En-Chi Lee (williameclee@gmail.com)

function [gridSize, lonOrigin] = resolveGridSpecs(gridSize, lonOrigin)

arguments (Input)
    gridSize double {mustBeReal, mustBeFinite}
    lonOrigin double {mustBeReal, mustBeFinite, mustBeScalarOrEmpty}
end

if numel(gridSize) == 2 && isempty(lonOrigin)
    lonOrigin = gridSize(2);
    mustBeFinite(lonOrigin);
    gridSize = gridSize(1);
end

if isempty(gridSize) || (isscalar(gridSize) && isnan(gridSize))
    return
end

mustBeFinite(gridSize);
assert(isscalar(gridSize) && gridSize > 0, ...
    'ULMO:resolveGridSpecs:InvalidGridSize', ...
    'Specify a positive spacing or [spacing, longitudeCentre] with an empty LonOrigin.');
end

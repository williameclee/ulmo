%% ulmo.region.geometry.bezier - Interpolates each line segment with a cubic spline.
%
% Syntax
%   fineXY = ulmo.region.geometry.bezier(xy, upscale)
%
% Input arguments
%   xy - Longitude-latitude vertices.
%       Rows of NaNs separate the segments.
%   upscale - Factor applied to the vertex count of each segment.
%
% Output arguments
%   fineXY - Interpolated vertices.
%
% Notes
%   Adapted from bezier in slepian_alpha. The spline parameter is
%   cumulative great-circle distance normalised to the interval [0, 1].
%
% See also
%   ulmo.region.geometry.splitxy, ulmo.region.geometry.joinxy
%
% Last modified
%   2026/12/20, En-Chi Lee (williameclee@gmail.com)
%   2015/04/24, Chris Harig (charig-at-princeton.edu)
%   2004/06/04, FJ Simons (fjsimons-at-alum.mit.edu)

function fineXY = bezier(xy, upscale)
arguments (Input)
    xy (:, 2) double
    upscale (1, 1) double
end

segments = ulmo.region.geometry.splitxy(xy);

for iSeg = 1:numel(segments)
    vtxs = removeduplicatevertices(segments{iSeg});
    dists = grcdist(vtxs(1:end - 1, :), vtxs(2:end, :));
    knots = cumsum([0; dists]);
    knots = knots / knots(end);
    samples = linspace(0, 1, size(vtxs, 1) * upscale);
    segments{iSeg} = spline(knots, vtxs.', samples).';
end

fineXY = ulmo.region.geometry.joinxy(segments);
end

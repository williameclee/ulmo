%% ulmo.region.geometry.joinxy - Joins line segments with rows of NaNs.
%
% Syntax
%   xy = ulmo.region.geometry.joinxy(segments)
%
% Input arguments
%   segments - Cell vector of vertex matrices.
%
% Output arguments
%   xy - Line vertices with one row of NaNs between segments.
%
% See also
%   ulmo.region.geometry.splitxy
%
% Last modified
%   2026/12/20, En-Chi Lee (williameclee@gmail.com)

function xy = joinxy(segments)
arguments (Input)
    segments (:, 1) cell
end

for iSeg = 1:numel(segments)
    vtxs = segments{iSeg};
    if size(vtxs, 2) > 2 && size(vtxs, 1) <= 2
        vtxs = vtxs.';
    end
    if iSeg < numel(segments)
        segments{iSeg} = [vtxs; nan(1, size(vtxs, 2))];
    else
        segments{iSeg} = vtxs;
    end
end

xy = vertcat(segments{:});
end

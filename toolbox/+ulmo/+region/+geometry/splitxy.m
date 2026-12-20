%% ulmo.region.geometry.splitxy - Splits a line at rows of NaNs.
%
% Syntax
%   segments = ulmo.region.geometry.splitxy(xy)
%
% Input arguments
%   xy - Line vertices.
%       Size: (n, 2).
%
% Output arguments
%   segments - Column cell array of vertex matrices in line order.
%       Each matrix contains one segment without the separator rows.
%
% See also
%   ulmo.region.geometry.joinxy
%
% Last modified
%   2026/12/20, En-Chi Lee (williameclee@gmail.com)

function segments = splitxy(xy)
arguments (Input)
    xy (:, 2) double
end

[x, y] = polysplit(xy(:, 1), xy(:, 2));
segments = cellfun(@horzcat, x, y, 'UniformOutput', false);
end

%% ulmo.region.geometry.removeduplicatevertices - Removes consecutive duplicate vertices.
%
% Syntax
%   xy = ulmo.region.geometry.removeduplicatevertices(xy)
%   [x, y] = ulmo.region.geometry.removeduplicatevertices(x, y)
%
% Input arguments
%   xy - A polyshape or a vertex matrix.
%   x, y - X and Y coordinates.
%
% Output arguments
%   xy - De-duplicated vertex matrix.
%   x, y - De-duplicated X and Y coordinates.
%
% Last modified
%   2026/12/20, En-Chi Lee (williameclee@gmail.com)

function [xy, y] = removeduplicatevertices(xy, y)
narginchk(1, 2)
if nargin == 2
    if numel(xy) ~= numel(y)
        error('ULMO:removeduplicatevertices:SizeMismatch', ...
            'The coordinate vectors must have the same number of elements.')
    end
    xy = [xy(:), y(:)];
elseif isa(xy, 'polyshape')
    xy = xy.Vertices;
elseif size(xy, 2) ~= 2
    if size(xy, 1) ~= 2
        error('ULMO:removeduplicatevertices:InvalidVertices', ...
            'The vertex matrix must have two columns or two rows.')
    end
    xy = xy.';
end

isDup = [false; all(xy(1:end - 1, :) == xy(2:end, :), 2)];
xy(isDup, :) = [];

if nargout == 0
    figure(999)
    set(gcf, 'Name', sprintf('Vertices (%s)', upper(mfilename)), 'NumberTitle', 'off')
    plot(xy(:, 1), xy(:, 2), 'k.-')
elseif nargin == 2 || nargout == 2
    y = xy(:, 2);
    xy = xy(:, 1);
end
end

%% MUSTBEGRACESHPRODUCT - Checks the structure and field types of a GRACE spherical harmonic product.
%
% Syntax
%   mustBeGraceSHProduct(product)
%
% Input arguments
%   product - GRACE source as {centre, release, source degree}.
%
% Created by
%   2026/12/08, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function mustBeGraceSHProduct(product)
    assert(iscell(product) && isvector(product) && numel(product) == 3, ...
        'ULMO:mustBeGraceSHProduct:InvalidProduct', ...
        'Specify the GRACE spherical harmonic product as {centre, release, source degree}.');
    mustBeTextScalar(product{1});
    mustBeTextScalar(product{2});
    validateattributes(product{3}, {'numeric'}, {'scalar', 'real', 'finite', 'integer', 'positive'});
end

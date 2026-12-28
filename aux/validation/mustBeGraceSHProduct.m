%% MUSTBEGRACESHPRODUCT - Checks the structure and field types of a GRACE spherical harmonic product.
function mustBeGraceSHProduct(product, ~)
    assert(iscell(product) && isvector(product) && numel(product) == 3, ...
        'ULMO:mustBeGraceSHProduct:InvalidProduct', ...
        'Specify the GRACE spherical harmonic product as {centre, release, source degree}.');
    mustBeTextScalar(product{1});
    mustBeTextScalar(product{2});
    validateattributes(product{3}, {'numeric'}, {'scalar', 'real', 'finite', 'integer', 'positive'});
end

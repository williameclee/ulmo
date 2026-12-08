%% MUSTBEGRACESHPRODUCT - Validates a GRACE spherical harmonic product.
function mustBeGraceSHProduct(product, family)
    if nargin < 2
        family = "all";
    end
    if ~iscell(product) || ~isvector(product) || numel(product) ~= 3
        error('ULMO:mustBeGraceSHProduct:InvalidProduct', ...
            'Specify the GRACE spherical harmonic product as {centre, release, source degree}.');
    end
    graceProductCentre(product{1}, family);
    mustBeTextScalar(product{2});
    mustBeMember(string(product{2}), ["RL04", "RL05", "RL06"]);
    validateattributes(product{3}, {'numeric'}, {'scalar', 'real', 'finite', 'integer', 'positive'});
end

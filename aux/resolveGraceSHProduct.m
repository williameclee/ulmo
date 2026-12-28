%% RESOLVEGRACESHPRODUCT - Returns the canonical GRACE centre, release and source degree.
% The caller validates the product fields with mustBeGraceSHProduct.
% A centre and release with one source degree override the requested degree.
% Otherwise, the requested degree must match a catalogue entry.
%
% Input files
%   grace_sh_products.csv
%   centre - Canonical centre name.
%   release - Uppercase release label.
%   source_degree - Maximum spherical harmonic degree of the product.
function product = resolveGraceSHProduct(product, family)
    if nargin < 2
        family = "all";
    end

    root = fileparts(fileparts(mfilename('fullpath')));
    path = fullfile(root, 'toolbox', '+ulmo', '+grace', 'grace_sh_products.csv');
    catalogue = readtable(path, TextType="string");
    centres = unique(catalogue.centre, 'stable');
    if family == "GSM"
        centres(endsWith(centres, " mascon")) = [];
    end

    centre = char(validatestring(product{1}, centres));
    release = char(product{2});
    degrees = catalogue.source_degree(catalogue.centre == centre & catalogue.release == release);
    assert(~isempty(degrees), 'ULMO:resolveGraceSHProduct:UnsupportedProduct', ...
        'Unsupported GRACE product for %s and release %s.', centre, release);

    degree = double(product{3});
    if isscalar(degrees) && degree ~= degrees
        warning('ULMO:grace2plmt:InvalidLdata', ...
            '%s %s uses source degree %d. Overriding the requested source degree %d.', ...
            centre, release, degrees, degree);
        degree = degrees;
    else
        assert(ismember(degree, degrees), 'ULMO:resolveGraceSHProduct:UnsupportedProduct', ...
            '%s %s does not support source degree %d.', centre, release, degree);
    end
    product = {centre, release, degree};
end

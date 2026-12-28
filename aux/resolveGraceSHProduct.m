%% RESOLVEGRACESHPRODUCT - Returns the canonical GRACE centre, release and source degree.
% Syntax
%   product = resolveGraceSHProduct(product)
%
% Input arguments
%   product - GRACE source as {centre, release, source degree}.
%
% Output arguments
%   product - Canonical GRACE source as {centre, release, source degree}.
%
% Input files
%   grace_sh_products.csv
%   centre - Canonical centre name.
%   release - Uppercase release label.
%   source_degree - Maximum spherical harmonic degree of the product.
%
% Created by
%   2026/12/08, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function product = resolveGraceSHProduct(product)
    root = fileparts(fileparts(mfilename('fullpath')));
    catalogPath = fullfile(root, 'toolbox', '+ulmo', '+grace', 'grace_sh_products.csv');
    catalog = readtable(catalogPath, TextType="string");
    centres = unique(catalog.centre, 'stable');

    centre = char(validatestring(product{1}, centres));
    release = char(product{2});
    degrees = catalog.source_degree(catalog.centre == centre & catalog.release == release);
    assert(~isempty(degrees), 'ULMO:resolveGraceSHProduct:UnsupportedProduct', ...
        'Unsupported GRACE product for %s and release %s.', centre, release);

    degree = double(product{3});
    if isscalar(degrees) && degree ~= degrees
        warning('ULMO:grace2plmt:InvalidLdata', ...
            '%s %s uses source degree %d. Overriding the requested source degree %d.', ...
            centre, release, degrees, degree);
        degree = degrees;
    else
        assert(ismember(degree, degrees), ...
            'ULMO:resolveGraceSHProduct:UnsupportedProduct', ...
            '%s %s does not support source degree %d.', centre, release, degree);
    end
    product = {centre, release, degree};
end

%% RESOLVEGRACESHPRODUCT - Returns the canonical centre, release and effective source degree.
% The public argument block validates the three product fields before this call.
function product = resolveGraceSHProduct(product, family)
    if nargin < 2
        family = "all";
    end
    [degree, centre] = graceSHSourceDegree(product, family);
    release = char(product{2});
    if degree ~= product{3}
        warning('ULMO:grace2plmt:InvalidLdata', ...
            '%s %s uses source degree %d. Overriding the requested source degree %d.', ...
            centre, release, degree, product{3});
    end
    product = {centre, release, degree};
end

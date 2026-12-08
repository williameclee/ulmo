%% RESOLVEGRACEPRODUCT - Returns the canonical centre, release and effective source degree.
% The public argument block validates the three product fields before this call.
function product = resolveGraceProduct(product, family)
    if nargin < 2
        family = "all";
    end
    centre = graceProductCentre(product{1}, family);
    release = char(product{2});
    degree = double(product{3});
    if strcmp(centre, 'CSR mascon')
        degree = 720;
    elseif strcmp(release, 'RL05')
        if strcmp(centre, 'CSR')
            degree = 60;
        else
            degree = 90;
        end
    end
    if degree ~= product{3}
        warning('ULMO:grace2plmt:InvalidLdata', ...
            '%s %s uses source degree %d. Overriding the requested source degree %d.', ...
            centre, release, degree, product{3});
    end
    product = {centre, release, degree};
end

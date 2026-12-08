%% GRACEPRODUCTCENTRE - Returns the canonical centre name for a GRACE product.
function centre = graceProductCentre(value, family)
    centres = ["CSR", "GFZ", "JPL"];
    if family ~= "GSM"
        centres(end + 1) = "CSR mascon";
    end
    mustBeTextScalar(value);
    centre = char(validatestring(value, centres));
end

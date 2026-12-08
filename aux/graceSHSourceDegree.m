%% GRACESHSOURCEDEGREE - Returns the effective GRACE spherical harmonic source degree.
% RL05 GSM products and CSR mascon harmonics have fixed source bandwidths.
function [degree, centre] = graceSHSourceDegree(product, family)
    centre = graceProductCentre(product{1}, family);
    degree = double(product{3});
    if strcmp(centre, 'CSR mascon')
        degree = 720;
    elseif strcmp(product{2}, 'RL05')
        if strcmp(centre, 'CSR')
            degree = 60;
        else
            degree = 90;
        end
    end
end

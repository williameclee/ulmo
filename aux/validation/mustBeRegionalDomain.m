%% MUSTBEREGIONALDOMAIN - Validates a domain for regional projection or trend analysis.
function mustBeRegionalDomain(domain, operation)
    if operation == "projection" && isnumeric(domain)
        if isscalar(domain)
            return
        end
        mustBeGeographicDomain(domain);
    elseif iscell(domain)
        mustBeTextScalar(domain{1});
        mustBeGeographicDomain(domain{1});
    elseif isa(domain, 'ulmo.region.GeoRegion') || ischar(domain) || isStringScalar(domain)
        mustBeGeographicDomain(domain);
    else
        error('ULMO:mustBeRegionalDomain:InvalidDomain', 'Specify a supported regional domain.');
    end
end

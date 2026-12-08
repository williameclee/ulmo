%% MUSTBEGRACEDOMAIN - Validates a regional GRACE domain.
function mustBeGraceDomain(domain, operation)
    if operation == "projection" && isnumeric(domain)
        if isscalar(domain)
            return
        end
        mustBeGeographicDomain(domain);
    elseif iscell(domain)
        mustBeTextScalar(domain{1});
        mustBeGeographicDomain(domain{1});
    elseif isa(domain, 'GeoDomain') || ischar(domain) || isStringScalar(domain)
        mustBeGeographicDomain(domain);
    else
        error('ULMO:mustBeGraceDomain:InvalidDomain', 'Specify a supported regional GRACE domain.');
    end
end

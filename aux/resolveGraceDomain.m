%% RESOLVEGRACEDOMAIN - Constructs a named domain for a GRACE projection or trend.
function domain = resolveGraceDomain(domain, varargin)
    if iscell(domain)
        if numel(domain) == 2
            domain = GeoDomain(domain{1}, "Buffer", domain{2}, varargin{:});
        else
            domain = GeoDomain(domain{:}, varargin{:});
        end
    elseif ischar(domain) || isstring(domain)
        domain = GeoDomain(domain, varargin{:});
    end
end

%% RESOLVEREGIONALDOMAIN - Constructs a named domain for regional projection or trend analysis.
function domain = resolveRegionalDomain(domain, varargin)
    if iscell(domain)
        if numel(domain) == 2
            domain = ulmo.GeoRegion(domain{1}, "Buffer", domain{2}, varargin{:});
        else
            domain = ulmo.GeoRegion(domain{:}, varargin{:});
        end
    elseif ischar(domain) || isstring(domain)
        domain = ulmo.GeoRegion(domain, varargin{:});
    end
end

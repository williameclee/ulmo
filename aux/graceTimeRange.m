%% GRACETIMERANGE - Returns datetime bounds for the requested GRACE epochs.
function bounds = graceTimeRange(options)
    bounds = [];
    if isfield(options, 'TimeRange')
        bounds = options.TimeRange;
        if isnumeric(bounds)
            bounds = datetime(bounds, 'ConvertFrom', 'datenum');
        end
    end
end

%% MUSTBEGRACERECOMPUTATION - Validates a low-degree recomputation request.
function mustBeGraceRecomputation(value)
    if isempty(value) || ~((islogical(value) && isscalar(value)) || iscell(value) || ischar(value))
        error('ULMO:mustBeGraceRecomputation:InvalidInput', ...
            'Specify a logical flag, a GIA model or solver arguments.');
    end
end

%% NORMALISEGRACERELEASE - Converts a GRACE correction release to its RL label.
% Numeric releases use the integer part, so 6.3 selects RL06.

function release = normaliseGraceRelease(release)
    if isnumeric(release)
        validateattributes(release, {'numeric'}, {'real', 'scalar', '>=', 4, '<', 7});
        release = sprintf('RL%02d', floor(release));
    else
        release = validatestring(release, {'RL04', 'RL05', 'RL06'});
    end
end

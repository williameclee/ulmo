%% GRACECORRECTIONS - Resolves the low-degree replacements for a GRACE release.
function corrections = gracecorrections(release, options)
    supported = strcmp(release, 'RL06');
    for name = ["Deg1Correction", "C20Correction", "C30Correction"]
        enabled = supported;
        if isfield(options, name)
            enabled = options.(name);
        end
        if enabled && ~supported
            error('ULMO:grace2plmt:UnsupportedCorrection', ...
                '%s is not supported for %s. Omit it or set it to false.', name, release);
        end
        corrections.(name) = enabled;
    end
end

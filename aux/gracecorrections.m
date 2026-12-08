%% GRACECORRECTIONS - Resolves the technical notes requested for a GRACE release.
% Omitted options use the release defaults. Suffix lists the requested notes
% in degree order for use in processed filenames.

function corrections = gracecorrections(release, options)
    arguments (Input)
        release
        options (1,1) struct
    end

    if isnumeric(release)
        release = sprintf('RL%02d', floor(release));
    end
    rl06 = strcmpi(release, 'RL06');
    deg1 = rl06;
    if isfield(options, 'Deg1Correction')
        deg1 = options.Deg1Correction;
    end
    if isfield(options, 'C2030Correction')
        series = options.C2030Correction;
    elseif rl06
        series = "TN14";
    else
        series = "none";
    end
    if ~rl06 && (deg1 || series ~= "none")
        error('ULMO:grace2plmt:UnsupportedCorrection', ...
            'Degree-1 and SLR replacement products are unsupported for %s.', release);
    end

    notes = strings(1, 0);
    if deg1
        notes(end + 1) = "TN13";
    end
    if series ~= "none"
        notes(end + 1) = series;
    end
    suffix = "";
    if ~isempty(notes)
        suffix = "-" + strjoin(notes, "_");
    end
    corrections = struct('Deg1Correction', deg1, 'C2030Correction', series, 'Suffix', suffix);
end

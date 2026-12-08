%% GRACECORRECTIONS - Resolves the technical notes requested for a GRACE release.
% Empty options use the release defaults. Suffix lists the requested notes
% in degree order for use in processed filenames.

function corrections = gracecorrections(release, deg1, series)
    arguments (Input)
        release
        deg1 {mustBeNumericOrLogical, mustBeScalarOrEmpty, mustBeReal}
        series
    end

    if isnumeric(release)
        release = sprintf('RL%02d', floor(release));
    end
    rl06 = strcmpi(release, 'RL06');
    if isempty(deg1)
        deg1 = rl06;
    end
    if isempty(series) || isequal(series, "")
        if rl06
            series = "TN14";
        else
            series = "none";
        end
    elseif ~((ischar(series) && isrow(series)) || (isstring(series) && isscalar(series)))
        error('ULMO:gracecorrections:InvalidSeries', 'Select TN14, TN11e or none for C2030Correction.');
    end
    series = string(series);
    mustBeMember(series, ["TN14", "TN11e", "none"]);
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
    corrections = struct('Deg1Correction', logical(deg1), 'C2030Correction', series, 'Suffix', suffix);
end

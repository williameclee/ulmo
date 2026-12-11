%% ulmo.region.regionname - Returns the display name of a geographical region.
%
% Syntax
%   name = ulmo.region.regionname(region)
%   name = ulmo.region.regionname(region, fmt)
%
% Input arguments
%   region - Boundary-function name as a scalar string or character vector.
%       A region specification cell supplies the name in its first element.
%   fmt - The format of the region name
%       - 'abbreviation' or 'abbr' - Abbreviation
%       - 'short' - Short name
%       - 'long' - Long name
%       The default value is 'short'.
%
% Output arguments
%   name - Display name as a scalar string.
%
% Example
%   >>  ulmo.region.regionname('namerica')
%   "N America"
%   >>  ulmo.region.regionname('namerica', 'long')
%   "North America"
%
% Last modified
%   2026/12/11, En-Chi Lee (williameclee@gmail.com)

function displayName = regionname(region, format)

    arguments (Input)
        region
        format (1, 1) string {mustBeMember(format, ["abbreviation", "abbr", "short", "long"])} = "short"
    end

    arguments (Output)
        displayName (1, 1) string
    end

    if iscell(region) && ~isempty(region)
        region = region{1};
    end
    if ischar(region)
        region = convertCharsToStrings(region);
    end
    if ~isStringScalar(region)
        error('ULMO:regionname:InvalidRegion', ...
            'Supply a scalar region name or a cell with the name first.');
    end
    region = lower(region);

    if format == "abbr"
        format = "abbreviation";
    end

    switch region
        case "namerica"

            switch format
                case "abbreviation"
                    displayName = "NA";
                case "short"
                    displayName = "N America";
                case "long"
                    displayName = "North America";
            end

        case "samerica"

            switch format
                case "abbreviation"
                    displayName = "SA";
                case "short"
                    displayName = "S America";
                case "long"
                    displayName = "South America";
            end

        case "nonicesheetland"
            displayName = "Land outside Greenland and Antarctica";

        case "continents"
            displayName = "All continents";

        case "oceans"

            switch format
                case "abbreviation"
                    displayName = "Global";
                case "short"
                    displayName = "Global mean";
                case "long"
                    displayName = "Global mean";
            end

        case "atlantic"

            switch format
                case "abbreviation"
                    displayName = "Atl";
                case "short"
                    displayName = "Atlantic";
                case "long"
                    displayName = "Atlantic Ocean";
            end

        case "natlantic"

            switch format
                case "abbreviation"
                    displayName = "N Atl";
                case "short"
                    displayName = "N Atlantic";
                case "long"
                    displayName = "North Atlantic Ocean";
            end

        case "satlantic"

            switch format
                case "abbreviation"
                    displayName = "S Atl";
                case "short"
                    displayName = "S Atlantic";
                case "long"
                    displayName = "South Atlantic Ocean";
            end

        case "pacific"

            switch format
                case "abbreviation"
                    displayName = "Pac";
                case "short"
                    displayName = "Pacific";
                case "long"
                    displayName = "Pacific Ocean";
            end

        case "npacific"

            switch format
                case "abbreviation"
                    displayName = "N Pac";
                case "short"
                    displayName = "N Pacific";
                case "long"
                    displayName = "North Pacific Ocean";
            end

        case "spacific"

            switch format
                case "abbreviation"
                    displayName = "S Pac";
                case "short"
                    displayName = "S Pacific";
                case "long"
                    displayName = "South Pacific Ocean";
            end

        case "indian"

            switch format
                case "short"
                    displayName = "Indian";
                case "long"
                    displayName = "Indian Ocean";
                otherwise
                    displayName = "Indian";
            end

        otherwise
            displayName = capitalise(region);

    end

end

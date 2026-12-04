%% DOWNLOADGRACETN13 - Downloads the RL06 degree-1 geocentre motion series for a GRACE processing centre.
%
% Syntax
%   path = downloadGraceTN13()
%   path = downloadGraceTN13(centre)
%   path = downloadGraceTN13(__, Name=Value)
%
% Input arguments
%   centre (optional) - GRACE processing centre, 'CSR', 'GFZ' or 'JPL'.
%       Default centre: 'CSR'.
%   BeQuiet (name-value) - Whether to suppress the download message.
%       Default setting: false.
%
% Output arguments
%   path - Downloaded file's local path.
%
% Output file content
%   TN-13_GEOC_<centre>_<release>.txt - Published GRACE degree-1 series.
%       Each GRCOF2 record gives the degree, order, cosine and sine coefficients,
%       their standard deviations and the epoch bounds.
%
% Data sources
%   https://podaac.jpl.nasa.gov/gravity/gracefo-documentation
%
% See also
%   GRACEDEG1, DOWNLOADGRACETN14
%
% Created by
%   2026/12/04, En-Chi Lee (williameclee@gmail.com)

function path = downloadGraceTN13(centre, options)

    arguments (Input)
        centre (1, 1) string {mustBeMember(centre, ["CSR", "GFZ", "JPL"])} = "CSR"
        options.BeQuiet (1, 1) logical = false
        options.CallChain (1, :) string {mustBeNonmissing} = strings(1, 0)
    end

    arguments (Output)
        path (1, 1) string
    end

    release = "RL0603";

    if centre == "JPL"
        release = "RL0601";
    end

    name = "TN-13_GEOC_" + centre + "_" + release + ".txt";
    url = "https://archive.podaac.earthdata.nasa.gov/" + ...
        "podaac-ops-cumulus-docs/gracefo/open/docs/" + name;
    path = downloadGraceTextFile(url, 'Degree1', 'TN13', ...
        BeQuiet = options.BeQuiet, CallChain = [options.CallChain, string(mfilename)]);
end

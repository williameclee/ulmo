%% DOWNLOADGRACETN11E - Downloads the CSR C20 and C30 series.
%
% Syntax
%   path = downloadGraceTN11e()
%   path = downloadGraceTN11e(Name=Value)
%
% Input arguments
%   BeQuiet (name-value) - Whether to suppress the download message.
%       Default setting: false.
%   CallChain (name-value) - Caller names for the progress message, in call order.
%       Data type: string vector.
%       Default call chain: strings(1, 0).
%
% Output arguments
%   path - String scalar containing the downloaded file's local path.
%       Destination: Degree2 under GRACEDATA, or under IFILES/GRACE when GRACEDATA is unset.
%
% Output file content
%   TN11E.txt - Published satellite laser ranging estimates by epoch.
%       Columns 3 and 6 give C20 and C30. Columns 5 and 8 give their standard
%       deviations in units of 1e-10. Columns 1 and 9 give the epoch bounds in Modified Julian Days.
%
% Data sources
%   UT/CSR TN11e. https://ftp.csr.utexas.edu/pub/slr/TN11E/TN11E.txt
%
% See also
%   DOWNLOADGRACETN14
%
% Created by
%   2026/12/04, En-Chi Lee (williameclee@gmail.com)

function path = downloadGraceTN11e(options)

    arguments (Input)
        options.BeQuiet (1, 1) logical = false
        options.CallChain (1, :) string {mustBeNonmissing} = strings(1, 0)
    end

    arguments (Output)
        path (1, 1) string
    end

    url = "https://ftp.csr.utexas.edu/pub/slr/TN11E/TN11E.txt";
    path = downloadGraceTextFile(url, 'Degree2', 'TN11e', ...
        options.BeQuiet, [options.CallChain, string(mfilename)]);
end

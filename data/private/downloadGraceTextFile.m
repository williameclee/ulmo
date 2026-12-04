%% DOWNLOADGRACETEXTFILE - Replaces a local technical note after its download succeeds.
%
% Syntax
%   path = downloadGraceTextFile(url, subfolder, product, beQuiet, callChain)
%
% Input arguments
%   url - URL of the published text file.
%   subfolder - Destination folder relative to the GRACE data root.
%   product - Technical-note name for the progress message.
%   beQuiet - Whether to suppress the progress message.
%   callChain - String vector of caller names in call order.
%
% Output arguments
%   path - String scalar containing the local text file path.
%
% Output file content
%   The destination file contains the downloaded bytes and uses the published filename.
%
% See also
%   GETGRACEFOLDERPATH, DOWNLOADGRACETN13, DOWNLOADGRACETN14, DOWNLOADGRACETN11E
%
% Created by
%   2026/12/04, En-Chi Lee (williameclee@gmail.com)

function path = downloadGraceTextFile(url, subfolder, product, beQuiet, callChain)

    arguments (Input)
        url (1, 1) string {mustBeNonmissing, mustBeNonzeroLengthText}
        subfolder (1, 1) string {mustBeNonmissing, mustBeNonzeroLengthText}
        product (1, 1) string {mustBeNonmissing, mustBeNonzeroLengthText}
        beQuiet (1, 1) logical
        callChain (1, :) string {mustBeNonmissing}
    end

    arguments (Output)
        path (1, 1) string
    end

    folder = getGraceFolderPath(subfolder, EnsureExists = true);

    [~, name, ext] = fileparts(url);
    path = fullfile(folder, name + ext);

    if ~beQuiet
        fprintf('[ULMO>%s] Downloading %s to %s.\n', callchaintext(callChain), product, path);
    end

    tmp = tempname(folder) + ext;
    cleanup = onCleanup(@() deletefileifpresent(tmp));
    websave(tmp, url);
    movefile(tmp, path, 'f');
end

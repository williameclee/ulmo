%% DOWNLOADGRACETEXTFILE - Replaces a local technical note after its download succeeds.
function path = downloadGraceTextFile(url, subfolder, product, beQuiet, callChain)
    folder = getGraceFolderPath(subfolder);
    if ~isfolder(folder)
        mkdir(folder);
    end
    [~, name, ext] = fileparts(url);
    path = fullfile(folder, [name, ext]);

    if ~beQuiet
        fprintf('[ULMO>%s] Downloading %s to %s.\n', callchaintext(callChain), product, path);
    end
    temporary = [tempname(folder), ext];
    cleanup = onCleanup(@() deletefileifpresent(temporary));
    websave(temporary, url);
    movefile(temporary, path, 'f');
end

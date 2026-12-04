%% GRACEDATAFOLDER - Returns the full path to a folder under the GRACE data root.
function folder = graceDataFolder(subfolder)
    root = getenv('GRACEDATA');
    if isempty(root)
        root = fullfile(getenv('IFILES'), 'GRACE');
    end
    folder = char(java.io.File(pwd).toPath().resolve(fullfile(root, subfolder)).normalize());
end

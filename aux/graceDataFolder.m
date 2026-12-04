%% GRACEDATAFOLDER - Returns the path to a folder under the GRACE data root.
function folder = graceDataFolder(subfolder)
    root = getenv('GRACEDATA');
    if isempty(root)
        root = fullfile(getenv('IFILES'), 'GRACE');
    end
    folder = fullfile(root, subfolder);
end

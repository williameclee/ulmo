%% INSTALLSOLVERFIXTURES - Installs temporary solver substitutes in the requested order.
% A later fixture set can replace a reader from an earlier set.
function installSolverFixtures(testCase, folder, sets, names)
    root = fileparts(mfilename('fullpath'));
    readers = configureDictionary("string", "string");

    for name = sets
        files = dir(fullfile(root, name, '*.m.txt'));
        if nargin == 4
            files = files(ismember({files.name}, strcat(names, '.m.txt')));
        end
        for iFile = 1:numel(files)
            file = files(iFile);
            target = erase(file.name, '.m.txt');
            parts = strsplit(target, '.');
            targetFolder = folder;
            for iPart = 1:numel(parts) - 1
                targetFolder = fullfile(targetFolder, ['+', parts{iPart}]);
            end
            if ~isfolder(targetFolder)
                mkdir(targetFolder);
            end
            path = fullfile(targetFolder, [parts{end}, '.m']);
            copyfile(fullfile(file.folder, file.name), path);
            if numel(parts) > 1
                readers(target) = path;
            end
        end
    end

    testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
    for reader = keys(readers).'
        testCase.assertEqual(string(which(reader)), readers(reader));
    end
end

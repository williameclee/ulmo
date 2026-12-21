%% INSTALLSOLVERFIXTURES - Installs temporary solver substitutes in the requested order.
% A later fixture set can replace a reader from an earlier set.
function installSolverFixtures(testCase, folder, sets, names)
    root = fileparts(mfilename('fullpath'));
    graceFolder = fullfile(folder, '+ulmo', '+grace');
    mkdir(graceFolder);

    for name = sets
        files = dir(fullfile(root, name, '*.m.txt'));
        if nargin == 4
            files = files(ismember({files.name}, strcat(names, '.m.txt')));
        end
        for iFile = 1:numel(files)
            file = files(iFile);
            target = erase(file.name, '.txt');
            if startsWith(target, 'ulmo.grace.')
                path = fullfile(graceFolder, extractAfter(target, 'ulmo.grace.'));
            else
                path = fullfile(folder, target);
            end
            copyfile(fullfile(file.folder, file.name), path);
        end
    end

    testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
    readers = dir(fullfile(graceFolder, '*.m'));
    for iReader = 1:numel(readers)
        file = readers(iReader).name;
        testCase.assertEqual(which(['ulmo.grace.', erase(file, '.m')]), fullfile(graceFolder, file));
    end
end

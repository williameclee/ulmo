%% INSTALLSOLVERFIXTURES - Installs temporary solver substitutes in the requested order.
% A later fixture set can replace a reader from an earlier set.
function installSolverFixtures(testCase, folder, sets, names)
    root = fileparts(mfilename('fullpath'));
    filesBySet = arrayfun(@(name) dir(fullfile(root, name, '*.m.txt')), sets, UniformOutput = false);
    files = vertcat(filesBySet{:});
    if nargin == 4
        files = files(ismember({files.name}, strcat(names, '.m.txt')));
    end

    targets = erase(string({files.name}), ".m.txt");
    for iFile = 1:numel(files)
        file = files(iFile);
        path = fixtureFile(folder, targets(iFile));
        if ~isfolder(fileparts(path))
            mkdir(fileparts(path));
        end
        copyfile(fullfile(file.folder, file.name), path);
    end

    testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
    for name = unique(targets(startsWith(targets, "ulmo.")))
        testCase.assertEqual(which(name), fixtureFile(folder, name));
    end
end

function path = fixtureFile(folder, name)
    % For example, ulmo.sle.solveSle becomes +ulmo/+sle/solveSle.m.
    parts = split(name, ".");
    packages = cellstr("+" + parts(1:end-1));
    path = fullfile(folder, packages{:}, [char(parts(end)), '.m']);
end

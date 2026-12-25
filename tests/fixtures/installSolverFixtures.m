%% INSTALLSOLVERFIXTURES - Installs temporary solver substitutes in the requested order.
%
% Syntax
%   installSolverFixtures(testCase, folder, sets)
%   installSolverFixtures(testCase, folder, sets, names)
%
% Input arguments
%   testCase - Test case that restores the MATLAB path at teardown.
%   folder - Root of the temporary MATLAB path.
%   sets - Fixture folders in installation order. Later sets take precedence.
%   names (optional) - Fixture names without the .m.txt suffix.
%
% Notes
%   Each qualified name determines its package folders. The installer
%   checks that MATLAB resolves each qualified reader to its substitute.
%
% Created by
%   2026/12/21, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/25, En-Chi Lee (williameclee@gmail.com)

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

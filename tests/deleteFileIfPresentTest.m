%% DELETEFILEIFPRESENTTEST - Checks temporary-file cleanup in an isolated folder.
%
% Created by
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

classdef deleteFileIfPresentTest < matlab.unittest.TestCase
    methods (TestMethodSetup)
        function temporaryFolder(t)
            t.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
        end
    end

    methods (Test)
        function relativePathAndRepeatedDeletion(t)
            % A second cleanup after the file has gone must be harmless.
            writelines("temporary", "field.tmp");
            ulmo.util.deleteFileIfPresent('field.tmp');
            t.verifyFalse(isfile("field.tmp"));
            t.verifyWarningFree(@() ulmo.util.deleteFileIfPresent("field.tmp"));
        end

        function cleanupAfterMove(t)
            % Cache writers move the temporary file before the callback runs.
            file = fullfile(pwd, "field.tmp");
            writelines("saved", file);
            cleanup = onCleanup(@() ulmo.util.deleteFileIfPresent(file));
            movefile(file, "field.nc");
            clear cleanup
            t.verifyEqual(readlines("field.nc", EmptyLineRule="skip"), "saved");
        end

        function leavesDirectoryIntact(t)
            % A directory with the requested name is never removed.
            mkdir("data");
            ulmo.util.deleteFileIfPresent("data");
            t.verifyTrue(isfolder("data"));
        end

        function removesLinkAndPreservesTarget(t)
            % With recycling enabled only the symbolic link should disappear.
            writelines("original", "target.txt");
            if ispc
                [status, message] = system('mklink link.txt target.txt');
                t.assumeEqual(status, 0, message);
            else
                [status, message] = system('ln -s target.txt link.txt');
                t.assertEqual(status, 0, message);
            end
            t.assertTrue(isfile("link.txt"));
            t.addTeardown(@recycle, recycle);
            recycle('on');
            ulmo.util.deleteFileIfPresent(fullfile(pwd, "link.txt"));
            t.verifyFalse(isfile("link.txt"));
            t.verifyEqual(readlines("target.txt", EmptyLineRule="skip"), "original");
        end
    end
end

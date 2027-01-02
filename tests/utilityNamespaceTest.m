%% UTILITYNAMESPACETEST - Checks shared utilities outside the ULMO checkout.
%
% Created by
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

classdef utilityNamespaceTest < matlab.unittest.TestCase
    methods (Test)
        function toolboxOnly(t)
            % Exclude the checkout root, aux and any other ULMO installation.
            root = fileparts(fileparts(mfilename('fullpath')));
            toolbox = fullfile(root, 'toolbox');
            t.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            t.addTeardown(@path, path);
            restoredefaultpath
            addpath(toolbox)

            for name = ["callchaintext", "filehref", "deletefileifpresent"]
                t.verifyEmpty(which(name));
                t.verifyFalse(isfile(fullfile(root, "aux", name + ".m")));
            end
            for name = ["formatCallChain", "formatFileLink", "deleteFileIfPresent"]
                qualified = "ulmo.util." + name;
                file = fullfile(toolbox, "+ulmo", "+util", name + ".m");
                t.assertEqual(string(which(qualified)), file);
                t.verifyFalse(ulmo.region.isRegion(qualified));
                t.verifyEmpty(which(name));
            end

            % Run all three utilities without relying on any other ULMO folder.
            writelines("temporary", "field.tmp");
            t.verifySubstring(ulmo.util.formatCallChain("ulmo.util.formatFileLink"), ...
                which("ulmo.util.formatFileLink"));
            t.verifySubstring(ulmo.util.formatFileLink("field.tmp"), '>field.tmp</a>');
            ulmo.util.deleteFileIfPresent("field.tmp");
            t.verifyFalse(isfile("field.tmp"));

            % A local boundary can still use a utility's short name.
            writelines(["function xy = formatFileLink()"
                        "xy = [0 0; 1 0; 1 1; 0 0];"
                        "end"], "formatFileLink.m");
            rehash
            t.verifyTrue(ulmo.region.isRegion("formatFileLink"));
            t.verifyFalse(ulmo.region.isRegion("ulmo.util.formatFileLink"));
        end
    end
end

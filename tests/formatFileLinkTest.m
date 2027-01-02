%% FORMATFILELINKTEST - Checks file links for the MATLAB Command Window.
%
% Created by
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

classdef formatFileLinkTest < matlab.unittest.TestCase
    methods (Test)
        function defaultLabel(t)
            % An omitted or empty label includes the extension but no folder.
            file = "data/mean field.nc";
            expected = ['<a href="matlab: fprintf(''data/mean field.nc\n'');' ...
                'open(''data/mean field.nc'')">mean field.nc</a>'];
            t.verifyEqual(ulmo.util.formatFileLink(file), expected);
            t.verifyEqual(ulmo.util.formatFileLink(file, ""), expected);
        end

        function customLabel(t)
            % A custom label changes neither the printed path nor the file opened.
            expected = '<a href="matlab: fprintf(''data/field.nc\n'');open(''data/field.nc'')">SSH</a>';
            t.verifyEqual(ulmo.util.formatFileLink('data/field.nc', 'SSH'), expected);
        end

        function rejectsMultipleFilesOrLabels(t)
            % Each link refers to a single file and has a single label.
            id = 'MATLAB:validation:IncompatibleSize';
            t.verifyError(@() ulmo.util.formatFileLink(["a.nc", "b.nc"]), id);
            t.verifyError(@() ulmo.util.formatFileLink("a.nc", ["a", "b"]), id);
        end
    end
end

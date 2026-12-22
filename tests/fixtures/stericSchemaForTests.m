%% STERICSCHEMAFORTESTS - Calls the private steric schema helper for a test.
% Restore the current folder before the test calls any public readers.

function schema = stericSchemaForTests(varargin)
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    folder = fullfile(root, 'toolbox', '+ulmo', '+steric', 'private');
    fixture = matlab.unittest.fixtures.CurrentFolderFixture(folder);
    schema = fixture.applyAndRun(@() stericfieldschema(varargin{:}));
end

%% buildFieldSchemaForTests - Calls the private steric schema helper for a test.
% Restores the current folder before the test calls any public readers.
%
% Last modified
%   2026/12/22, En-Chi Lee (williameclee@gmail.com)

function schema = buildFieldSchemaForTests(varargin)
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    folder = fullfile(root, 'toolbox', '+ulmo', '+steric', 'private');
    fixture = matlab.unittest.fixtures.CurrentFolderFixture(folder);
    schema = fixture.applyAndRun(@() buildFieldSchema(varargin{:}));
end

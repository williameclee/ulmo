%% RECORDNCREADS - Records netCDF variable names and subsets read during a test.
% The temporary wrapper delegates each call to the original NCREAD.
%
% Syntax
%   reads = recordNcReads(testCase)
%   names = reads.names()
%   reads.verifySlab(variable, start, count)
%
% Input arguments
%   testCase - Test case that restores the search path and clears the log.
%   variable - Name of the variable expected to be read exactly once.
%   start, count - Expected start indices and counts passed to NCREAD.
%
% Created by
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

function reads = recordNcReads(testCase)
    % The temporary NCREAD shares only the callback. Its log stays local to this test.
    global ULMO_NC_READ_RECORDER %#ok<GVMIS>
    originalRead = @ncread;
    names = strings(1, 0);
    calls = {};
    ULMO_NC_READ_RECORDER = @recordRead;
    testCase.addTeardown(@clearRecorder);

    tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
    writelines(["function result = ncread(varargin)"
                "global ULMO_NC_READ_RECORDER"
                "result = ULMO_NC_READ_RECORDER(varargin{:});"
                "end"], fullfile(tmp.Folder, 'ncread.m'));
    testCase.applyFixture(matlab.unittest.fixtures.PathFixture(tmp.Folder));
    reads.names = @variableNames;
    reads.verifySlab = @verifySlab;

    function result = recordRead(varargin)
        names(end + 1) = string(varargin{2});
        calls{end + 1} = varargin;
        result = originalRead(varargin{:});
    end

    function result = variableNames()
        result = names;
    end

    function verifySlab(variable, start, count)
        selected = calls(names == string(variable));
        testCase.assertNumElements(selected, 1);
        testCase.verifyEqual(selected{1}(3:4), {start, count});
    end
end

function clearRecorder()
    clear global ULMO_NC_READ_RECORDER
end

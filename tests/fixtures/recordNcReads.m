%% RECORDNCREADS - Records netCDF variable names and subsets read during a test.
% Wrap one reader at a time because NCREAD also calls netcdf.getVar.
%
% Syntax
%   reads = recordNcReads(testCase)
%   reads = recordNcReads(testCase, "netcdf.getVar")
%   names = reads.names()
%   slabs = reads.slabs(variable)
%   reads.verifySlab(variable, start, count)
%
% Input arguments
%   testCase - Test case that restores the search path and clears the log.
%   variable - Name of the variable to inspect. verifySlab expects one read.
%   reader (optional) - "ncread" (default) or "netcdf.getVar".
%   start, count - Expected one-based start indices and counts.
%       Omit both to verify a whole-variable read.
%
% Output arguments
%   slabs - One cell of read arguments per call, in order, with one-based starts.
%
% Created by
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function reads = recordNcReads(testCase, reader)
    arguments (Input)
        testCase
        reader (1, 1) string {mustBeMember(reader, ["ncread", "netcdf.getVar"])} = "ncread"
    end

    global ULMO_NC_READ_RECORDER %#ok<GVMIS>
    originalRead = @ncread;
    names = strings(1, 0);
    calls = {};
    testCase.addTeardown(@clearRecorder);

    tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
    if reader == "netcdf.getVar"
        ULMO_NC_READ_RECORDER = @recordGetVar;
        mkdir(tmp.Folder, '+netcdf');
        wrapper = fullfile(tmp.Folder, '+netcdf', 'getVar.m');
    else
        ULMO_NC_READ_RECORDER = @recordRead;
        wrapper = fullfile(tmp.Folder, 'ncread.m');
    end
    [~, name] = fileparts(wrapper);
    writelines(["function result = " + name + "(varargin)"
                "global ULMO_NC_READ_RECORDER"
                "result = ULMO_NC_READ_RECORDER(varargin{:});"
                "end"], wrapper);
    testCase.applyFixture(matlab.unittest.fixtures.PathFixture(tmp.Folder));
    reads.names = @variableNames;
    reads.slabs = @slabs;
    reads.verifySlab = @verifySlab;

    function result = recordRead(varargin)
        names(end + 1) = string(varargin{2});
        calls{end + 1} = varargin(3:end);
        result = originalRead(varargin{:});
    end

    function result = recordGetVar(fileId, varId, varargin)
        names(end + 1) = string(netcdf.inqVar(fileId, varId));
        slice = varargin;
        if ~isempty(slice) && isnumeric(slice{1})
            slice{1} = slice{1} + 1;
        end
        calls{end + 1} = slice;
        % MATLAB resolves package functions at call time, even through a handle.
        rmpath(tmp.Folder);
        restore = onCleanup(@() addpath(tmp.Folder));
        result = netcdf.getVar(fileId, varId, varargin{:});
    end

    function result = variableNames()
        result = names;
    end

    function selected = slabs(variable)
        selected = calls(names == string(variable));
    end

    function verifySlab(variable, varargin)
        selected = slabs(variable);
        testCase.assertNumElements(selected, 1);
        testCase.verifyEqual(selected{1}, varargin);
    end
end

function clearRecorder()
    clear global ULMO_NC_READ_RECORDER
end

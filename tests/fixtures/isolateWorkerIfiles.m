%% ISOLATEWORKERIFILES - Aligns parallel workers with a test IFILES folder.
% Prevents a test from starting a parallel pool that inherits a temporary
% folder, and updates existing process-pool workers to use the test folder.
%
% Syntax
%   isolateWorkerIfiles(testCase, folder)
%
% Input arguments
%   testCase - Test case that restores parallel settings and worker IFILES at teardown.
%   folder - Temporary IFILES folder for the test.
%
% Created by
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

function isolateWorkerIfiles(testCase, folder)
    arguments (Input)
        testCase (1, 1) matlab.unittest.TestCase
        folder (1, 1) string {mustBeNonmissing, mustBeNonzeroLengthText}
    end

    if ~(license('test', 'Distrib_Computing_Toolbox') && ~isempty(which('gcp')))
        return
    end

    pool = gcp('nocreate');
    if isempty(pool)
        ps = parallel.Settings;
        previousAutoCreate = ps.Pool.AutoCreate;
        if previousAutoCreate
            ps.Pool.AutoCreate = false;
            testCase.addTeardown(@restoreAutoCreate, ps, previousAutoCreate);
        end
        return
    end

    if isa(pool, 'parallel.ProcessPool')
        previousFolders = fetchOutputs( ...
            parfevalOnAll(pool, @getenv, 1, 'IFILES'), UniformOutput = false);
        fetchOutputs(parfevalOnAll(pool, @setenv, 0, 'IFILES', char(folder)));
        testCase.addTeardown(@restoreWorkerIfiles, pool, previousFolders{1});
    end
end

function restoreAutoCreate(ps, previousAutoCreate)
    ps.Pool.AutoCreate = previousAutoCreate;
end

function restoreWorkerIfiles(pool, previousFolder)
    if isvalid(pool) && pool.Connected
        fetchOutputs(parfevalOnAll(pool, @setenv, 0, 'IFILES', previousFolder));
    end
end

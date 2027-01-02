classdef formatCallChainTest < matlab.unittest.TestCase
    % Unit tests for ulmo.util.formatCallChain
    methods (Test)
        function testEmptyInput(testCase)
            % Test with empty input
            actualOutput = ulmo.util.formatCallChain('');
            testCase.verifyEmpty(actualOutput);
            actualOutput = ulmo.util.formatCallChain("");
            testCase.verifyEmpty(actualOutput);
            actualOutput = ulmo.util.formatCallChain({});
            testCase.verifyEmpty(actualOutput);
        end

        function testSingleFunctionInput(testCase)
            % Test with a single function name
            fun = "sum";
            expectedOutput = sprintf('<a href="matlab: open(''%s'')">%s</a>', which(fun), fun);
            actualOutput = ulmo.util.formatCallChain(fun);
            testCase.verifyEqual(actualOutput, expectedOutput);
        end

        function qualifiedCallerAndPrivateFile(testCase)
            % Keep qualified names and label private files by their base name.
            caller = "ulmo.grace.gracedeg2";
            callerFile = which(caller);
            testCase.assertNotEmpty(callerFile);
            helper = fullfile(fileparts(callerFile), 'private', 'downloadGraceTN14.m');
            testCase.assertTrue(isfile(helper));
            expected = sprintf(['<a href="matlab: open(''%s'')">ulmo.grace.gracedeg2</a>>' ...
                '<a href="matlab: open(''%s'')">downloadGraceTN14</a>'], callerFile, helper);
            testCase.verifyEqual(ulmo.util.formatCallChain({caller, helper}), expected);
        end

        function testMultipleFunctionsInput(testCase)
            % Test with multiple function names
            funs = {"sum", "numel", "ndims"};
            expectedOutput = sprintf('<a href="matlab: open(''%s'')">%s</a>>', which(funs{1}), funs{1});

            for i = 2:length(funs)
                expectedOutput = strcat(expectedOutput, sprintf('<a href="matlab: open(''%s'')">%s</a>>', which(funs{i}), funs{i}));
            end

            expectedOutput = expectedOutput(1:end - 1); % Remove trailing '>'
            actualOutput = ulmo.util.formatCallChain(funs);
            testCase.verifyEqual(actualOutput, expectedOutput);
        end

        function testColumnCellVectorInput(testCase)
            % Test with a column cell vector input
            funs = {"sum"; "numel"};
            expectedOutput = sprintf('<a href="matlab: open(''%s'')">%s</a>>', which(funs{1}), funs{1});
            expectedOutput = strcat(expectedOutput, sprintf('<a href="matlab: open(''%s'')">%s</a>', which(funs{2}), funs{2}));
            actualOutput = ulmo.util.formatCallChain(funs);
            testCase.verifyEqual(actualOutput, expectedOutput);
        end

        function testConsecutiveIdenticalFunctions(testCase)
            % Test with consecutive identical function names
            funs = {"sum", "sum", "numel", "numel", "ndims"};
            expectedOutput = sprintf('<a href="matlab: open(''%s'')">%s</a>>', which(funs{1}), funs{1});
            expectedOutput = strcat(expectedOutput, sprintf('<a href="matlab: open(''%s'')">%s</a>>', which(funs{3}), funs{3}));
            expectedOutput = strcat(expectedOutput, sprintf('<a href="matlab: open(''%s'')">%s</a>', which(funs{5}), funs{5}));
            actualOutput = ulmo.util.formatCallChain(funs);
            testCase.verifyEqual(actualOutput, expectedOutput);
            testCase.verifyEqual(ulmo.util.formatCallChain(string(funs)), expectedOutput);
            testCase.verifyEqual(ulmo.util.formatCallChain(string(funs(:))), expectedOutput);
        end

        function testInvalidInput(testCase)
            % Test with invalid input
            testCase.verifyError(@() ulmo.util.formatCallChain(123), 'MATLAB:validators:mustBeA');
        end
    end
end

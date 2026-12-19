%% CAPITALISETEST - Checks capitalisation of empty text.
classdef capitaliseTest < matlab.unittest.TestCase
    methods (Test)
        function emptyText(t)
            t.verifyEqual(capitalise(""), "");
            t.verifyEqual(capitalise(''), '');
            t.verifyEqual(capitalise(string.empty), string.empty);
        end
    end
end

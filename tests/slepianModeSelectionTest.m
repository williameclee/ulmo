%% SLEPIANMODESELECTIONTEST - Checks Slepian mode counts and column ordering.
%
% Created by
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

classdef slepianModeSelectionTest < matlab.unittest.TestCase
    methods (Test)
        function extendsOnlyExactTies(t)
            resolve = @ulmo.slepian.resolveSlepianModeCount;
            V = [0.3 0.05 0.3-eps(0.3) 0.8 0.3 0.3];
            [J, idxs] = resolve("sHaNnOn+TiEs", 6, sum(V), Eigenvalues = V);
            t.verifyEqual(J, 4);
            t.verifyEqual(idxs, [4 1 5 6]);
            t.verifyEqual(resolve("Shannon", 6, sum(V)), 2);
            t.verifyEqual(resolve("Shannon+ties", 3, 0, Eigenvalues = zeros(3, 1)), 3);
            t.verifyEqual(resolve("Shannon+ties", 2, 1, Eigenvalues = [0.7; 0.3]), 1);
            t.verifyError(@() resolve("Shannon+ties", 6, sum(V)), ...
                'ULMO:resolveSlepianModeCount:Eigenvalues');

            % Keep the original order and signs of the selected supplied columns.
            G = eye(9, 6);
            G(:, 1) = -G(:, 1);
            basis = prepareslepianbasis(30, 2, "Shannon+ties", {G, V.', sum(V)});
            t.verifyEqual(basis, {G(:, [1 4 5 6]), V([1 4 5 6]).', sum(V)});
        end

        function resolvesCountsAndBounds(t)
            resolve = @ulmo.slepian.resolveSlepianModeCount;
            t.verifyEqual(resolve(uint8(3), 8), 3);
            t.verifyEqual(resolve('ALL', 8), 8);
            t.verifyEqual(resolve("Shannon", 8, 0), 1);
            t.verifyEqual(resolve('sHaNnOn', 8, 1.5), 2);
            t.verifyEqual(resolve("Shannon", 8, 9.1), 8);
            t.verifyError(@() resolve("Shannon", 8), ...
                'ULMO:resolveSlepianModeCount:MissingShannonNumber');
            t.verifyError(@() resolve(9, 8), 'ULMO:resolveSlepianModeCount:TooManyModes');
        end

        function rejectsInvalidRequests(t)
            for request = {[], 0, -1, 1.5, Inf, NaN, 1i, true, [1 2], "N", "auto", ...
                    "2", "", string(missing), ["all" "Shannon"], {'Shannon'}, {"all"}}
                t.verifyError(@() ulmo.slepian.resolveSlepianModeCount(request{1}, 8, 2), ...
                    'ULMO:resolveSlepianModeCount:InvalidTruncation');
            end
        end

        function suppliedSubsetWarnsOnceAndKeepsAllColumns(t)
            % Each excessive request must report both counts and preserve signs.
            G = eye(9);
            supplied = {[-G(:, 3), G(:, 1)], [0.2; 0.9], 4.7};
            for request = {6, "Shannon"}
                [messages, retained] = evalc('prepareslepianbasis(30, 2, request{1}, supplied)');
                t.verifyEqual(retained, supplied);
                t.verifyEqual(count(messages, 'Requested '), 1);
                if isnumeric(request{1})
                    t.verifySubstring(messages, 'Requested 6 modes');
                else
                    t.verifySubstring(messages, 'Requested 5 modes');
                end
                t.verifySubstring(messages, 'all 2 supplied modes');
            end
            t.verifyWarningFree(@() prepareslepianbasis(30, 2, "all", supplied));
        end

        function retainsInputOrderAtTies(t)
            select = @ulmo.slepian.selectSlepianModes;
            V = [0.2 0.8 0.9 0.1 0.8];
            for values = {V, V.', single(V)}
                t.verifyEqual(select(values{1}, 2), [3 2]);
                t.verifyEqual(select(values{1}, 5), [3 2 5 1 4]);
                t.verifyEqual(select(values{1}, 3, SortByConcentration = false), 1:3);
            end
            t.verifyEqual(select(0, 1), 1);
            t.verifyError(@() select(V, 6), 'ULMO:selectSlepianModes:TooManyModes');
        end
    end
end

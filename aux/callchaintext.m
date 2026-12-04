%% CALLCHAINTEXT - Generates a call stack for a list of functions.
% Syntax
%   txt = callchaintext(fun)
%   txt = callchaintext([fun1, fun2, ...])
%
% Input arguments
%   funs - Caller names in call order, supplied as a string array, character
%       vector or cell array of text scalars. Consecutive duplicates appear once.
%
% Output arguments
%   txt - Character row vector with a clickable link for each caller.
%
% Last modified
%   2026/12/04, En-Chi Lee (williameclee@gmail.com)
%   2026/02/14, williameclee@arizona.edu (@williameclee)
%      - Removed consecutive identical functions from the input list

function callChainTxt = callchaintext(funs)

    arguments (Input)
        funs {mustBeA(funs, {'char', 'string', 'cell'})}
    end

    arguments (Output)
        callChainTxt char {mustBeTextScalar}
    end

    funs = reshape(string(funs), 1, []);
    if all(funs == "")
        callChainTxt = '';
        return
    end

    funs = funs([true, funs(2:end) ~= funs(1:end-1)]);
    links = strings(size(funs));
    for iCaller = 1:numel(funs)
        links(iCaller) = sprintf('<a href="matlab: open(''%s'')">%s</a>', ...
            which(funs(iCaller)), funs(iCaller));
    end
    callChainTxt = char(join(links, ">"));

end

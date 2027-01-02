%% FORMATCALLCHAIN - Formats a chain of callers as links in the MATLAB Command Window.
%
% Syntax
%   txt = ulmo.util.formatCallChain(fun)
%   txt = ulmo.util.formatCallChain([fun1, fun2, ...])
%
% Input arguments
%   funs - Ordered function names or full paths to private MATLAB files.
%       Consecutive duplicates appear only once.
%
% Output arguments
%   txt - Character vector with a clickable link for each caller.
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

function callChainTxt = formatCallChain(funs)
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

funs = funs([true, funs(2:end) ~= funs(1:end - 1)]);
links = strings(size(funs));

for iCaller = 1:numel(funs)
    caller = funs(iCaller);
    if endsWith(caller, ".m") && contains(caller, filesep)
        path = caller;
        [~, label] = fileparts(caller);
    else
        path = which(caller);
        label = caller;
    end

    links(iCaller) = sprintf('<a href="matlab: open(''%s'')">%s</a>', ...
        path, label);
end

callChainTxt = char(join(links, ">"));
end

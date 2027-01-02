%% FORMATFILELINK - Formats a link to a file in the MATLAB Command Window.
%
% Syntax
%   link = ulmo.util.formatFileLink(url)
%   link = ulmo.util.formatFileLink(url, txt)
%
% Input arguments
%   url - Path to the file.
%   txt (optional) - Link label.
%       Default label: File name with extension.
%
% Output arguments
%   link - Character vector containing the HTML link.
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

function urltxt = formatFileLink(url, txt)
arguments (Input)
    url (1, 1) string
    txt (1, 1) string = ""
end

arguments (Output)
    urltxt (1, :) char
end

if txt == ""
    [~, name, ext] = fileparts(url);
    txt = name + ext;
end

urltxt = sprintf('<a href="matlab: fprintf(''%s\\n'');open(''%s'')">%s</a>', url, url, txt);
end

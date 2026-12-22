%% FILEHREF - Generates HTML hyperlink to a file in MATLAB command window.
%
% Last modified
%	2026/12/22, En-Chi Lee (williameclee@gmail.com)

function urltxt = filehref(url, txt)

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

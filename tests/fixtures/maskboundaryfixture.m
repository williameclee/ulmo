function outline = maskboundaryfixture(offset, width)
    % Translates and resizes a rectangle so each positional argument changes the mask.
    arguments (Input)
        offset = 0
        width = 2
    end
    outline = [0 0; width 0; width 2; 0 2] + offset;
end

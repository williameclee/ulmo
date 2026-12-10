%% ISREGION - Checks whether the resolved region file has MATLAB file type 2.
function tf = isRegion(name)
    arguments (Input)
        name {mustBeTextScalar}
    end
    arguments (Output)
        tf (1, 1) logical
    end

    file = which(ulmo.region.regionFuncName(name));
    tf = exist(file, 'file') == 2;
end

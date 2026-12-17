%% WRITE2NC - Writes a netCDF variable using the original dimension defaults.
% If Dimensions is omitted, name the MATLAB axes dim1, dim2, ... even for
% scalars and vectors. Use ulmo.nc.writeVariable for new callers.
%
% See also
%   ulmo.nc.writeVariable
%
% Last modified
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function write2nc(outputPath, varname, var, options)

    arguments (Input)
        outputPath (1, :) char
        varname (1, :) char
        var
        options.Dimensions (1, :) cell = {}
        options.Attributes (1, :) cell = {}
    end

    dimensions = options.Dimensions;
    if isempty(dimensions)
        dimensions = cellstr("dim" + (1:ndims(var)));
    end

    ulmo.nc.writeVariable(outputPath, varname, var, ...
        Dimensions = dimensions, Attributes = options.Attributes);
end

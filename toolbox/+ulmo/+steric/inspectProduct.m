%% ulmo.steric.inspectProduct - Reports the depth coverage and fields of a prepared steric product.
% Reads variable names and sizes from the native MAT file without loading the grids.
%
% Syntax
%   info = ulmo.steric.inspectProduct(product)
%
% Input arguments
%   product - Prepared product identifier accepted by StericProduct.
%
% Input file content
%   The file at ulmo.steric.buildFilePath(product) must contain nonempty
%   lon, lat, dates and stericSl variables. Missing or empty optional grids
%   are unavailable. Grids containing only zeros count as supplied.
%   Each depth split requires full-depth, upper-ocean and deep-ocean grids.
%   If both total steric and halosteric grids are present, their splits must agree.
%
% Output arguments
%   info - Scalar structure with the following fields.
%   info.product - Prepared product identifier.
%   info.path - Native MAT file path.
%   info.fields - Names of all variables in the file, including empty ones.
%   info.nativeDepth - "full-depth" for products that extend to the seafloor
%       or "shallow" for upper-ocean products.
%   info.hasFullDepth - Whether the product covers the water column to the seafloor.
%   info.hasShallowField - Whether an upper-ocean total steric grid is available.
%       For upper-ocean products, stericSl supplies this grid.
%   info.hasDeepField - Whether a deep-ocean total steric grid is available.
%   info.hasDeep - Whether total steric sea level has a complete depth split.
%   info.hasHalosteric - Whether a halosteric grid is available at the native depth.
%       The caller decides whether to apply a halosteric correction.
%
% Errors
%   ULMO:inspectProduct:FileNotFound - The native MAT file is missing.
%   ULMO:inspectProduct:VariableNotFound - A required variable is missing or empty.
%   ULMO:inspectProduct:InvalidSchema - Depth splits are incomplete or incompatible.
%
% Examples
%   products = {'EN4c14', 'SIO'};
%   info = cellfun(@ulmo.steric.inspectProduct, products, 'UniformOutput', false);
%
% See also
%   ulmo.steric.buildFilePath, ulmo.steric.steric2lonlatt,
%   ulmo.steric.steric2gmsl, ulmo.steric.steric2slept
%
% Created by
%   2026/11/04, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/22, En-Chi Lee (williameclee@gmail.com)

function info = inspectProduct(product)

    arguments (Input)
        product (1, 1) StericProduct
    end

    info.product = string(product);
    info.hasFullDepth = product.supportsFullDepth();
    info.nativeDepth = product.nativeDepth();
    info.path = ulmo.steric.buildFilePath(product);

    if ~isfile(info.path)
        error('ULMO:inspectProduct:FileNotFound', 'Missing steric input file: %s', info.path);
    end

    % Inspect variable names and sizes without loading the large grid arrays.
    % Numerical geometry, support and layer closure are checked by ulmo.steric.steric2gmsl.
    metadata = whos('-file', info.path);
    info.fields = {metadata.name}';
    nonempty = {metadata(arrayfun(@(x) all(x.size > 0), metadata)).name};
    required = {'lon', 'lat', 'dates', 'stericSl'};

    if ~all(ismember(required, nonempty))
        missingVars = required(~ismember(required, nonempty));
        error('ULMO:inspectProduct:VariableNotFound', ...
            'Required variables are missing or empty in %s: %s.', ...
            info.path, strjoin(missingVars));
    end

    schema = buildFieldSchema(metadata, info.nativeDepth);

    if schema.incompleteSplit || schema.incompatibleSplits
        error('ULMO:inspectProduct:InvalidSchema', ...
            'Supplied components require complete, compatible full-depth/shallow/deep fields.');
    end

    info.hasShallowField = schema.available(1, 2);
    info.hasDeepField = schema.available(1, 3);
    info.hasDeep = schema.split(1);
    info.hasHalosteric = schema.available(3, schema.depths == info.nativeDepth);
end

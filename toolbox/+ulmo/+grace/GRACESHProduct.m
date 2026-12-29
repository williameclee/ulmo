%% GRACESHPRODUCT - Identifies a GRACE spherical harmonic product.
%
% Syntax
%   product = ulmo.grace.GRACESHProduct({centre, release, degree})
%   folder = product.locateSourceFolder()
%
% Input arguments
%   centre - Centre label.
%   release - Release label.
%   degree - Maximum spherical harmonic degree of the product.
%       Specify the exact catalogue degree, even for a lower analysis degree.
%
% Input files
%   grace_sh_products.csv
%   centre, release, source_degree - Unique product specification.
%       Centre and release matching is case-insensitive.
%   file_pattern - Wildcard pattern for the raw coefficient files.
%   tn13_centre - Centre for the TN-13 degree-1 correction. Missing for RL05.
%
% Properties
%   Centre, Release, Degree, FilePattern, TN13Centre - Canonical catalogue values.
%   FieldType - Filename prefix, "GSM" or "GSU".
%   Id - Product identifier for cache filenames, such as "CSR0660".
%
% Created by
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

classdef (Sealed) GRACESHProduct
    properties (SetAccess = immutable)
        Centre (1, 1) string
        Release (1, 1) string
        Degree (1, 1) double
        FilePattern (1, 1) string
        TN13Centre (1, 1) string
    end

    properties (Dependent, SetAccess = private)
        FieldType
        Id
    end

    methods
        function obj = GRACESHProduct(spec)
            if isa(spec, 'ulmo.grace.GRACESHProduct') && isscalar(spec)
                obj = spec;
                return
            end

            assert(iscell(spec) && isvector(spec) && numel(spec) == 3, ...
                'ULMO:GRACESHProduct:InvalidProduct', ...
                'Specify the GRACE product as {centre, release, source degree}.');
            [centre, release, degree] = spec{:};
            mustBeTextScalar(centre);
            mustBeNonmissing(centre);
            mustBeTextScalar(release);
            mustBeNonmissing(release);
            validateattributes(degree, {'numeric'}, {'scalar', 'real', 'finite', 'integer', 'positive'});

            catalog = readtable(...
                fullfile(fileparts(mfilename('fullpath')), 'grace_sh_products.csv'), ...
                TextType="string");
            match = strcmpi(catalog.centre, centre) & strcmpi(catalog.release, release) ...
                & catalog.source_degree == double(degree);
            assert(any(match), 'ULMO:GRACESHProduct:UnsupportedProduct', ...
                'No GRACE product exists for %s %s at source degree %d.', centre, release, degree);

            obj.Centre = catalog.centre(match);
            obj.Release = catalog.release(match);
            obj.Degree = catalog.source_degree(match);
            obj.FilePattern = catalog.file_pattern(match);
            obj.TN13Centre = catalog.tn13_centre(match);
        end

        function fieldType = get.FieldType(obj)
            fieldType = extractBefore(obj.FilePattern, "-");
        end

        function id = get.Id(obj)
            id = erase(obj.Centre, " ") + extractAfter(obj.Release, "RL") + obj.Degree;
        end

        %% LOCATESOURCEFOLDER - Returns the raw product folder in the current environment.
        function folder = locateSourceFolder(obj)
            folder = fullfile(getGraceFolderPath("raw"), obj.Release, obj.Centre);
        end
    end
end

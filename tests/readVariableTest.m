%% READVARIABLETEST - Checks numeric netCDF decoding and output precision.
%
% Created by
%   2026/12/23, En-Chi Lee (williameclee@gmail.com)

classdef readVariableTest < matlab.unittest.TestCase
    properties
        File
    end

    properties (TestParameter)
        floatType = {'single', 'double'}
        integerType = {'int64', 'uint64'}
        packedType = {'int8', 'uint8', 'int16', 'uint16'}
    end

    methods (TestMethodSetup)

        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.File = fullfile(tmp.Folder, 'variables.nc');
        end

    end

    methods (Test)

        function readsWholeGridsAndSlicesInMatlabOrder(testCase)
            % Each dimension has a different length and each cell has a distinct value.
            path = testCase.File;
            grid = reshape(single(1:60), [3, 5, 4]);
            ulmo.nc.writeVariable(path, 'height', grid, Dimensions = {'lat', 'lon', 'time'});
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'height'), grid);
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'height', [2, 3, 2], [Inf, 2, Inf]), ...
                grid(2:end, 3:4, 2:end));
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'height', [1, 1, 3], [Inf, Inf, 1], ...
                OutputType = "double"), double(grid(:, :, 3)));
        end

        function preservesFloatingPointPrecisionWithFill(testCase, floatType)
            % A finite fill marker in a nested group exercises the stored-value read.
            path = testCase.File;
            name = '/observations/grid/height';
            grid = cast([1, -99, 3; 4, 5, 6], floatType);
            ulmo.nc.writeVariable(path, name, grid, Dimensions = {'lat', 'lon'}, ...
                FillValue = cast(-99, floatType));
            grid(1, 2) = NaN;
            testCase.verifyEqual(ulmo.nc.readVariable(path, name), grid);
            testCase.verifyEqual(ulmo.nc.readVariable(path, name, [1, 2], [Inf, Inf]), grid(:, 2:end));

            ulmo.nc.writeVariable(path, 'height', grid, Dimensions = {'lat', 'lon'}, ...
                FillValue = cast(NaN, floatType));
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'height'), grid);
        end

        function distinguishesAdjacentLargeIntegers(testCase, integerType)
            % The two largest integers coincide when converted to double.
            path = testCase.File;
            upper = intmax(integerType);
            stored = [upper - cast(1, integerType); upper];
            ulmo.nc.writeVariable(path, 'id', stored, Dimensions = {'sample'});
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'id'), stored);

            ulmo.nc.writeVariable(path, 'flag', stored, Dimensions = {'sample'}, FillValue = upper);
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'flag'), [double(stored(1)); NaN]);
        end

        function recognisesFillBeforeScalingAndOffset(testCase)
            % The valid stored value 2 decodes to the fill marker 0.
            path = testCase.File;
            ulmo.nc.writeVariable(path, 'height', int16([0; 2; 6]), Dimensions = {'time'}, ...
                FillValue = int16(0), Attributes = {'scale_factor', single(0.5), 'add_offset', single(-1)});
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'height'), single([NaN; 0; 2]));
        end

        function usesPrecisionOfEitherPackingAttribute(testCase, packedType)
            % Each packing attribute can occur without the other.
            path = testCase.File;
            stored = cast([2; 4], packedType);
            ulmo.nc.writeVariable(path, 'scaled', stored, Dimensions = {'time'}, ...
                Attributes = {'scale_factor', single(0.25)});
            ulmo.nc.writeVariable(path, 'shifted', stored, Dimensions = {'time'}, ...
                Attributes = {'add_offset', single(-1.5)});
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'scaled'), single([0.5; 1]));
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'shifted'), single([0.5; 2.5]));
        end

        function defaultsToDoubleForNonconformingPacking(testCase)
            % Mixed attribute types, integer offsets and wider storage require double.
            path = testCase.File;
            ulmo.nc.writeVariable(path, 'mixed', int16(8), ...
                Attributes = {'scale_factor', single(0.25), 'add_offset', 3});
            ulmo.nc.writeVariable(path, 'shifted', int16(8), Attributes = {'add_offset', int16(3)});
            ulmo.nc.writeVariable(path, 'wide', int32(2^24 + 1), Attributes = {'scale_factor', single(0.5)});
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'mixed'), 5);
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'shifted'), 11);
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'wide'), 2^23 + 0.5);
        end

        function selectsPrecisionAfterDecoding(testCase)
            % Rounding the scale to single before multiplication changes both valid results.
            path = testCase.File;
            ulmo.nc.writeVariable(path, 'height', int16([3; -99; 5]), Dimensions = {'time'}, ...
                FillValue = int16(-99), Attributes = {'scale_factor', 1e-4});
            expected = [3; NaN; 5] .* 1e-4;
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'height'), expected);

            ncwriteatt(path, 'height', 'data_type', 'single');
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'height'), single(expected));
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'height', OutputType = "double"), expected);
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'height', 2, Inf, OutputType = "double"), ...
                expected(2:end));
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'height', 2, Inf), single(expected(2:end)));
        end

        function overridesMetadataForOneReadWithoutFill(testCase)
            % A netCDF string attribute also applies to the native ncread path.
            path = testCase.File;
            ulmo.nc.writeVariable(path, 'depth', single(3.5));
            ncwriteatt(path, 'depth', 'data_type', "double", Datatype = 'string');
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'depth', OutputType = "single"), single(3.5));
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'depth'), 3.5);
        end

        function ignoresUnrecognisedPrecisionMetadata(testCase)
            path = testCase.File;
            ulmo.nc.writeVariable(path, 'id', uint32(42), Attributes = {'data_type', 'unknown'});
            testCase.verifyEqual(ulmo.nc.readVariable(path, 'id'), uint32(42));
        end

        function rejectsInvalidSlicesAndTextVariables(testCase)
            path = testCase.File;
            ulmo.nc.writeVariable(path, 'grid', ones(2, 3), Dimensions = {'lat', 'lon'});
            ulmo.nc.writeVariable(path, 'label', 'abc', Dimensions = {'letter'});
            testCase.verifyError(@() ulmo.nc.readVariable(path, 'label'), 'ULMO:readVariable:InvalidVariable');
            for count = {1, [1, 1.5], [2, Inf]}
                testCase.verifyError(@() ulmo.nc.readVariable(path, 'grid', [2, 1], count{1}), ...
                    'ULMO:readVariable:InvalidSlice');
            end
        end

    end
end

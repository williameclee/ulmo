%% HASHARRAYTEST - Checks reproducible identifiers for real, dense numeric arrays.
%
% Syntax
%   buildHashArray
%   results = runtests("tests/hashArrayTest.m")
%
% Notes
%   The fixed identifiers were computed independently with ppxxh 1.0.0.
%   The reference encodes the class, dimensions and column-ordered elements
%   explicitly in little-endian order. The tests require only MATLAB and the MEX.
%
% Created by
%   2026/12/27, En-Chi Lee (williameclee@gmail.com)

classdef hashArrayTest < matlab.unittest.TestCase

    methods (TestClassSetup)
        function addToolbox(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'toolbox')));
        end
    end

    methods (Test)
        function rectangularReference(testCase)
            % A rectangular matrix with distinct values fixes the element order.
            A = [1, -2, 0.5; -0.25, 4, -8];
            digest = ulmo.util.hashArray(A);
            testCase.verifyClass(digest, 'string');
            testCase.verifySize(digest, [1, 1]);
            testCase.verifyMatches(digest, '^[0-9a-f]{32}$');
            testCase.verifyEqual(digest, "5412b0a74ff7d560551b603374fd6032");
            testCase.verifyEqual(ulmo.util.hashArray(A), digest);
        end

        function numericClasses(testCase)
            % Signed and unsigned rows of the same width have identical data bytes.
            reference = [
                "double", "1c04d5edba359aa50241483e556f6393"
                "single", "942e4ea1e3e8b8b0f607be542dc85512"
                "int8",   "89cb479288c485d3fa8d31fd84304644"
                "uint8",  "23ac443b5a613b69166b0a6dea869a86"
                "int16",  "b8ac9cf232887a23ed79f3ed980c1e00"
                "uint16", "87b154d68bbe1b0df5fa99987271cf04"
                "int32",  "d5c75e28c9f5a8e2579d849183311566"
                "uint32", "c3dc800c0aaf4f9ee5ed0f3d336a5107"
                "int64",  "9cca76a2d9be18db8609c1cffb7b3941"
                "uint64", "4e922a144a90329d36283a47de2b124c"
                ];
            for iClass = 1:size(reference, 1)
                name = reference(iClass, 1);
                testCase.verifyEqual(ulmo.util.hashArray(cast(0:6, name)), reference(iClass, 2), name);
            end

            % These adjacent integers round to the same double.
            largest = intmax('uint64');
            testCase.verifyNotEqual(ulmo.util.hashArray(largest), ulmo.util.hashArray(largest - 1));
        end

        function dimensions(testCase)
            % Keep element bytes fixed while changing shape and dimension count.
            row = 1:12;
            shapes = {row, row.', reshape(row, 3, 4), reshape(row, 4, 3), ...
                reshape(row, 2, 2, 3), reshape(row, 1, 2, 1, 6)};
            digests = strings(size(shapes));
            for iShape = 1:numel(shapes)
                digests(iShape) = ulmo.util.hashArray(shapes{iShape});
            end
            testCase.verifyEqual(numel(unique(digests)), numel(shapes));
            testCase.verifyEqual(ulmo.util.hashArray(reshape(row, 3, 4, 1)), digests(3));
        end

        function emptyArrays(testCase)
            % Empty arrays still include their class and all dimension lengths.
            testCase.verifyEqual(ulmo.util.hashArray([]), "62608bc7b5ec32c6d9c494876f0be0a8");
            testCase.verifyNotEqual(ulmo.util.hashArray(zeros(0, 3)), ulmo.util.hashArray(zeros(3, 0)));
            testCase.verifyNotEqual(ulmo.util.hashArray(zeros(2, 0, 3)), ...
                ulmo.util.hashArray(zeros(2, 0, 3, 'single')));
            % Exercise a dimension larger than uint32 without allocating the data.
            testCase.verifyEqual(ulmo.util.hashArray(reshape([], 0, 2^32 + 1)), ...
                "2db791dd3415cd2988b68289a357e8be");
        end

        function coefficientChanges(testCase)
            A = reshape(1:12, 3, 4);
            original = ulmo.util.hashArray(A);
            changed = A;
            changed(2, 3) = changed(2, 3) + eps(changed(2, 3));
            testCase.verifyNotEqual(ulmo.util.hashArray(changed), original);
            reversed = A;
            reversed(:, 2) = -reversed(:, 2);
            testCase.verifyNotEqual(ulmo.util.hashArray(reversed), original);
            testCase.verifyNotEqual(ulmo.util.hashArray(A(:, [2, 1, 3, 4])), original);
        end

        function floatingPointBits(testCase)
            % Change only the zero sign bit or one quiet NaN payload bit.
            for name = ["single", "double"]
                if name == "single"
                    quiet = 0x7FC00000u32;
                else
                    quiet = 0x7FF8000000000000u64;
                end
                testCase.verifyNotEqual(ulmo.util.hashArray(cast(0, name)), ...
                    ulmo.util.hashArray(cast(-0.0, name)));
                testCase.verifyNotEqual(ulmo.util.hashArray(cast(Inf, name)), ...
                    ulmo.util.hashArray(cast(-Inf, name)));
                testCase.verifyNotEqual(ulmo.util.hashArray(typecast(quiet, name)), ...
                    ulmo.util.hashArray(typecast(quiet + 1, name)));

                % Compare the input bits after hashing, including both NaN payloads.
                values = typecast([quiet, quiet + 1], name);
                ulmo.util.hashArray(values);
                testCase.verifyEqual(typecast(values, class(quiet)), [quiet, quiet + 1]);
            end
        end

        function byteRows(testCase)
            % A pair of hexadecimal identifiers forms a 64-byte ASCII row.
            first = ulmo.util.hashArray([1, -2, 0.5; -0.25, 4, -8]);
            second = ulmo.util.hashArray([1; 0.75; 0.5]);
            row = uint8(char(first + second));
            testCase.verifyEqual(ulmo.util.hashArray(row), "3cdf042b190ec17d3df7f8e21871ecb8");
            testCase.verifyNotEqual(ulmo.util.hashArray(row), ulmo.util.hashArray(uint8(char(second + first))));

            % Include all byte values and a partial final block.
            bytes = uint8(mod(0:65536, 256));
            testCase.verifyEqual(ulmo.util.hashArray(bytes), "cfb08fd76e8ac6737f32dd67818fa299");
        end

        function invalidArrays(testCase)
            inputs = {1 + 1i, single(2 + 3i), sparse(eye(2)), sparse([]), ...
                true, false(0, 3), 'x', "x", {1}, struct(), @sin, datetime(2026, 1, 1)};
            for iInput = 1:numel(inputs)
                testCase.verifyError(@() ulmo.util.hashArray(inputs{iInput}), ...
                    'ULMO:hashArray:InvalidArray', class(inputs{iInput}));
            end
        end

        function argumentCounts(testCase)
            identifier = 'ULMO:hashArray:Arguments';
            testCase.verifyError(@() ulmo.util.hashArray(), identifier);
            testCase.verifyError(@() ulmo.util.hashArray(1, 2), identifier);
            testCase.verifyError(@requestTwoOutputs, identifier);
        end

        function missingBinary(testCase)
            % Isolate the diagnostic without removing or replacing the installed MEX.
            root = fileparts(fileparts(mfilename('fullpath')));
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            copyfile(fullfile(root, 'toolbox', '+ulmo', '+util', 'hashArray.m'), folder.Folder);
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
            testCase.verifyError(@() hashArray(1), 'ULMO:hashArray:MissingMex');
        end
    end
end

function requestTwoOutputs()
[~, ~] = ulmo.util.hashArray(1);
end

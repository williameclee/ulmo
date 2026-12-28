%% GRACEEPOCHSTEST - Checks product discovery, gap flags and optional reference data.
% Small GRCOF2 fixtures exercise actual parsing without production data.
% Existing one/two-output calls must not require reference header metadata.
%
% Created by
%   2026/11/12, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

classdef graceepochsTest < matlab.unittest.TestCase

    properties
        Folder
        Windows = [datetime(2003, 1, 1), datetime(2003, 2, 1); ...
            datetime(2003, 3, 1), datetime(2003, 4, 1)]
    end

    properties (TestParameter)
        product = { ...
            {'CSR', 'RL05', 60}, {'GFZ', 'RL05', 90}, {'JPL', 'RL05', 90}, ...
            {'CSR', 'RL06', 60}, {'CSR', 'RL06', 96}, ...
            {'GFZ', 'RL06', 60}, {'GFZ', 'RL06', 96}, ...
            {'JPL', 'RL06', 60}, {'JPL', 'RL06', 96}, ...
            {'CSR mascon', 'RL06', 720}}
        invalidRecords = struct( ...
            'missing', "# No coefficient records", ...
            'incomplete', ["GRCOF2 0 0 1 0 0 0 20030101.0000"; ...
            "GRCOF2 1 0 0 0 0 0 20030101.0000 20030201.0000 0"])
        invalidEnd = struct('equal', datetime(2003, 3, 1), 'reversed', datetime(2003, 2, 28))
    end

    methods (TestMethodSetup)
        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root, IncludingSubfolders = true));
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.Folder = fixture.Folder;
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', testCase.Folder));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'GRACEDATA', fullfile(testCase.Folder, 'GRACE')));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'ORIGINALGRACEDATA', fullfile(testCase.Folder, 'source')));
        end
    end

    methods (Test)
        function discoversProductsAndPreservesActualWindows(testCase, product)
            % Resolve aliases outside the checkout and retain the exact source degree.
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            request = {lower(string(product{1})); string(product{2}); uint16(product{3})};
            resolved = testCase.verifyWarningFree(@() resolveGraceSHProduct(request));
            testCase.verifyEqual(resolved, product);
            testCase.writeFiles(product, testCase.Windows, [6378136.3; 6378136.3], ...
                getenv('ORIGINALGRACEDATA'), true);
            [epochs, synthetic, radius] = ulmo.grace.graceepochs(product);
            [expected, expectedSynthetic] = fillgraceepochs(testCase.Windows);
            testCase.verifyEqual(epochs, expected);
            testCase.verifyEqual(synthetic, expectedSynthetic);
            testCase.verifyEqual(epochs(~synthetic, :), testCase.Windows);
            testCase.verifyEqual(sum(synthetic), 1);
            testCase.verifyEqual(radius, 6378136.3);
        end

        function observedEpochsMatchFilteredSchedule(testCase)
            % File order differs from midpoint order. Include exact midpoint limits.
            spec = {'CSR', 'RL06', 60};
            testCase.writeFiles(spec, flipud(testCase.Windows), [6378136.3; 6378136.3], ...
                getenv('ORIGINALGRACEDATA'), true);
            midpoints = mean(testCase.Windows, 2);
            gap = [datetime(2003, 2, 1), datetime(2003, 2, 28)];
            last = [gap(1); midpoints(2)];
            ranges = {[], [midpoints(1), gap(2)], last, datenum(last), gap, datenum(gap)}; %#ok<DATNM>
            for iRange = 1:numel(ranges)
                range = ranges{iRange};
                [filled, flags] = ulmo.grace.graceepochs(spec, range);
                expected = filled(~flags, :);
                [epochs, synthetic, radius] = ulmo.grace.graceepochs(spec, range, FillGaps=false);
                testCase.verifyEqual(epochs, expected);
                testCase.verifyEqual(synthetic, false(size(expected, 1), 1));
                testCase.verifyEqual(radius, 6378136.3);
            end
        end

        function rejectsMissingOrIncompleteFirstRecord(testCase, invalidRecords)
            % A later complete record cannot supply a missing first end time.
            folder = fullfile(getenv('ORIGINALGRACEDATA'), 'RL06', 'CSR');
            mkdir(folder);
            writelines(invalidRecords, fullfile(folder, 'GSM-2_january_BA01_0600'));
            testCase.verifyError(@() ulmo.grace.graceepochs(), 'ULMO:readGraceEpochs:InvalidFormat');
        end

        function rejectsNonpositiveEpochWidths(testCase, invalidEnd)
            % Validate the second epoch even when the first epoch is valid.
            windows = testCase.Windows;
            windows(2, 2) = invalidEnd;
            testCase.writeFiles({'CSR', 'RL06', 60}, windows, [0; 0], getenv('ORIGINALGRACEDATA'), false);
            testCase.verifyError(@() ulmo.grace.graceepochs(), 'ULMO:mustBeTimeBounds:InvalidTimeBounds');
        end

        function readsPastLongHeader(testCase)
            % Put the radius and first coefficient beyond 16 KiB of header text.
            folder = fullfile(getenv('ORIGINALGRACEDATA'), 'RL06', 'CSR');
            mkdir(folder);
            header = ["header:"; repmat("# Additional metadata", 1000, 1); ...
                "  mean_equator_radius:"; "    value: 6378136.3"];
            record = "GRCOF2 0 0 1 0 0 0 20030101.0000 20030201.0000 0";
            writelines([header; record], fullfile(folder, 'GSM-2_january_BA01_0600'));

            [epochs, synthetic, radius] = ulmo.grace.graceepochs();
            testCase.verifyEqual(epochs, testCase.Windows(1, :));
            testCase.verifyFalse(synthetic);
            testCase.verifyEqual(radius, 6378136.3);
        end

        function oldOutputFormsDoNotReadReferenceHeaders(testCase)
            spec = {'CSR', 'RL06', 60};
            testCase.writeFiles(spec, testCase.Windows, [0; 0], getenv('ORIGINALGRACEDATA'), false);
            expected = fillgraceepochs(testCase.Windows);
            testCase.verifyEqual(ulmo.grace.graceepochs(spec), expected);
            [epochs, synthetic] = ulmo.grace.graceepochs(spec);
            testCase.verifyEqual(epochs, expected);
            testCase.verifyEqual(epochs(~synthetic, :), testCase.Windows);
            testCase.verifyError(@() readreference(spec), 'ULMO:parseGraceHeader:InvalidHeader');
        end

        function radiusCheckIsOptionalAndIncludesTheFullRecord(testCase)
            spec = {'CSR', 'RL06', 60};
            testCase.writeFiles(spec, testCase.Windows, [6378136.3; 6378137.3], ...
                getenv('ORIGINALGRACEDATA'), true);
            expected = fillgraceepochs(testCase.Windows);
            [epochs, ~] = ulmo.grace.graceepochs(spec);
            testCase.verifyEqual(epochs, expected);
            testCase.verifyError(@() readreference(spec), 'ULMO:Epochs:Reference');
            testCase.verifyError(@() readreference(spec, ...
                [datetime(2003, 1, 1), datetime(2003, 2, 1)]), 'ULMO:Epochs:Reference');
        end

        function rangeKeepsSyntheticWindowsAndRadius(testCase)
            spec = {'CSR', 'RL06', 60};
            testCase.writeFiles(spec, testCase.Windows, [6378136.3; 6378136.3], ...
                getenv('ORIGINALGRACEDATA'), true);
            range = [datetime(2003, 2, 1), datetime(2003, 2, 28)];
            [epochs, synthetic, radius] = ulmo.grace.graceepochs(spec, datenum(range)); %#ok<DATNM>
            testCase.verifyEqual(epochs, [datetime(2003, 2, 1), datetime(2003, 3, 1)]);
            testCase.verifyTrue(synthetic);
            testCase.verifyEqual(radius, 6378136.3);
        end

        function aliasesAndFixedProductDegreesFollowTheLoader(testCase)
            % Centre aliases and fixed source degrees follow the shared resolver.
            warningId = 'ULMO:grace2plmt:InvalidLdata';
            testCase.writeFiles({'CSR', 'RL05', 60}, testCase.Windows, [1; 1], ...
                getenv('ORIGINALGRACEDATA'), true);
            testCase.writeFiles({'CSR mascon', 'RL06', 720}, testCase.Windows, [1; 1], ...
                getenv('ORIGINALGRACEDATA'), true);
            for spec = {{'csr', 'RL05', 96}, {'csr mascon', 'RL06', 60}, {'csr m', 'RL06', 60}}
                epochs = testCase.verifyWarning(@() ulmo.grace.graceepochs(spec{1}), warningId);
                testCase.verifyEqual(epochs, fillgraceepochs(testCase.Windows));
            end
            for centre = ["GFZ", "JPL"]
                request = {lower(extractBefore(centre, 3)), "RL05", 60};
                resolved = testCase.verifyWarning(@() resolveGraceSHProduct(request), warningId);
                testCase.verifyEqual(resolved, {char(centre), 'RL05', 90});
            end
        end

        function rejectsNoncanonicalReleases(testCase)
            % Apply the same release validation as grace2plmt.
            testCase.verifyError(@() ulmo.grace.graceepochs({'CSR', 5, 60}), ...
                'MATLAB:validators:mustBeTextScalar');
            testCase.verifyError(@() ulmo.grace.graceepochs({'CSR', 'rl06', 60}), ...
                'ULMO:resolveGraceSHProduct:UnsupportedProduct');
        end

        function rootsUseTheExistingPriority(testCase)
            spec = {'CSR', 'RL06', 60};
            roots = {getenv('ORIGINALGRACEDATA'), fullfile(getenv('GRACEDATA'), 'raw'), ...
                fullfile(getenv('IFILES'), 'GRACE', 'raw')};
            % Give GRACEDATA a separate root to distinguish both fallbacks.
            setenv('GRACEDATA', fullfile(testCase.Folder, 'alternate'));
            roots{2} = fullfile(getenv('GRACEDATA'), 'raw');

            for iRoot = 1:3
                testCase.writeFiles(spec, testCase.Windows, [iRoot; iRoot], roots{iRoot}, true);
            end

            [~, ~, radius] = ulmo.grace.graceepochs(spec);
            testCase.verifyEqual(radius, 1);
            setenv('ORIGINALGRACEDATA', '');
            [~, ~, radius] = ulmo.grace.graceepochs(spec);
            testCase.verifyEqual(radius, 2);
            setenv('GRACEDATA', '');
            [~, ~, radius] = ulmo.grace.graceepochs(spec);
            testCase.verifyEqual(radius, 3);
        end

        function missingAndUnsupportedProductsFailClearly(testCase)
            testCase.verifyError(@() ulmo.grace.graceepochs({'CSR', 'RL06', 60}), 'ULMO:Epochs:MissingReference');

            for spec = {{'CSR', 'RL04', 60}, {'CSR', 'RL06', 90}, {'CSR mascon', 'RL05', 720}}
                testCase.verifyError(@() ulmo.grace.graceepochs(spec{1}), ...
                    'ULMO:resolveGraceSHProduct:UnsupportedProduct');
            end
        end

        function multipleSolutionsInOneMonthArePreserved(testCase)
            spec = {'CSR', 'RL06', 60};
            windows = [datetime(2003, 1, 1), datetime(2003, 1, 20); ...
                datetime(2003, 1, 15), datetime(2003, 2, 1); testCase.Windows(2, :)];
            testCase.writeFiles(spec, windows, [1; 1; 1], getenv('ORIGINALGRACEDATA'), true);
            [epochs, synthetic] = ulmo.grace.graceepochs(spec);
            testCase.verifyEqual(epochs(~synthetic, :), windows);
        end
    end

    methods
        function writeFiles(~, spec, windows, radii, root, header)
            folder = fullfile(root, spec{2}, spec{1});
            mkdir(folder);

            for iDate = 1:size(windows, 1)
                dateTag = sprintf('2003%03d-2003%03d', iDate * 30, iDate * 30 + 29);

                if strcmp(spec{1}, 'CSR mascon')
                    name = ['GSU-2_', dateTag, '_B---_0603'];
                elseif strcmp(spec{2}, 'RL06')
                    if spec{3} == 60, bandwidth = 'BA01'; else, bandwidth = 'BB01'; end
                    name = ['GSM-2_', dateTag, '_', bandwidth, '_0600'];
                else
                    switch spec{1}
                        case 'CSR', suffix = 'UTCSR_0060_0005';
                        case 'GFZ', suffix = 'EIGEN_G---_005a';
                        case 'JPL', suffix = 'JPLEM_0000_0005';
                    end

                    name = ['GSM-2_', dateTag, '_TEST_', suffix];
                end

                fid = fopen(fullfile(folder, name), 'w');
                cleanup = onCleanup(@() fclose(fid));
                if header, fprintf(fid, 'EARTH 3.986004415e14 %.9f\n', radii(iDate)); end
                fprintf(fid, 'GRCOF2 0 0 0 0 0 0 %s %s 0\n', ...
                    string(windows(iDate, 1), 'yyyyMMdd.HHmm'), string(windows(iDate, 2), 'yyyyMMdd.HHmm'));
                clear cleanup
            end
        end
    end
end

function radius = readreference(spec, range)
arguments (Input)
    spec
    range = []
end

[~, ~, radius] = ulmo.grace.graceepochs(spec, range);
end

%% MUSTBEREGIONSPECTEST - Checks region inputs for masks, GRACE projections and trends.
classdef mustBeRegionSpecTest < matlab.unittest.TestCase

    properties (TestParameter)
        namedForm = {'name', 'object', 'bufferCell', 'constructorCell'}
    end

    methods (TestClassSetup)
        function addLegacyPath(t)
            root = fileparts(fileparts(mfilename('fullpath')));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'legacy')));
        end
    end

    methods (Test)
        function sharedDefaults(t)
            ulmo.region.mustBeRegionSpec('greenland');
            ulmo.region.mustBeRegionSpec("ulmo.region.gulf");
            ulmo.region.mustBeRegionSpec(ulmo.GeoRegion('greenland'));
            for spec = {30, [0 0; 1 0; 0 1], polyshape(), {'greenland', 1}}
                t.verifyError(@() ulmo.region.mustBeRegionSpec(spec{1}), ...
                    'ULMO:mustBeRegionSpec:InvalidRegionSpec');
            end
            t.verifyError(@() ulmo.region.mustBeRegionSpec("missingregionfixture"), ...
                'ULMO:mustBeRegionSpec:UnknownRegion');
        end

        function rejectedInputs(t)
            product = {'JPL', 'RL05', 90};
            invalid = 'ULMO:mustBeRegionSpec:InvalidRegionSpec';
            unknown = 'ULMO:mustBeRegionSpec:UnknownRegion';
            name = "missingregionfixture";
            t.verifyError(@() ulmo.region.regionmask(name, 0, 0), unknown);
            t.verifyError(@() grace2slept_new(product, name), unknown);
            t.verifyError(@() grace2trend(name), unknown);
            t.verifyError(@() ulmo.region.regionmask({name, 1}, 0, 0), unknown);
            for spec = {{}, {30}, {'greenland', 1, 2, 3}, ...
                    {'greenland', 'Buffer', 1}, {'greenland', 1, 'bad'}}
                t.verifyError(@() ulmo.region.regionmask(spec{1}, 0, 0), invalid);
            end
            t.verifyError(@() ulmo.region.regionmask(30, 0, 0), invalid);
            t.verifyError(@() grace2slept_new(product, polyshape()), invalid);
            for spec = {polyshape(), 30, [0 0; 1 0; 0 1]}
                t.verifyError(@() grace2trend(spec{1}), invalid);
            end
            t.verifyError(@() grace2slept_new(product, {name, 1}), unknown);
            t.verifyError(@() grace2trend({30, 1}), invalid);
        end

        function maskBoundaryCells(t)
            % Each cell must reproduce the direct call and its existing cache name.
            root = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('IFILES', root));
            fixtures = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fixtures));
            argumentsList = {{}, {3}, {3, 4}};
            identifiers = ["maskboundaryfixture", "maskboundaryfixture_3", "maskboundaryfixture_3_4"];
            grid = 0:8;
            for iCall = 1:numel(argumentsList)
                args = argumentsList{iCall};
                expected = ulmo.region.regionmask(maskboundaryfixture(args{:}), grid, grid, SaveData=false, BeQuiet=true);
                actual = ulmo.region.regionmask([{'maskboundaryfixture'}, args], grid, grid, BeQuiet=true);
                t.verifyEqual(actual, expected);
                file = fullfile(root, 'REGIONMASK', "REGIONMASK-" + identifiers(iCall) + "-H1-Box0_8_0_8.mat");
                t.assertTrue(isfile(file));
                saved = load(file, 'mask');
                t.verifyEqual(saved.mask, expected);
            end

            % A numeric vector is one boundary argument and has no scalar cache name.
            outline = maskboundaryfixture([1 3]);
            expected = ulmo.region.regionmask(outline, grid, grid, SaveData=false, BeQuiet=true);
            actual = ulmo.region.regionmask({'maskboundaryfixture', [1 3]}, grid, grid, BeQuiet=true);
            t.verifyEqual(actual, expected);
            t.verifyNumElements(dir(fullfile(root, 'REGIONMASK', '*.mat')), 3);
        end

        function maskOutlineAndPolyshape(t)
            outline = [10 0; 20 0; 20 10; 10 10];
            for spec = {outline, polyshape(outline)}
                mask = ulmo.region.regionmask(spec{1}, [15 25], [5 15], SaveData=false, BeQuiet=true);
                t.verifyEqual(mask, logical([1 0; 0 0]));
            end
        end

        function namedGraceInputs(t, namedForm)
            % Both readers must find the records seeded for the explicit region.
            switch namedForm
                case 'name'
                    region = ulmo.GeoRegion('greenland');
                    spec = "greenland";
                case 'object'
                    region = ulmo.GeoRegion('greenland', Buffer=1);
                    spec = region;
                case 'bufferCell'
                    region = ulmo.GeoRegion('greenland', Buffer=1);
                    spec = {'greenland', 1};
                case 'constructorCell'
                    region = ulmo.GeoRegion('greenland', Upscale=1, Buffer=2);
                    spec = {'greenland', 'Upscale', 1, 'Buffer', 2};
            end

            root = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            for name = ["GRACE", "IFILES"]
                t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture(name, root));
            end
            projectionFolder = fullfile(root, 'SlepianExpansions');
            mkdir(projectionFolder);
            dates = datetime(2005, [1; 2], 15);
            slept = [5; 7];
            stdSlept = [1; 2];
            filename = sprintf('grace2slept-JPL0590-%s-3-1-GRAV.mat', region.Id);
            save(fullfile(projectionFolder, filename), 'slept', 'stdSlept', 'dates');
            product = {'JPL', 'RL05', 90};
            [values, ~, ~, resolved] = grace2slept_new(product, spec, 3, ...
                Truncation=1, Unit="GRAV", SaveData=false, BeQuiet=true);
            t.verifyEqual(values, slept);
            t.verifyEqual(resolved, region);
            t.verifyEqual(resolved.Id, region.Id);

            if strcmp(namedForm, 'bufferCell')
                [~, ~, ~, fromOptions] = grace2slept_new(product, 'greenland', 3, ...
                    MoreRegionSpecs={'Buffer', 1}, Truncation=1, Unit="GRAV", SaveData=false, BeQuiet=true);
                t.verifyEqual(fromOptions, region);
            end

            trendFolder = fullfile(root, 'GRACE2TREND');
            mkdir(trendFolder);
            G2T = struct('Region', region, 'L', 3, 'TimeRange', dates, ...
                'Product', ulmo.grace.GRACESHProduct(product), 'Corrections', {{false, false, "none"}}, ...
                'Date', dates, 'Total', [31; 41], 'TotalError', 0, 'TotalFit', [], ...
                'FitParams', [], 'FitParamErrors', []);
            save(fullfile(trendFolder, 'grace2trend-greenland.mat'), 'G2T');
            [~, total] = grace2trend(spec, 3, dates, 1, product, ...
                GIACorrection=false, Normalisation=false, SaveData=false);
            t.verifyEqual(total, G2T.Total);
        end

        function numericProjectionInputs(t)
            % The projection cache uses the radius or the hash of the original outline.
            root = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('GRACE', root));
            folder = fullfile(root, 'SlepianExpansions');
            mkdir(folder);
            outline = [10 0; 20 0; 20 10; 10 10];
            inputs = {30, outline};
            ids = ["CAP-30", string(hash(outline, 'sha1'))];
            dates = datetime(2005, [1; 2], 15);
            stdSlept = [1; 2];
            for iSpec = 1:numel(inputs)
                slept = [3; 9] * iSpec;
                filename = "grace2slept-JPL0590-" + ids(iSpec) + "-3-1-GRAV.mat";
                save(fullfile(folder, filename), 'slept', 'stdSlept', 'dates');
                [values, ~, ~, region] = grace2slept_new({'JPL', 'RL05', 90}, inputs{iSpec}, 3, ...
                    Truncation=1, Unit="GRAV", SaveData=false, BeQuiet=true);
                t.verifyEqual(values, slept);
                t.verifyEqual(region, inputs{iSpec});
            end
        end

        function numericShannonTruncation(t)
            % Four degrees (1 to 4) give 24 modes. A 60-degree cap takes six.
            root = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            t.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture('GRACE', root));
            folder = fullfile(root, 'SlepianExpansions');
            mkdir(folder);
            % The small polygon occupies less than one mode at these degrees.
            outline = [10 0; 20 0; 20 10; 10 10; 10 0];
            inputs = {60, outline};
            ids = ["CAP-60", string(hash(outline, 'sha1'))];
            counts = [6, 1];
            dates = datetime(2005, 1, 15);
            for iRegion = 1:2
                slept = 1:counts(iRegion);
                stdSlept = ones(size(slept));
                filename = sprintf('grace2slept-JPL0590-%s-1-4-%d-GRAV.mat', ids(iRegion), counts(iRegion));
                save(fullfile(folder, filename), 'slept', 'stdSlept', 'dates');
                actual = grace2slept_new({'JPL', 'RL05', 90}, inputs{iRegion}, [1 4], ...
                    Truncation="N", Unit="GRAV", SaveData=false, BeQuiet=true);
                t.verifyEqual(actual, slept);
            end
        end

        function defaultUpscale(t)
            % Constructor options take precedence over the calling routine's default.
            name = "greenland";
            buffered = ulmo.GeoRegion(name, Upscale=3, Buffer=1);
            t.verifyEqual(ulmo.region.resolveRegionSpec({name, 1}, DefaultUpscale=3), buffered);
            explicit = ulmo.GeoRegion(name, Upscale=4, Buffer=1);
            t.verifyEqual(ulmo.region.resolveRegionSpec({name, 4, 1}, DefaultUpscale=3), explicit);
            t.verifyEqual(ulmo.region.resolveRegionSpec({name, 1}, 'Upscale', 4, DefaultUpscale=3), explicit);
            t.verifyEqual(ulmo.region.resolveRegionSpec(explicit, DefaultUpscale=3), explicit);
        end

        function extraConstructorOptions(t)
            region = ulmo.GeoRegion('greenland', Buffer=1, NearBy=true);
            t.verifyEqual(ulmo.region.resolveRegionSpec({'greenland', 1}, 'NearBy', true), region);
            t.verifyEqual(ulmo.region.resolveRegionSpec("greenland", 'Buffer', 1, 'NearBy', true), region);
        end
    end
end

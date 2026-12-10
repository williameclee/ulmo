%% GEOREGIONTEST - Checks scalar and array construction of geographical regions.
classdef GeoRegionTest < matlab.unittest.TestCase

    properties (TestParameter)
        columnInput = {false, true}
        reverseOrder = {false, true}
    end

    methods (Test)

        function constructorAliases(testCase)
            expected = ulmo.region.GeoRegion("gulf");
            for region = [expected, ulmo.GeoRegion("gulf"), GeoDomain("gulf")]
                testCase.verifyEqual(class(region), 'ulmo.region.GeoRegion');
                testCase.verifyEqual(region, expected);
                testCase.verifyTrue(isa(region, 'ulmo.GeoRegion'));
                testCase.verifyTrue(isa(region, 'GeoDomain'));
                testCase.verifyEqual(typedRegionName(region), "gulf");
            end
            testCase.verifyEqual(ulmo.GeoRegion(''), ulmo.region.GeoRegion());
            testCase.verifySize(ulmo.GeoRegion.empty(0, 2), [0, 2]);
        end

        function oceansUsesOrdinaryDefaults(testCase)
            domain = ulmo.GeoRegion('oceans');

            testCase.verifyEqual(domain.Name, "oceans");
            testCase.verifyEqual(domain.Upscale, 0);
            testCase.verifyEqual(domain.Buffer, 0);
            testCase.verifyEqual(domain.Latlim, [-90, 90]);
            testCase.verifyEmpty(domain.MoreBuffers);
            testCase.verifyFalse(domain.NearBy);
        end

        function indianUsesDomainSpecificDefaults(testCase)
            domain = ulmo.GeoRegion('indian', 'DefaultParams', true);

            testCase.verifyEqual(domain.Name, "indian");
            testCase.verifyEqual(domain.Upscale, 0);
            testCase.verifyEqual(domain.Buffer, 0);
            testCase.verifyEqual(domain.Latlim, [-60, 60]);
            testCase.verifyEqual(domain.MoreBuffers, {'earthquakes', 10});
            testCase.verifyFalse(domain.NearBy);
        end

        function customOptionsRetainBuffersAndNormaliseUnsupportedValues(testCase)
            domain = testCase.verifyWarning(@() ulmo.GeoRegion('invaliddomain', ...
                'Upscale', -1, 'Buffer', 1, 'Latlim', [-30, 30], ...
                'MoreBuffers', {'earthquakes', 10}, 'NearBy', true), ...
                ["ULMO:GeoRegion:regionNotFound", "ULMO:GeoRegion:invalidUpscaleValue", ...
                 "ULMO:GeoRegion:unsupportedNearBy"]);

            testCase.verifyEqual(domain.Name, "invaliddomain");
            testCase.verifyEqual(domain.Upscale, 0);
            testCase.verifyEqual(domain.Buffer, 1);
            testCase.verifyEqual(domain.Latlim, [-30, 30]);
            testCase.verifyEqual(domain.MoreBuffers, {'earthquakes', 10});
            testCase.verifyFalse(domain.NearBy);
        end

        function unsupportedRotateBackWarns(testCase)
            fixtures = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fixtures));
            region = ulmo.GeoRegion("xyzs2slepregionfixture");
            outline = testCase.verifyWarning(@() region.Lonlat(RotateBack = true), ...
                'ULMO:GeoRegion:unsupportedRotateBack');
            testCase.verifyEqual(outline, region.Lonlat());
        end

        function multipleNamesApplyDefaultsToEachDomain(testCase)
            domains = ulmo.GeoRegion(["oceans", "indian"], 'DefaultParams', true);

            testCase.assertNumElements(domains, 2);
            testCase.verifyEqual([domains.Name], ["oceans", "indian"]);
            testCase.verifyEqual([domains.Upscale], [0, 0]);
            testCase.verifyEqual([domains.Buffer], [0, 0]);
            testCase.verifyEqual(vertcat(domains.Latlim), [-90, 90; -60, 60]);
            testCase.verifyEqual(domains(1).MoreBuffers, {'earthquakes', 10});
            testCase.verifyEqual(domains(2).MoreBuffers, {'earthquakes', 10});
            testCase.verifyEqual([domains.NearBy], [false, false]);
        end

        function arraysPreserveAdditionalBuffers(testCase)
            names = ["gulf", "indian"];
            buffers = {'earthquakes', 5};
            regions = ulmo.GeoRegion(names, MoreBuffers = buffers);
            testCase.verifyEqual({regions.MoreBuffers}, {buffers, buffers});
            regions = ulmo.GeoRegion(names, MoreBuffers = {{}, buffers});
            testCase.verifyEqual({regions.MoreBuffers}, {{}, buffers});
            regions = ulmo.GeoRegion(names, MoreBuffers = 'default');
            testCase.verifyEqual({regions.MoreBuffers}, {{}, {'earthquakes', 10}});
        end

        function bufferVectorRepeatsScalarDomain(testCase)
            widths = 1:6;
            domains = ulmo.GeoRegion("oceans", 'DefaultParams', true, 'Buffer', widths);

            testCase.verifyEqual([domains.Name], repmat("oceans", size(widths)));
            testCase.verifyEqual([domains.Upscale], zeros(size(widths)));
            testCase.verifyEqual([domains.Buffer], widths);
        end

        function mixedDefaultsPreserveRegionIds(testCase, columnInput, reverseOrder)
            % The Indian Ocean retains its explicit buffer in either array position.
            names = ["gulf", "indian"];
            buffers = {'default', {'earthquakes', 5}};
            if reverseOrder
                names = flip(names);
                buffers = flip(buffers);
            end
            if columnInput
                names = names.';
                buffers = buffers.';
            end
            regions = ulmo.GeoRegion(names, MoreBuffers = buffers);
            testCase.verifyEqual([regions.Name], reshape(names, 1, []));
            gulf = regions(names == "gulf");
            indian = regions(names == "indian");
            testCase.verifyEmpty(gulf.MoreBuffers);
            testCase.verifyEqual(gulf.Id, 'Gulf');
            testCase.verifyEqual(indian.MoreBuffers, {'earthquakes', 5});
            testCase.verifyEqual(indian.Id, 'Indian0-0_Eqs5-60');
        end

        function sharedBufferPairsApplyToEachRegion(testCase)
            % Both regions use the full shared list, sorted by boundary name.
            shared = {'greenland', 2, 'earthquakes', 5};
            regions = ulmo.GeoRegion(["gulf", "indian"], MoreBuffers = shared);
            sorted = {'earthquakes', 5, 'greenland', 2};
            testCase.verifyEqual({regions.MoreBuffers}, {sorted, sorted});
        end

        function bufferSpecificationsExpandScalarRegion(testCase)
            % Each specification creates a separate Indian Ocean region.
            buffers = {"default", {}, {"earthquakes", 5}};
            regions = ulmo.GeoRegion("indian", MoreBuffers = buffers);
            testCase.verifyEqual({regions.MoreBuffers}, {{'earthquakes', 10}, {}, {'earthquakes', 5}});
            testCase.verifyEqual(regions(2).Id, 'Indian0-0-60');
        end

        function invalidBufferSpecifications(testCase)
            names = ["gulf", "indian"];
            invalid = {{'default', 5, {'earthquakes', 2}}, ...
                {{'earthquakes', [2, 5]}, 'default'}};
            for iSpec = 1:numel(invalid)
                testCase.verifyError(@() ulmo.GeoRegion(names, MoreBuffers = invalid{iSpec}), ...
                    'ULMO:GeoRegion:InvalidMoreBuffers');
            end
            testCase.verifyError(@() ulmo.GeoRegion(names, MoreBuffers = ...
                {'default', {'earthquakes', 5}, {}}), 'ULMO:GeoRegion:IncompatibleArraySizes');
        end

    end

end

function name = typedRegionName(region)
    arguments (Input)
        region (1, 1) ulmo.GeoRegion
    end
    name = region.Name;
end

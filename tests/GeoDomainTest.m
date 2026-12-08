%% GEODOMAINTEST - Checks scalar and array construction of geographic domains.
classdef GeoDomainTest < matlab.unittest.TestCase

    methods (Test)

        function oceansUsesOrdinaryDefaults(testCase)
            domain = GeoDomain('oceans');

            testCase.verifyEqual(domain.Domain, "oceans");
            testCase.verifyEqual(domain.Upscale, 0);
            testCase.verifyEqual(domain.Buffer, 0);
            testCase.verifyEqual(domain.Latlim, [-90, 90]);
            testCase.verifyEmpty(domain.MoreBuffers);
            testCase.verifyFalse(domain.NearBy);
        end

        function indianUsesDomainSpecificDefaults(testCase)
            domain = GeoDomain('indian', 'DefaultParams', true);

            testCase.verifyEqual(domain.Domain, "indian");
            testCase.verifyEqual(domain.Upscale, 0);
            testCase.verifyEqual(domain.Buffer, 0);
            testCase.verifyEqual(domain.Latlim, [-60, 60]);
            testCase.verifyEqual(domain.MoreBuffers, {'earthquakes', 10});
            testCase.verifyFalse(domain.NearBy);
        end

        function customOptionsRetainBuffersAndNormaliseUnsupportedValues(testCase)
            domain = testCase.verifyWarning(@() GeoDomain('invaliddomain', ...
                'Upscale', -1, 'Buffer', 1, 'Latlim', [-30, 30], ...
                'MoreBuffers', {'earthquakes', 10}, 'NearBy', true), ...
                ["GeoDomain:domainNotFound", "GeoDomain:invalidUpscaleValue", ...
                 "GeoDomain:unsupportedNearBy"]);

            testCase.verifyEqual(domain.Domain, "invaliddomain");
            testCase.verifyEqual(domain.Upscale, 0);
            testCase.verifyEqual(domain.Buffer, 1);
            testCase.verifyEqual(domain.Latlim, [-30, 30]);
            testCase.verifyEqual(domain.MoreBuffers, {'earthquakes', 10});
            testCase.verifyFalse(domain.NearBy);
        end

        function multipleNamesApplyDefaultsToEachDomain(testCase)
            domains = GeoDomain(["oceans", "indian"], 'DefaultParams', true);

            testCase.assertNumElements(domains, 2);
            testCase.verifyEqual([domains.Domain], ["oceans", "indian"]);
            testCase.verifyEqual([domains.Upscale], [0, 0]);
            testCase.verifyEqual([domains.Buffer], [0, 0]);
            testCase.verifyEqual(vertcat(domains.Latlim), [-90, 90; -60, 60]);
            testCase.verifyEqual(domains(1).MoreBuffers, {'earthquakes', 10});
            testCase.verifyEqual(domains(2).MoreBuffers, {'earthquakes', 10});
            testCase.verifyEqual([domains.NearBy], [false, false]);
        end

        function bufferVectorRepeatsScalarDomain(testCase)
            widths = 1:6;
            domains = GeoDomain("oceans", 'DefaultParams', true, 'Buffer', widths);

            testCase.verifyEqual([domains.Domain], repmat("oceans", size(widths)));
            testCase.verifyEqual([domains.Upscale], zeros(size(widths)));
            testCase.verifyEqual([domains.Buffer], widths);
        end

    end

end

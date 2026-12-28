%% GRACE2TRENDREGIONTEST - Checks regional trend calculations and file lookup.
%
% Last modified
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

classdef grace2trendRegionTest < matlab.unittest.TestCase
    properties
        Folder
        Dates
        Coefficients
        Regions
    end

    methods (TestMethodSetup)
        function prepareProjections(t)
            import matlab.unittest.fixtures.*
            t.Folder = t.applyFixture(TemporaryFolderFixture).Folder;
            testFolder = fileparts(mfilename('fullpath'));
            t.applyFixture(PathFixture(fullfile(testFolder, 'fixtures')));
            t.applyFixture(PathFixture(fullfile(fileparts(testFolder), 'legacy')));
            for name = ["IFILES", "GRACE"]
                t.applyFixture(EnvironmentVariableFixture(name, t.Folder));
            end
            for folder = ["SlepianExpansions", "GLMALPHA", "EIGFUNINT"]
                mkdir(fullfile(t.Folder, folder));
            end
            dates = datetime(2005, 1, 15) + days(30 * (0:23)');
            t.Dates = dates;
            epoch = (1:24)';
            t.Coefficients = epoch * (1:4) + sin(epoch * (1:4));
            t.Regions = [ulmo.GeoRegion('xyzs2slepregionfixture'), ...
                ulmo.GeoRegion('xyzs2slepregionfixture', Buffer=1)];

            % Supply degree-1 projections, bases and integrals for the two IDs.
            G = eye(4);
            V = [1; 0.8; 0.7; 0.6];
            N = 1;
            for iRegion = 1:2
                id = t.Regions(iRegion).Id;
                slept = t.Coefficients;
                stdSlept = ones(size(slept));
                save(fullfile(t.Folder, 'SlepianExpansions', "grace2slept-JPL0590-" + id + ...
                    "-1-4-SD_ISSM.mat"), 'dates', 'slept', 'stdSlept');
                writeBasisFixture(fullfile(t.Folder, 'GLMALPHA'), id, G, V, N);
                eigfunINT = iRegion * (1:4) / 8;
                save(fullfile(t.Folder, 'EIGFUNINT', "EIGFUNINT-" + id + "-1.mat"), 'eigfunINT');
            end
        end
    end

    methods (Test)
        function savesAndRetrievesRegionalTrends(t)
            args = {1, t.Dates([1 end]), 1, {'JPL', 'RL05', 90}, ...
                'GIACorrection', false, 'BeQuiet', true, 'OnlyTrend', true};
            path = fullfile(t.Folder, 'GRACE2TREND', 'grace2trend-xyzs2slepregionfixture.mat');
            [dates, total, sigma, fit, slope, slopeError] = ...
                grace2trend(t.Regions(1), args{:}, Normalisation=false);
            t.verifyEqual(dates, t.Dates');
            % Reference values from the pre-rename degree-1 trend calculation.
            t.verifyEqual([slope, slopeError, sigma, total(1), fit(1)], ...
                [761.084057545159, 34.4329217882895, 46.2466812628614, ...
                -679.550936726954, -718.903194050746], 'RelTol', 1e-10);

            [~, second] = grace2trend({'xyzs2slepregionfixture', 1}, args{:}, Normalisation=false);
            t.verifyEqual(second, 2 * total, 'AbsTol', 1e-10);
            stored = load(path);
            t.assertNumElements(stored.G2T, 2);
            t.verifyEqual([stored.G2T.Region], t.Regions);
            product = ulmo.grace.GRACESHProduct({'jpl', 'rl05', 90});
            t.verifyEqual(stored.G2T(1).Product, product);
            t.verifyEqual(stored.G2T(2).Product, product);
            t.verifyFalse(isfield(stored.G2T, 'Domain'));

            % Change the projection to distinguish recomputation from a cache hit.
            projectionPath = fullfile(t.Folder, 'SlepianExpansions', ...
                "grace2slept-JPL0590-" + t.Regions(2).Id + "-1-4-SD_ISSM.mat");
            slept = 3 * t.Coefficients;
            save(projectionPath, 'slept', '-append');
            [~, forced] = grace2trend(t.Regions(2), args{:}, ...
                Normalisation=false, ForceNew=true, SaveData=false);
            t.verifyEqual(forced, 3 * second, 'AbsTol', 1e-10);

            % With the projections removed, both lookups must use the trend file.
            delete(fullfile(t.Folder, 'SlepianExpansions', '*.mat'));
            args{4} = product;
            [~, normalised] = grace2trend(t.Regions(1), args{:});
            t.verifyEqual(normalised, mass2weq(total, t.Regions(1).Area), 'RelTol', 1e-12);
            [~, buffered] = grace2trend(t.Regions(2), args{:}, Normalisation=false);
            t.verifyEqual(buffered, second);
            t.verifyEqual(load(path), stored);
        end

        function fitsNamedAndPositionalRegions(t)
            % The fit defaults to a cubic polynomial and an annual cycle.
            args = {t.Coefficients, t.Dates};
            [~, ~, ~, ~, positional] = slept2resid_new(args{:}, [3, 365], ...
                [], [], t.Regions(2), BeQuiet=true);
            [~, ~, ~, ~, named] = slept2resid_new(args{:}, ...
                region='xyzs2slepregionfixture', MoreRegionSpecs={'Buffer', 1}, BeQuiet=true);
            t.verifyEqual(named, positional);
            [~, ~, ~, ~, explicit] = slept2resid_new(args{:}, [3, 365], ...
                region={'xyzs2slepregionfixture', 'Buffer', 1}, ...
                MoreRegionSpecs={'Buffer', 0}, BeQuiet=true);
            t.verifyEqual(explicit, positional);
        end
    end
end

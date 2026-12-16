%% REGION2GEOPOLYTEST - Checks polygon coordinates and boundary lookup.
classdef region2geopolyTest < matlab.unittest.TestCase
    methods (Test)
        function coordinateOrder(t)
            % Clockwise exterior ring, away from the longitude seam.
            outline = [110 10; 112 14; 113 11; 110 10];
            [p, lon, lat] = ulmo.region.region2geopoly(outline, 0.01, LonOrigin=180, Inverse=false);
            [q, x, y] = ulmo.region.region2geopoly(outline(:, 1), outline(:, 2), ...
                0.01, LonOrigin=180, Inverse=false);
            t.verifyEqual(q, p);
            t.verifyEqual(x, lon);
            t.verifyEqual(y, lat);
            t.verifyEqual(p.Longitude(:), lon(:));
            t.verifyEqual(p.Latitude(:), lat(:));
            t.verifyTrue(all(ismembertol(outline, [lon(:), lat(:)], 1e-12, ...
                'ByRows', true, 'DataScale', 1)));
        end

        function boundaryInputs(t)
            fixtures = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fixtures));
            name = "xyzs2slepregionfixture";
            expected = ulmo.region.region2geopoly(xyzs2slepregionfixture());
            for spec = {name, {name}, {@xyzs2slepregionfixture}, ulmo.GeoRegion(name)}
                t.verifyEqual(ulmo.region.region2geopoly(spec{1}), expected);
            end
        end
    end
end

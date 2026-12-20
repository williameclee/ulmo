%% ICESHEETPOLYTEST - Checks ice sheet names and polygon geometry.
classdef icesheetPolyTest < matlab.unittest.TestCase
    properties (TestParameter)
        % Each row gives the name, abbreviation and a point inside the polygon.
        sheet = { ...
            {"Fennoscandian", "FIS", 20, 60}, ...
            {"Laurentide", "LIS", 230, 65}, ...
            {"Greenland", "GIS", 330, 70}, ...
            {"Patagonian", "PIS", 285, -45}, ...
            {"Antarctic", "AIS", 235, -75}, ...
            {"West Antarctic", "WAIS", 235, -75}, ...
            {"East Antarctic", "EAIS", 100, -75}}
    end

    methods (Test)
        function acceptedNames(t, sheet)
            % All spellings must return the same polygon and original vertices.
            [name, code, lon, lat] = sheet{:};
            [polygon, vertices] = ulmo.region.icesheetPoly(name);
            t.verifyTrue(isinterior(polygon, lon, lat));
            t.verifyEqual(polygon, polyshape(vertices));
            for alias = {name + " Ice Sheet", char(lower(code))}
                [p, xy] = ulmo.region.icesheetPoly(alias{1});
                t.verifyEqual(p, polygon);
                t.verifyEqual(xy, vertices);
            end
        end
    end
end

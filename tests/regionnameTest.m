%% REGIONNAMETEST - Checks region display names and errors through the public interface.
classdef regionnameTest < matlab.unittest.TestCase
    methods (Test)
        function displayNames(t)
            t.verifyEqual(ulmo.region.regionname('natlantic'), 'N Atlantic');
            t.verifyEqual(ulmo.region.regionname({"NAtlantic"}, 'long'), 'North Atlantic Ocean');
            t.verifyEqual(ulmo.region.regionname("natlantic", 'abbr'), 'N Atl');
            region = ulmo.GeoRegion('natlantic');
            t.verifyEqual(region.DisplayName('abbreviation'), 'N Atl');
        end

        function invalidCell(t)
            t.verifyError(@() ulmo.region.regionname({42}), 'ULMO:regionname:InvalidRegion');
        end
    end
end

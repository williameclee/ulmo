%% REGIONNAMETEST - Checks region display names and errors through the public interface.
classdef regionnameTest < matlab.unittest.TestCase
    methods (Test)
        function displayNames(t)
            t.verifyEqual(ulmo.region.regionname('natlantic'), "N Atlantic");
            t.verifyEqual(ulmo.region.regionname({"NAtlantic", 2}, 'long'), "North Atlantic Ocean");
            t.verifyEqual(ulmo.region.regionname("natlantic", 'abbr'), "N Atl");
            t.verifyEqual(ulmo.region.regionname({'greenland', 2}), "Greenland");
            labels = cellfun(@ulmo.region.regionname, {'indian', 'npacific'});
            t.verifyEqual(labels, ["Indian", "N Pacific"]);
            region = ulmo.GeoRegion('natlantic');
            t.verifyEqual(region.DisplayName('abbreviation'), "N Atl");
        end

        function emptyDisplayName(t)
            t.verifyEqual(ulmo.region.regionname(''), "");
            t.verifyEqual(ulmo.region.regionname(""), "");
        end

        function invalidCell(t)
            for input = {{42}, {}, {{'gulf'}, 2}, {["a", "b"]}, ["a", "b"], 42}
                t.verifyError(@() ulmo.region.regionname(input{1}), 'ULMO:regionname:InvalidRegion');
            end
        end
    end
end

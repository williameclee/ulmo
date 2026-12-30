%% SEISMICHELPERSTEST - Checks readable identities and circular-cap geometry.
% Exercises coordinate canonicalisation, precise filename numbers, polar
% cap dispatch, retained-mode ordering and rotation to the epicentre.
%
% Created by
%   2026/12/16, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

classdef seismicHelpersTest < matlab.unittest.TestCase
    methods (TestMethodSetup)
        function setup(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root, IncludingSubfolders=true));
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            old = getenv('IFILES');
            testCase.addTeardown(@() setenv('IFILES', old));
            setenv('IFILES', fixture.Folder);
        end
    end

    methods (Access = private)
        function path = useTemporaryCatalogue(testCase)
            % Only tests that edit the catalogue need a temporary resolver.
            source = which('ulmo.seismic.processing.resolveEarthquakeSpecs');
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            package = fullfile(fixture.Folder, '+ulmo', '+seismic');
            processing = fullfile(package, '+processing');
            mkdir(processing);
            copyfile(source, processing);
            path = fullfile(package, 'earthquake_catalogue.csv');
            copyfile(fullfile(fileparts(fileparts(source)), 'earthquake_catalogue.csv'), path);
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fixture.Folder));
            testCase.assertEqual(which('ulmo.seismic.processing.resolveEarthquakeSpecs'), ...
                fullfile(processing, 'resolveEarthquakeSpecs.m'));
        end
    end

    methods (Test)
        function numbersHaveReadableRoundTripRepresentation(testCase)
            testCase.verifyEqual(num2filename(121.48), '121p48');
            testCase.verifyEqual(num2filename(-30.72), 'n30p72');
            testCase.verifyEqual(num2filename(-0), '0');
            values = [pi, -1e-20, eps, realmin, realmax, 1.000000000000001, 20, 180];
            for value = values
                text = num2filename(value);
                testCase.verifyEqual(str2double(strrep(strrep(text, 'p', '.'), 'n', '-')), value);
                testCase.verifyEmpty(regexp(text, '[.+-]', 'once'));
            end
            testCase.verifyNotEqual(num2filename(121.480001), num2filename(121.480002));
        end

        function identifiersUseCatalogueNamesAndRoundedDays(testCase)
            % Aliases and coordinates share the name. A different UTC day
            % distinguishes an override from a canonical origin time.
            eqs = {"Japan", [142.373, 38.297], "Tohoku", "Maule"};
            noon = datetime(2011, 3, 11, 12, 0, 0);
            [~, eqIds] = ulmo.seismic.processing.resolveEarthquakeSpecs(eqs, ...
                Origins = [noon - seconds(1), NaT, noon, NaT]);
            testCase.verifyEqual(eqIds, ["Tohoku"; "Tohoku"; "Tohoku20110312"; "Chile"]);
        end

        function identifiersUseNormalisedUnmatchedCoordinates(testCase)
            % At the poles the longitude is zero. The antimeridian uses -180.
            eqs = [121.48, -30.72; 180, 0; 77, 90];
            origin = datetime(2009, 10, 27, 12, 0, 0);
            [~, eqIds] = ulmo.seismic.processing.resolveEarthquakeSpecs(eqs, Origins = repmat(origin, 3, 1));
            testCase.verifyEqual(eqIds, ["X121p48Yn30p72O20091028"; "Xn180Y0O20091028"; "X0Y90O20091028"]);
        end

        function catalogueNamesCannotContainUnderscores(testCase)
            catalogueFile = testCase.useTemporaryCatalogue();
            writelines(["name,time,longitude,latitude,aliases,relaxation_timescale_yr"; ...
                "Test_Earthquake,2020-04-05,12,-34,First,2.5"], catalogueFile);
            testCase.verifyError(@() ulmo.seismic.processing.resolveEarthquakeSpecs("First"), ...
                'ULMO:resolveEarthquakeSpecs:InvalidCatalogueName');
        end

        function aliasesAndMixedCellsResolveInOrder(testCase)
            [coords, eqIds, origins] = ulmo.seismic.processing.resolveEarthquakeSpecs( ...
                {'Maule', [142.373, 38.297], 'Indian Ocean'});
            testCase.verifyEqual(coords, [-72.733, -35.909; 142.373, 38.297; 95.982, 3.295]);
            testCase.verifyEqual(eqIds, ["Chile"; "Tohoku"; "Sumatra"]);
            testCase.verifyEqual(origins, [datetime(2010, 2, 27); datetime(2011, 3, 11); datetime(2004, 12, 26)]);
            [~, eqIds] = ulmo.seismic.processing.resolveEarthquakeSpecs(["TŌhOku", "SUMATRA-2004", "cHiLe", "JaPaN"]);
            testCase.verifyEqual(eqIds, ["Tohoku"; "Sumatra"; "Chile"; "Tohoku"]);
        end

        function everyEarthquakeRequiresAnOrigin(testCase)
            eqs = {'Maule', [142.373, 38.297], [121, 20]};
            testCase.verifyError(@() ulmo.seismic.processing.resolveEarthquakeSpecs(eqs), ...
                'ULMO:resolveEarthquakeSpecs:MissingOriginTime');
            testCase.verifyError(@() ulmo.seismic.processing.resolveEarthquakeSpecs(eqs, Origins = NaT(3, 1)), ...
                'ULMO:resolveEarthquakeSpecs:MissingOriginTime');

            [~, eqIds, origins] = ulmo.seismic.processing.resolveEarthquakeSpecs( ...
                eqs, Origins = [NaT, NaT, datetime(2010, 2, 27)]);
            testCase.verifyEqual(origins, [datetime(2010, 2, 27); datetime(2011, 3, 11); datetime(2010, 2, 27)]);
            testCase.verifyEqual(eqIds, ["Chile"; "Tohoku"; "X121Y20O20100227"]);
        end

        function canonicalDayUsesUtcNoonCutoff(testCase)
            % The second before noon stays on the catalogue day.
            noon = datetime(2004, 12, 26, 12, 0, 0);
            userOrigins = [noon - seconds(1), noon, NaT];
            eqs = ["Sumatra", "Indian Ocean", "Chile"];
            [~, eqIds, origins] = ulmo.seismic.processing.resolveEarthquakeSpecs(eqs, Origins = userOrigins);
            testCase.verifyEqual(origins, [datetime(2004, 12, 26); datetime(2004, 12, 27); datetime(2010, 2, 27)]);
            testCase.verifyEqual(eqIds, ["Sumatra"; "Sumatra20041227"; "Chile"]);
        end

        function zonedOriginsRoundAtUtcNoon(testCase)
            noon = datetime(2011, 3, 11, 21, 0, 0, TimeZone = 'Asia/Tokyo');
            [~, eqIds, origins] = ulmo.seismic.processing.resolveEarthquakeSpecs(["Japan", "Japan"], ...
                Origins = [noon - seconds(1), noon]);
            testCase.verifyEqual(origins, [datetime(2011, 3, 11); datetime(2011, 3, 12)]);
            testCase.verifyEqual(eqIds, ["Tohoku"; "Tohoku20110312"]);
        end

        function serialOriginsAreRejected(testCase)
            % The resolver accepts only datetime values for supplied origins.
            serialDate = datenum(datetime(2010, 2, 27)); %#ok<DATNM>
            testCase.verifyError(@() ulmo.seismic.processing.resolveEarthquakeSpecs("Chile", Origins = serialDate), ...
                'MATLAB:validation:UnableToConvert');
        end

        function characterVectorsAndStringsResolveIdentically(testCase)
            [coord, eqId, origin] = ulmo.seismic.processing.resolveEarthquakeSpecs('mAuLe');
            [coords, eqIds, origins] = ulmo.seismic.processing.resolveEarthquakeSpecs({"Maule", 'CHILE', coord});
            testCase.verifyEqual(coords, repmat(coord, 3, 1));
            testCase.verifyEqual(eqIds, repmat(eqId, 3, 1));
            testCase.verifyEqual(origins, repmat(origin, 3, 1));
            testCase.verifyError(@() ulmo.seismic.processing.resolveEarthquakeSpecs(["Chile", string(missing)]), ...
                'ULMO:resolveEarthquakeSpecs:InvalidInput');
            testCase.verifyError(@() ulmo.seismic.processing.resolveEarthquakeSpecs(['Chile'; 'Maule']), ...
                'ULMO:resolveEarthquakeSpecs:InvalidInput');
        end

        function catalogueEditsApplyOnNextCall(testCase)
            catalogueFile = testCase.useTemporaryCatalogue();
            % Replace only the temporary catalogue and check both lookup paths.
            testCase.verifyError(@() ulmo.seismic.processing.resolveEarthquakeSpecs("TestEarthquake"), ...
                'ULMO:resolveEarthquakeSpecs:UnknownName');
            writelines(["name,time,longitude,latitude,aliases,relaxation_timescale_yr"; ...
                "TestEarthquake,2020-04-05,12,-34,First/Second Alias,2.5"], catalogueFile);
            [coords, eqIds, origins, timescales] = ulmo.seismic.processing.resolveEarthquakeSpecs( ...
                {"testEARTHQUAKE", 'fIrSt', "SECOND-ALIAS", [12, -34]});
            testCase.verifyEqual(coords, repmat([12, -34], 4, 1));
            testCase.verifyEqual(eqIds, repmat("TestEarthquake", 4, 1));
            testCase.verifyEqual(origins, repmat(datetime(2020, 4, 5), 4, 1));
            testCase.verifyEqual(timescales, years(2.5 * ones(4, 1)));
        end

        function blankTimescalesAreMissingDurations(testCase)
            % The timescale column can be empty for every catalogue earthquake.
            catalogueFile = testCase.useTemporaryCatalogue();
            writelines(["name,time,longitude,latitude,aliases,relaxation_timescale_yr"; ...
                "North,2020-04-05,12,34,First,"; ...
                "South,2021-05-06,-15,-34,Second,"], catalogueFile);
            [~, ~, ~, timescales] = ulmo.seismic.processing.resolveEarthquakeSpecs(["North", "South"]);
            testCase.verifyClass(timescales, 'duration');
            testCase.verifyEqual(ismissing(timescales), true(2, 1));
        end

        function timescalesFollowMatchesAcrossDateOverrides(testCase)
            % Match a wrapped longitude and an alias, then a blank and an unmatched earthquake.
            catalogueFile = testCase.useTemporaryCatalogue();
            writelines(["name,time,longitude,latitude,aliases,relaxation_timescale_yr"; ...
                "North,2020-04-05,12,34,First,1.5"; ...
                "South,2021-05-06,-15,-34,Second,3"; ...
                "East,2022-06-07,90,0,Third,"], catalogueFile);
            eqs = {[345, -34], "First", "East", [45, 0]};
            override = datetime(2020, 4, 8);
            [~, eqIds, origins, timescales] = ulmo.seismic.processing.resolveEarthquakeSpecs( ...
                eqs, Origins = [NaT, override, NaT, override]);
            testCase.verifyEqual(origins(2), override);
            testCase.verifyEqual(eqIds, ["South"; "North20200408"; "East"; "X45Y0O20200408"]);
            testCase.verifyEqual(timescales(1:2), years([3; 1.5]));
            testCase.verifyTrue(all(ismissing(timescales(3:4))));

            % Override the date and timescale of different earthquakes independently.
            [~, eqIds, origins, timescales] = ulmo.seismic.processing.resolveEarthquakeSpecs(eqs, ...
                Origins = [NaT, override, NaT, override], ...
                RelaxationTimescales = years([2, NaN, NaN, 4]));
            testCase.verifyEqual(origins(1:2), [datetime(2021, 5, 6); override]);
            testCase.verifyEqual(timescales, years([2; 1.5; NaN; 4]));
            testCase.verifyEqual(eqIds, ["South"; "North20200408"; "East"; "X45Y0O20200408"]);
        end

        function sharedAndEmptyTimescalesOverrideTheCatalogue(testCase)
            % A shared duration also enables relaxation for an unmatched epicentre.
            catalogueFile = testCase.useTemporaryCatalogue();
            writelines(["name,time,longitude,latitude,aliases,relaxation_timescale_yr"; ...
                "North,2020-04-05,12,34,First,1.5"], catalogueFile);
            eqs = {"First", [45, 0]};
            origins = [NaT, datetime(2020, 4, 8)];
            [~, ~, ~, shared] = ulmo.seismic.processing.resolveEarthquakeSpecs(eqs, Origins = origins, ...
                RelaxationTimescales = days(90));
            testCase.verifyEqual(shared, days([90; 90]));
            [~, ~, ~, disabled] = ulmo.seismic.processing.resolveEarthquakeSpecs(eqs, Origins = origins, ...
                RelaxationTimescales = []);
            testCase.verifyEqual(ismissing(disabled), true(2, 1));
            [~, ~, ~, singleEq] = ulmo.seismic.processing.resolveEarthquakeSpecs("North", ...
                RelaxationTimescales = years(NaN));
            testCase.verifyEqual(singleEq, years(1.5));
        end

        function missingEntriesKeepIndividualCatalogueTimescales(testCase)
            % A missing override can select a relaxation or a step alone.
            catalogueFile = testCase.useTemporaryCatalogue();
            writelines(["name,time,longitude,latitude,aliases,relaxation_timescale_yr"; ...
                "North,2020-04-05,12,34,First,1.5"; ...
                "South,2021-05-06,-15,-34,Second,3"; ...
                "East,2022-06-07,90,0,Third,"], catalogueFile);
            eqs = {"East", "Second", [12, 34]};
            overrides = years([NaN, 0.5, NaN]);
            [~, ~, ~, timescales] = ulmo.seismic.processing.resolveEarthquakeSpecs(eqs, ...
                RelaxationTimescales = overrides);
            testCase.verifyTrue(ismissing(timescales(1)));
            testCase.verifyEqual(timescales(2:3), years([0.5; 1.5]));
            [~, ~, ~, column] = ulmo.seismic.processing.resolveEarthquakeSpecs(eqs, RelaxationTimescales = overrides.');
            testCase.verifyEqual(column, timescales);
        end

        function invalidTimescaleOverridesAreRejected(testCase)
            % Only a nonmissing duration scalar can be shared by multiple earthquakes.
            eqs = ["Chile", "Tohoku"];
            for value = {years(NaN), years([1, 2, 3])}
                testCase.verifyError(@() ulmo.seismic.processing.resolveEarthquakeSpecs(eqs, ...
                    RelaxationTimescales = value{1}), ...
                    'ULMO:grace2seismic:EventCount');
            end
            for value = {1, "1", years(0), days(-1), years(Inf), years([NaN, -Inf]), years(ones(2))}
                testCase.verifyError(@() ulmo.seismic.processing.resolveEarthquakeSpecs(eqs, ...
                    RelaxationTimescales = value{1}), ...
                    'ULMO:grace2seismic:InvalidRelaxationTimescales');
            end
        end

        function invalidCatalogueTimescalesAreRejectedWhenSelected(testCase)
            % Validate the resolved timescale after applying overrides.
            catalogueFile = testCase.useTemporaryCatalogue();
            writelines(["name,time,longitude,latitude,aliases,relaxation_timescale_yr"; ...
                "North,2020-04-05,12,34,First,-1"], catalogueFile);
            testCase.verifyError(@() ulmo.seismic.processing.resolveEarthquakeSpecs("North"), ...
                'ULMO:grace2seismic:InvalidRelaxationTimescales');
            [~, ~, ~, timescale] = ulmo.seismic.processing.resolveEarthquakeSpecs("North", ...
                RelaxationTimescales = years(2));
            testCase.verifyEqual(timescale, years(2));
        end

        function wrappedLongitudesAndPolesHaveCanonicalNames(testCase)
            eqs = [287.267, -35.909; 180, 0; -180, 0; 77, 90; -42, 90];
            [coords, eqIds] = ulmo.seismic.processing.resolveEarthquakeSpecs( ...
                eqs, Origins = repmat(datetime(2010, 2, 27), 5, 1));
            testCase.verifyEqual(eqIds(1), "Chile");
            testCase.verifyEqual(eqIds(2), eqIds(3));
            testCase.verifyEqual(eqIds(4), eqIds(5));
            testCase.verifyEqual(coords(4:5, 1), [0; 0]);
        end

        function invalidEntriesAreRejected(testCase)
            cases = {{[]}, {NaN, 'Sumatra'}, {1}, {struct()}, {[0, 91]}, {""}, {missing}};
            for iCase = 1:numel(cases)
                testCase.verifyError(@() ulmo.seismic.processing.resolveEarthquakeSpecs(cases{iCase}), ...
                    errorid(cases{iCase}));
            end
        end

        function polarBasisHasExpectedConcentrationAndOrthonormality(testCase)
            basis = ulmo.seismic.processing.prepareCapBasis([0, 90], 60, 4, ...
                Truncation = "Shannon", SaveData = false);
            N = 21 * (1 - cosd(60)) / 2;
            testCase.verifyEqual(basis{3}, N, AbsTol=1e-12);
            testCase.verifySize(basis{1}, [25, round(N)]);
            testCase.verifyEqual(basis{1}.' * basis{1}, eye(round(N)), AbsTol=1e-12);
            testCase.verifyEqual(basis{1}(1:4, :), zeros(4, round(N)));
            testCase.verifyGreaterThanOrEqual(-diff(basis{2}), zeros(round(N)-1, 1));
            % Integrate independently to verify the restricted concentration eigenproblem.
            [weights, nodes] = gausslegendrecof(20);
            z = (1 + cosd(60))/2 + (1 - cosd(60))/2 * nodes(:);
            weights = weights(:) * (1 - cosd(60))/2;
            longitude = (0:19).' * 2*pi/20;
            [theta, phi] = ndgrid(acos(z), longitude);
            orders = addmout(4);
            Y = ylm([0, 4], [], theta(:), phi(:), [], [], 0, 1);
            Y = Y .* ((-1).^orders(:));
            D = (Y .* repmat(weights, 20, 1).') * Y.' * 2*pi/20;
            G = basis{1}(5:end, :);
            testCase.verifyEqual(D(5:end, 5:end) * G, G .* basis{2}.', AbsTol=1e-11);
        end

        function capRotatesToEpicentreAndPreservesModeSpectrum(testCase)
            Lmax = 4;
            centre = [121.48, -30.72];
            isolateWorkerIfiles(testCase, getenv('IFILES'));
            polar = ulmo.seismic.processing.prepareCapBasis([0, 90], 60, Lmax, Truncation = 4, SaveData = false);
            rotated = ulmo.seismic.processing.prepareCapBasis(centre, 60, Lmax, Truncation = 4, SaveData = false);
            testCase.verifyFalse(isfolder(fullfile(getenv('IFILES'), 'DLMB')));
            testCase.verifyEqual(rotated{1}.' * rotated{1}, eye(4), AbsTol=1e-12);
            testCase.verifyEqual(rotated{2}, polar{2}, AbsTol=1e-12);
            testCase.verifyEqual(rotated{1}(1:4, :), zeros(4, 4));
            % Integrate the rotated modes over the actual epicentral cap.
            [weights, z] = gausslegendrecof(2*Lmax, [], [cosd(60), 1]);
            azimuth = (0:19) * 2*pi/20;
            east = [-sind(centre(1)); cosd(centre(1)); 0];
            north = [-sind(centre(2))*cosd(centre(1)); ...
                -sind(centre(2))*sind(centre(1)); cosd(centre(2))];
            axis = [cosd(centre(2))*cosd(centre(1)); ...
                cosd(centre(2))*sind(centre(1)); sind(centre(2))];
            [z, azimuth] = ndgrid(z, azimuth);
            points = axis*z(:).' + east*(sqrt(1-z(:).^2).*cos(azimuth(:))).' + ...
                north*(sqrt(1-z(:).^2).*sin(azimuth(:))).';
            Y = ylm([0, Lmax], [], acos(points(3, :)), atan2(points(2, :), points(1, :)), ...
                [], [], 0, 1);
            orders = addmout(Lmax);
            values = (Y .* ((-1).^orders(:))).' * rotated{1};
            concentration = values.' * (values .* repmat(weights(:), 20, 1)) * 2*pi/20;
            testCase.verifyEqual(concentration, diag(rotated{2}), AbsTol=1e-11);

            % Saving the rotation matrix must preserve the retained modes.
            saved = ulmo.seismic.processing.prepareCapBasis(centre, 60, Lmax, Truncation = 4, SaveData = true);
            testCase.verifyTrue(isfile(fullfile(getenv('IFILES'), 'DLMB', 'dlmb-004.mat')));
            testCase.verifyEqual(saved{1}, rotated{1}, AbsTol=1e-12);
        end

        function fractionalRadiiDoNotSharePolarCache(testCase)
            [~, ~, first] = ulmo.slepian.glmalpha(20.1, 4, SaveData=true, BeQuiet=true);
            [~, ~, second] = ulmo.slepian.glmalpha(20.2, 4, SaveData=true, BeQuiet=true);
            testCase.verifyNotEqual(first, second);
            folder = fullfile(getenv('IFILES'), 'GLMALPHA');
            testCase.verifyTrue(isfile(fullfile(folder, 'GLMALPHA-Cap20p1-L4.nc')));
            testCase.verifyTrue(isfile(fullfile(folder, 'GLMALPHA-Cap20p2-L4.nc')));
        end

        function bandpassWithZeroMinimumMatchesLowpass(testCase)
            [G, V, N] = ulmo.slepian.glmalpha(60, [0, 4], SaveData=false, BeQuiet=true);
            [lowpass, lowpassV, lowpassN] = ulmo.slepian.glmalpha(60, 4, SaveData=false, BeQuiet=true);
            testCase.verifyEqual(G.' * G, eye(25), AbsTol=1e-12);
            testCase.verifyEqual(sort(V), sort(lowpassV), AbsTol=1e-12);
            testCase.verifyEqual(N, lowpassN, AbsTol=1e-12);
            testCase.verifyEqual(G * diag(V) * G.', ...
                lowpass * diag(lowpassV) * lowpass.', AbsTol=1e-12);
            testCase.verifyFalse(isfolder(fullfile(getenv('IFILES'), 'SDWCAP')));
        end

        function bandpassCacheReusesRestrictedBasis(testCase)
            first = ulmo.seismic.processing.prepareCapBasis([0, 90], 60, 4, SaveData = true);
            second = ulmo.seismic.processing.prepareCapBasis([0, 90], 60, 4, SaveData = false);
            testCase.verifyEqual(second, first);
            testCase.verifyNumElements(dir(fullfile(getenv('IFILES'), 'GLMALPHA', '*.nc')), 1);
            testCase.verifyFalse(isfolder(fullfile(getenv('IFILES'), 'SDWCAP')));
        end

        function emptyTruncationIsRejected(testCase)
            % Omit Truncation to select the default mode count.
            testCase.verifyError(@() ulmo.seismic.processing.prepareCapBasis([0, 90], 60, 4, ...
                Truncation = [], SaveData = false), ...
                'ULMO:resolveSlepianModeCount:InvalidTruncation');
        end

        function minimumDegreeAndMaximumTruncation(testCase)
            isolateWorkerIfiles(testCase, getenv('IFILES'));
            basis = ulmo.seismic.processing.prepareCapBasis([10, -20], 60, 2, Truncation = 5, SaveData = false);
            allModes = ulmo.seismic.processing.prepareCapBasis([10, -20], 60, 2, ...
                Truncation = "all", SaveData = false);
            testCase.verifyEqual(allModes, basis);
            testCase.verifySize(basis{1}, [9, 5]);
            testCase.verifyEqual(basis{1}(1:4, :), zeros(4, 5));
            testCase.verifyEqual(basis{1}.' * basis{1}, eye(5), AbsTol=1e-12);
            testCase.verifyEqual(basis{3}, 1.25, AbsTol=1e-12);
            testCase.verifyError(@() ulmo.seismic.processing.prepareCapBasis([0, 90], 60, 2, ...
                Truncation = 6, SaveData = false), ...
                'ULMO:resolveSlepianModeCount:TooManyModes');
            for Lmax = [0, 1]
                testCase.verifyError(@() ulmo.seismic.processing.prepareCapBasis([0, 90], 60, Lmax, ...
                    SaveData = false), ...
                    'MATLAB:validators:mustBeGreaterThanOrEqual');
            end
        end
    end
end

function id = errorid(input)
if isequal(input, {""})
    id = 'ULMO:resolveEarthquakeSpecs:UnknownName';
else
    id = 'ULMO:resolveEarthquakeSpecs:InvalidInput';
end
end

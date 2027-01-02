%% DOWNLOADGRACETNTEST - Tests technical-note downloads with controlled responses.
classdef downloadGraceTNTest < matlab.unittest.TestCase

    properties
        Root
    end

    properties (TestParameter)
        reader = {@ulmo.grace.gracedeg1, @ulmo.grace.gracedeg2}
        product = {"TN14", "TN11e"}
        legacyRelease = {"RL04", "RL05"}
    end

    methods (TestMethodSetup)

        function prepareDownload(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            testCase.Root = fullfile(pwd, 'data');
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'GRACEDATA', testCase.Root));
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'IFILES', fullfile(pwd, 'fallback')));
            writelines(["function websave(destination, url)"
                        "writelines(string(url), 'requests.txt', WriteMode='append');"
                        "copyfile('response.txt', destination);"
                        "if isfile('interrupt'), error('test:Interrupted', 'Transfer interrupted'); end"
                        "end"], 'websave.m');
            testCase.assertEqual(which('websave'), fullfile(pwd, 'websave.m'));
        end

    end

    methods (Test)

        function folderCreationIsOptional(testCase)
            expected = fullfile(string(testCase.Root), 'Degree1');
            testCase.verifyEqual(getGraceFolderPath('Degree1'), expected);
            testCase.verifyFalse(isfolder(expected));
            testCase.verifyEqual(getGraceFolderPath("Degree1", EnsureExists = true), expected);
            testCase.verifyTrue(isfolder(expected));
        end

        function invalidInputsFailBeforeDownload(testCase)
            testCase.verifyError(@() getGraceFolderPath(""), 'MATLAB:validators:mustBeNonzeroLengthText');
            testCase.verifyError(@() ulmo.grace.gracedeg1('other'), 'MATLAB:unrecognizedStringChoice');
            testCase.verifyError(@() ulmo.grace.gracedeg2(BeQuiet = true, CallChain = string(missing)), ...
            'MATLAB:validators:mustBeNonmissing');
            testCase.verifyError(@() ulmo.grace.gracedeg1(ForceNew = 0.25), 'MATLAB:validators:mustBeMember');
            testCase.verifyFalse(isfolder(testCase.Root));
            testCase.verifyFalse(isfile('requests.txt'));
        end

        function publishedSourcesAndDestinations(testCase)
            % Check each published URL and every local file after all five transfers.
            podaac = "https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/";
            names = ["TN-13_GEOC_CSR_RL0603.txt"; "TN-13_GEOC_GFZ_RL0603.txt"
                     "TN-13_GEOC_JPL_RL0603.txt"; "TN-14_C30_C20_GSFC_SLR.txt"; "TN11E.txt"];
            urls = [podaac + names(1:4); "https://ftp.csr.utexas.edu/pub/slr/TN11E/TN11E.txt"];
            products = ["TN13"; "TN13"; "TN13"; "TN14"; "TN11e"];
            folders = ["Degree1"; "Degree1"; "Degree1"; "Degree2"; "Degree2"];
            readers = {@ulmo.grace.gracedeg1, @() ulmo.grace.gracedeg1('GFZ'), ...
                       @() ulmo.grace.gracedeg1('JPL'), @ulmo.grace.gracedeg2, @() ulmo.grace.gracedeg2('TN11e')};
            paths = fullfile(testCase.Root, folders, names);
            tn13 = ["end of header ==============================================================================="
                    "GRCOF2 1 0 1 0 0 0 20200101.0000 20200201.0000 0"];
            slr = ["Product:"; "58849 0 1 0 0.04 3e-10 0 0.05 58880 0"];
            responses = {tn13, tn13, tn13, slr, slr};

            for iProduct = 1:numel(readers)
                writelines(responses{iProduct}, 'response.txt');
                message = evalc('readers{iProduct}();');
                testCase.verifySubstring(message, "Downloading " + products(iProduct) + " to " + paths(iProduct));
                testCase.verifyEqual(fileread(paths(iProduct)), fileread('response.txt'));
            end
            testCase.verifyEqual(readlines('requests.txt', EmptyLineRule = 'skip'), urls);
        end

        function downloadAcceptsStringAndCellCallers(testCase)
            writelines(["Product:"; "58849 0 1 0 0.04 3e-10 0 0.05 58880 0"], 'response.txt');
            callers = ["ulmo.grace.grace2plmt", "ulmo.grace.gracedeg2"];
            folder = fileparts(which('ulmo.grace.gracedeg2'));
            downloader = string(fullfile(folder, 'private', 'downloadGraceTN14.m'));
            expected = ulmo.util.formatCallChain([callers, downloader]);

            for chain = {callers, callers.', {'ulmo.grace.grace2plmt'; "ulmo.grace.gracedeg2"}}
                message = evalc('ulmo.grace.gracedeg2(ForceNew=true, CallChain=chain{1});');
                testCase.verifySubstring(message, expected);
            end

            message = evalc('ulmo.grace.gracedeg2(ForceNew=true, CallChain={});');
            testCase.verifySubstring(message, ulmo.util.formatCallChain(["ulmo.grace.gracedeg2", downloader]));
        end

        function interruptedRefresh(testCase)
            % Keep the original file, remove the partial transfer and honour the root fallback.
            setenv('GRACEDATA', '');
            writelines(["Product:"; "58849 0 1 0 0.04 3e-10 0 0.05 58880 0"], 'response.txt');
            message = evalc('ulmo.grace.gracedeg2("TN11e", BeQuiet=true, SaveData=false);');
            testCase.verifyEmpty(message);
            path = fullfile(getenv('IFILES'), 'GRACE', 'Degree2', 'TN11E.txt');
            original = fileread('response.txt');
            testCase.assertEqual(fileread(path), original);
            writelines("partial data", 'response.txt');
            writelines("fail", 'interrupt');
            testCase.verifyError(@() ulmo.grace.gracedeg2("TN11e", ForceNew=true, BeQuiet=true), 'test:Interrupted');
            testCase.verifyEqual(fileread(path), original);
            entries = dir(fileparts(path));
            testCase.verifyEqual({entries(~[entries.isdir]).name}, {'TN11E.txt'});
        end

        function readerDownloadsAndReusesFiles(testCase, reader)
            % First use and forced refresh fetch the raw file. Local reads and cache hits reuse it.
            if isequal(reader, @ulmo.grace.gracedeg1)
                header = "end of header ===============================================================================";
                record = "GRCOF2 1 0 %d 0 1e-12 0 20200101.0000 20200201.0000 0";
                name = fullfile('Degree1', 'TN-13_GEOC_CSR_RL0603.txt');
            else
                header = "Product:";
                record = "58849 0 %d 0 0.04 3e-10 0 0.05 58880 0";
                name = fullfile('Degree2', 'TN-14_C30_C20_GSFC_SLR.txt');
            end

            writelines([header; compose(record, 1)], 'response.txt');
            first = reader(BeQuiet = true, SaveData = false);
            path = fullfile(testCase.Root, name);
            testCase.assertTrue(isfile(path));
            testCase.verifyEqual(reader(BeQuiet = true), first);
            writelines([header; compose(record, 2)], 'response.txt');
            refreshed = reader(ForceNew = true, BeQuiet = true);
            testCase.verifyNotEqual(refreshed, first);
            writelines("fail", 'interrupt');
            writelines("partial data", 'response.txt');
            if isequal(reader, @ulmo.grace.gracedeg1)
                testCase.verifyEqual(reader(ForceNew = true, BeQuiet = true), refreshed);
            else
                testCase.verifyError(@() reader(ForceNew = true, BeQuiet = true), 'test:Interrupted');
            end
            delete(path);
            testCase.verifyEqual(reader(ForceNew = false, BeQuiet = true), refreshed);
            testCase.verifyNumElements(readlines('requests.txt', EmptyLineRule = 'skip'), 3);
        end

        function legacyDegree1UsesLocalFile(testCase, legacyRelease)
            % Both legacy releases use their local text file, including on forced refresh.
            run = @() ulmo.grace.gracedeg1({'CSR', legacyRelease}, ForceNew=true, SaveData=false, BeQuiet=true);
            testCase.verifyError(run, 'GRACEDEG1:RemoteDataNotAvailable');
            folder = fullfile(testCase.Root, 'Degree1');
            mkdir(folder);
            writelines(["end of header ==============================================================================="
                        "GRCOF2 1 0 1e-10 0 1e-12 0 20200101.0000 20200201.0000 0"], ...
                fullfile(folder, "deg1_" + legacyRelease + "_NH.txt"));
            [values, sigma, dates] = run();
            testCase.verifyEqual(squeeze(values), [1, 0, 1e-10, 0; 0, 0, 0, 0]);
            testCase.verifyEqual(squeeze(sigma), [1, 0, 1e-12, 0; 0, 0, 0, 0]);
            testCase.verifyEqual(dates, datetime(2020, 1, 16, 12, 0, 0));
            testCase.verifyFalse(isfile('requests.txt'));
        end

        function degree2ProductFiles(testCase, product)
            % Seed the other product's cache, then download and refresh the requested product.
            products = ["TN14", "TN11e"];
            textNames = ["TN-14_C30_C20_GSFC_SLR.txt", "TN11E.txt"];
            urls = ["https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/TN-14_C30_C20_GSFC_SLR.txt", ...
                    "https://ftp.csr.utexas.edu/pub/slr/TN11E/TN11E.txt"];
            rows = ["52368 0 -4.84e-4 0 0.16 NaN 0 NaN 52395 0", ...
                    "52275 0 -4.83e-4 0 0.33 9.57e-7 0 0.50 52306 0"];
            selected = products == product;
            folder = getGraceFolderPath('Degree2', EnsureExists=true);
            textPaths = fullfile(folder, textNames);
            matPaths = fullfile(folder, ["TN14.mat", "TN11e.mat"]);

            c2030data = [12, 34];
            c2030std = [5, 6];
            dates = datetime(2001, 1, 1);
            save(matPaths(~selected), 'c2030data', 'c2030std', 'dates');
            otherCache = load(matPaths(~selected));
            [values, sigma, epochs] = ulmo.grace.gracedeg2(products(~selected), ForceNew=false);
            testCase.verifyEqual(values, c2030data);
            testCase.verifyEqual(sigma, c2030std);
            testCase.verifyEqual(epochs, dates);
            writelines(["Product:"; rows(~selected)], textPaths(~selected));
            otherText = fileread(textPaths(~selected));

            writelines(["Product:"; rows(selected)], 'response.txt');
            [values, sigma, epochs] = ulmo.grace.gracedeg2(product, ForceNew=false);
            expected = [-4.84e-4, NaN; -4.83e-4, 9.57e-7];
            expectedSigma = [1.6e-11, NaN; 3.3e-11, 5e-11];
            expectedDates = [datetime(2002, 4, 17, 12, 0, 0); datetime(2002, 1, 16, 12, 0, 0)];
            testCase.verifyEqual(values, expected(selected, :));
            testCase.verifyEqual(sigma, expectedSigma(selected, :), 'RelTol', 2 * eps);
            testCase.verifyEqual(epochs, expectedDates(selected));
            files = dir(fullfile(folder, '*.mat'));
            testCase.verifyEqual(sort(string({files.name})), sort(["TN14.mat", "TN11e.mat"]));
            stored = load(matPaths(selected));
            testCase.verifyEqual(stored, struct('c2030data', values, 'c2030std', sigma, 'dates', epochs));

            writelines(["Product:"; "58849 0 1e-10 0 1 3e-10 0 1 58880 0"], 'response.txt');
            testCase.verifyEqual(ulmo.grace.gracedeg2(product, ForceNew=true), [1e-10, 3e-10]);
            testCase.verifyEqual(ulmo.grace.gracedeg2(product, ForceNew=false), [1e-10, 3e-10]);
            testCase.verifyEqual(readlines('requests.txt', EmptyLineRule='skip'), repmat(urls(selected), 2, 1));
            % An interrupted refresh propagates the download error even with both local files present.
            savedText = fileread(textPaths(selected));
            savedCache = load(matPaths(selected));
            writelines("partial data", 'response.txt');
            writelines("fail", 'interrupt');
            testCase.verifyError(@() ulmo.grace.gracedeg2(product, ForceNew=true), 'test:Interrupted');
            testCase.verifyEqual(fileread(textPaths(selected)), savedText);
            testCase.verifyEqual(load(matPaths(selected)), savedCache);
            testCase.verifyEqual(fileread(textPaths(~selected)), otherText);
            testCase.verifyEqual(load(matPaths(~selected)), otherCache);
        end

    end

end

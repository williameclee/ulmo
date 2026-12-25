%% CARON19 - Prepares Caron19 surface load and vertical displacement coefficients.
%
% Syntax
%   ulmo.gia.preprocess.caron19
%
% Input files
%   $IFILES/GIA/Caron19/GIA_maps_Caron_Ivins_2019.txt - Model grid and uncertainties.
%
% Output files
%   Caron19_SD.mat - Apparent surface load coefficients.
%   Caron19_VLM.mat - Vertical displacement coefficients.
%   Both files contain degree-60 coefficients (lmcosiM) and their upper
%   and lower bounds (lmcosiU and lmcosiL).
%
% Notes
%   This script uses the caller's workspace. It overwrites both MAT files
%   in the input folder and redraws figures 1 and 2.
%
% See also
%   ulmo.gia.gia2plmt, ulmo.gia.giaz2plmt
%
% Created by
%   2024/10/29, En-Chi Lee (williameclee@gmail.com)

dataFolder = fullfile(getenv('IFILES'), 'GIA', 'Caron19');
inputFile = 'GIA_maps_Caron_Ivins_2019.txt';
inputPath = fullfile(dataFolder, inputFile);

gia = readmatrix(inputPath, "HeaderLines", 6);
lonR = gia(:, 2);
latR = 90 - gia(:, 1);
giaVlmR = gia(:, 3);
giaVlmErrR = gia(:, 4);
giaGeoidR = gia(:, 5);
giaGeoidErrR = gia(:, 6);

lon = 0:1:360;
lat = -90:1:90;
[lonn, latt] = meshgrid(lon, lat);
F = scatteredInterpolant(lonR, latR, giaVlmR, 'linear', 'linear');
giaVlmLonlat = F(lonn, latt);
F = scatteredInterpolant(lonR, latR, giaVlmErrR, 'linear', 'linear');
giaVlmErrLonlat = F(lonn, latt);
F = scatteredInterpolant(lonR, latR, giaGeoidR, 'linear', 'linear');
giaGeoidLonlat = F(lonn, latt) / 1000; % mm/yr -> m/yr
F = scatteredInterpolant(lonR, latR, giaGeoidErrR, 'linear', 'linear');
giaGeoidErrLonlat = F(lonn, latt) / 1000; % mm/yr -> m/yr

giaVlmPlm = xyz2plm(flip(giaVlmLonlat), 60);
giaVlmErrPlm = xyz2plm(flip(giaVlmErrLonlat), 60);
giaGeoidPlm = xyz2plm(flip(giaGeoidLonlat), 60);
giaSdPlm = plm2pot(giaGeoidPlm, [], [], [], 4);
giaSdLonlat = flip(plm2xyz(giaSdPlm, 1));
giaGeoidErrPlm = xyz2plm(flip(giaGeoidErrLonlat), 60);
giaSdErrPlm = plm2pot(giaGeoidErrPlm, [], [], [], 4);
giaSdErrLonlat = flip(plm2xyz(giaSdErrPlm, 1));

%% Save data
% Surface mass density
lmcosiM = giaSdPlm;
lmcosiU = giaSdPlm;
lmcosiU(:, 3:4) = giaSdPlm(:, 3:4) + giaSdErrPlm(:, 3:4);
lmcosiL = giaSdPlm;
lmcosiL(:, 3:4) = giaSdPlm(:, 3:4) - giaSdErrPlm(:, 3:4);

save(fullfile(dataFolder, 'Caron19_SD.mat'), 'lmcosiM', 'lmcosiU', 'lmcosiL')

% Vertical land motion
lmcosiM = giaVlmPlm;
lmcosiU = giaVlmPlm;
lmcosiU(:, 3:4) = giaVlmPlm(:, 3:4) + giaVlmErrPlm(:, 3:4);
lmcosiL = giaVlmPlm;
lmcosiL(:, 3:4) = giaVlmPlm(:, 3:4) - giaVlmErrPlm(:, 3:4);

save(fullfile(dataFolder, 'Caron19_VLM.mat'), 'lmcosiM', 'lmcosiU', 'lmcosiL')

%% Plotting
figure(1)
clf

contourf(lon, lat, giaGeoidLonlat, 100, 'LineStyle', 'none')
colorbar

figure(2)
clf

contourf(lon, lat, giaSdLonlat, 100, 'LineStyle', 'none')
colorbar

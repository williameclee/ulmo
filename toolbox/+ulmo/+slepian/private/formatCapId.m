%% FORMATCAPID - Formats the cache identifier for a circular cap.
% Supply the radius and centre [longitude, latitude] in degrees.
% Round only the filename parameters to six decimal places.
%
% Created by
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

function regionId = formatCapId(radius, centre)
    angles = round([double(radius), double(centre)], 6);
    regionId = "Cap" + num2filename(angles(1)) + "X" + num2filename(angles(2)) + ...
        "Y" + num2filename(angles(3));
end

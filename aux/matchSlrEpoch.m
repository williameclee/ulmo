%% matchSlrEpoch - Selects the closest available SLR midpoint inside a GRACE epoch.
%
% Syntax
%   row = matchSlrEpoch(epochBounds, epochMidpoint, slrMidpoints, available)
%
% Input arguments
%   epochBounds - Start and end of the GRACE epoch, both excluded.
%       Size: (1, 2) datetime.
%   epochMidpoint - Midpoint of the GRACE epoch.
%       Size: scalar datetime.
%   slrMidpoints - Midpoints of the satellite laser ranging (SLR) records.
%       Size: (nRows, 1) datetime.
%   available - Whether the selected coefficient is present in each SLR row.
%       Size: (nRows, 1) logical.
%
% Output arguments
%   row - Index in the original SLR series, or empty if no row qualifies.
%       Equal distances select the first qualifying row in source order.

function row = matchSlrEpoch(epochBounds, epochMidpoint, slrMidpoints, available)
    arguments (Input)
        epochBounds (1, 2) datetime
        epochMidpoint (1, 1) datetime
        slrMidpoints (:, 1) datetime
        available (:, 1) logical
    end

    arguments (Output)
        row double {mustBeScalarOrEmpty, mustBeInteger, mustBePositive}
    end

    candidates = find(available & slrMidpoints > epochBounds(1) & slrMidpoints < epochBounds(2));
    [~, nearest] = min(abs(slrMidpoints(candidates) - epochMidpoint));
    row = candidates(nearest);
end

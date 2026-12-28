%% GETGRACESHFILEPATTERN - Returns the filename pattern for a resolved GRACE product.
% The coefficient and epoch readers use the same source files.
%
% Input arguments
%   centre - Canonical centre name.
%   release - Uppercase release label.
%   sourceDegree - Resolved source degree.
%
% Output arguments
%   pattern - Wildcard pattern for matching GSM or GSU filenames.
%
% Created by
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function pattern = getGraceSHFilePattern(centre, release, sourceDegree)
    if strcmp(release, 'RL05')
        switch centre
            case 'CSR'
                pattern = 'GSM-2_2*-2*_*_UTCSR_0060_0005*';
            case 'GFZ'
                pattern = 'GSM-2_2*-2*_*_EIGEN_G---_005a';
            case 'JPL'
                pattern = 'GSM-2_2*-2*_*_JPLEM_0000_0005*';
        end
    elseif strcmp(centre, 'CSR mascon')
        pattern = 'GSU-2_*_B---_06*';
    else
        switch sourceDegree
            case 60
                pattern = 'GSM-2_*_BA01_06*';
            case 96
                pattern = 'GSM-2_*_BB01_06*';
        end
    end
end

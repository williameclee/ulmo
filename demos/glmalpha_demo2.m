%% GLMALPHA_DEMO2
% This is demo 2 from ulmo.slepian.glmalpha.
%
% Last modified by
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

function glmalpha_demo2
    % Make a demo for Saarimaki et al.
    L = 36;
    G0 = ulmo.slepian.glmalpha(30, L, Truncation = "Shannon");
    G1 = ulmo.slepian.glmalpha(30, L, BlockOrdering = true, Truncation = "Shannon");
    imagefnan(G0 * G0')
    imagefnan(G1 * G1')

    % Use the same number of geographical modes as for the cap.
    G = ulmo.slepian.glmalpha('africa', L, Upscale = 10, Truncation = size(G0, 2));

    % Fake a coupling kernel a la BCOUPLING
    M = G * G';
    M = M .^ 2;

    for l = 0:L
        b = l ^ 2 + 1;
        e = (l + 1) ^ 2;
        % Construct the symmetric part
        for lp = l:L
            bp = lp ^ 2 + 1;
            ep = (lp + 1) ^ 2;
            % The symmetric expression
            ML(l + 1, lp + 1) = sum(sum(M(b:e, bp:ep)));
            ML(lp + 1, l + 1) = ML(l + 1, lp + 1);
        end

    end

    % Forget about the asymmetric scaling and look at a certain cut
    for i = 1:L + 1
        plot(ML(i, :) / ML(i, i))
        j = find(diff(ML(i, :) / ML(i, i) > 0.05), 2);
        set(gca, 'xtick', unique([i, j]), 'xgrid', 'on', ...
            'ytick', [0 0.05 1], 'ygrid', 'on')
        pause
    end

end

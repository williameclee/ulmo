%% GRACEPRODUCTDEGREE - Resolves the source bandwidth of a GRACE product.
% RL05 products and CSR mascon have fixed source degrees.

function Ldata = graceproductdegree(Pcenter, Rlevel, Ldata)
    arguments (Input)
        Pcenter {mustBeTextScalar}
        Rlevel {mustBeTextScalar}
        Ldata (1,1) {mustBeNumeric, mustBePositive}
    end

    if strcmpi(Pcenter, 'CSR mascon') && (Ldata ~= 720)
        warning("ULMO:grace2plmt:InvalidLdata", ...
            'CSR mascon solution only has L=720, overriding input Ldata value of %d.', Ldata);
        Ldata = 720;
    elseif strcmp(Pcenter, 'CSR') && strcmp(Rlevel, 'RL05') && Ldata ~= 60
        warning('ULMO:grace2plmt:InvalidLdata', ...
            'CSR RL05 input is degree 60; overriding Ldata=%d. Use Loutput to resize output.', Ldata);
        Ldata = 60;
    elseif (strcmpi(Pcenter, 'JPL') && strcmpi(Rlevel, 'RL05')) && (Ldata ~= 90)
        warning("ULMO:grace2plmt:InvalidLdata", ...
            'JPL RL05 contains degree 60/90 files; using Ldata=90 instead of %d. Use Loutput to truncate.', Ldata);
        Ldata = 90;
    elseif (strcmpi(Pcenter, 'GFZ') && strcmpi(Rlevel, 'RL05')) && (Ldata ~= 90)
        warning("ULMO:grace2plmt:InvalidLdata", ...
            'GFZ RL05 solution only has L=90, overriding input Ldata value of %d.', Ldata);
        Ldata = 90;
    end
end

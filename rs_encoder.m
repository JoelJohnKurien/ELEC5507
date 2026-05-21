function codeword = rs_encoder(msg, gen, n, EXP, LOG)
    k = numel(msg);
    par_len = n-k;
    pad = uint8([msg, zeros(1, par_len, 'uint8')]);
    [~, parity] = gf256_polydiv(pad, gen, EXP, LOG);
    if numel(parity) < par_len
        parity = [zeros(1, par_len-numel(parity), 'uint8'), parity];
    end
    codeword = uint8([msg, parity]);
end
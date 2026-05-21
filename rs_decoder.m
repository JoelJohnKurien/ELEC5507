function [decoded, ok] = rs_decoder(r, n, k, t, EXP, LOG)
    np = n-k;
    decoded = uint8(r(1:k));
    ok = true;
    syn = zeros(1, np, 'uint8');
    for i = 0:np-1
        s=uint8(0);
        for j = 1:n
            s=bitxor(gf256_mult(s, EXP(i+1), EXP, LOG), r(j));
        end
        syn(i+1)=s;
    end
    if all(syn==0)
        return;
    end

    % Berlekamp Massey
    C = zeros(1, np + 2, 'uint8'); C(1) = 1;
    B = zeros(1, np + 2, 'uint8'); B(1) = 1;
    LL = 0; m = 1; b = uint8(1);
    
    for ni = 1:np
        d = syn(ni);
        for i = 1:LL
            if i+1<=numel(C) && ni-i >= 1
                d = bitxor(d, gf256_mult(C(i+1), syn(ni-i), EXP, LOG));
            end
        end
        
        if d == 0
            m = m+1;
        elseif 2*LL < ni
            T = C;
            sc = gf256_div(d, b, EXP, LOG);
            for i = 0:LL
                idx_c = i+m+1;
                if idx_c > numel(C)
                    C(idx_c) = 0; 
                end
                C(idx_c) = bitxor(C(idx_c), gf256_mult(sc, B(i+1), EXP, LOG));
            end
            LL = ni-LL;
            B = T;
            b = d;
            m = 1;
        else
            sc = gf256_div(d, b, EXP, LOG);
            for i = 0:LL
                idx_C = i + m + 1;
                if idx_C > numel(C)
                    C(idx_C) = 0;
                end
                C(idx_C) = bitxor(C(idx_C), gf256_mult(sc, B(i+1), EXP, LOG));
            end
            m = m+1;
        end
    end

    if numel(C) > t+1
        C = C(1:t+1);
    end

    if LL>t
        ok=false;
        return;
    end
    
    %Chien Search
    ep = [];
    for i = 0:n-1
        v=C(1);
        xi = uint8(EXP(mod(255-i, 255)+1));
        xp = xi;
        for j = 1:LL
            if j+1<=numel(C)
                v = bitxor(v, gf256_mult(C(j+1), xp, EXP, LOG));
            end
            xp = gf256_mult(xp, xi, EXP, LOG);
        end
        if v == 0
            ep(end+1) = i;
        end
    end
    if numel(ep)~=LL
        ok = false;
        return;
    end

    %Forney
    om_full = gf256_polymul(syn, C(1:LL+1), EXP, LOG);
    om = zeros(1, np, 'uint8');
    for i = 1:min(np, numel(om_full))
        om(i) = om_full(i);
    end


    recieved2 = r;
    for ei = 1:numel(ep)
        pos = ep(ei);
        Xi = EXP(mod(pos, 255)+1);
        Xiv = gf256_inv(Xi, EXP, LOG);
        
        ov = uint8(0);
        for oi = numel(om):-1:1
            ov = bitxor(gf256_mult(ov, Xiv, EXP, LOG), om(oi));
        end

        lv = uint8(0);
        xp = uint8(1);
        for i = 1:2:numel(C)-1
            coef = C(i+1);
            lv = bitxor(lv, gf256_mult(coef, xp, EXP, LOG));
            xiv_sq = gf256_mult(Xiv, Xiv, EXP, LOG);
            xp = gf256_mult(xp, xiv_sq, EXP, LOG);
        end
        
        num_term = gf256_mult(Xi, ov, EXP, LOG);

        em = gf256_div(num_term, lv, EXP, LOG);

        idx = n-pos;
        if idx >= 1 && idx <= n
            recieved2(idx) = bitxor(recieved2(idx), uint8(em));
        end
    end
    decoded = recieved2(1:k);
end

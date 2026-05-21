function [sigma, nerr] = berlekamp_massey(S, t, EXP, LOG)
    N = 2*t;
    C = zeros(1, N+1); C(1) = 1;
    B = zeros(1, N+1); B(1) = 1;

    L = 0;
    b = 1;
    m = 1;

    for n = 0: N-1
        d = S(n+1);
        for i = 1:L
            d = bitxor(d, gf256_mult(C(i+1), S(n+1-i), EXP, LOG));
        end
        if d == 0
            m = m + 1;
        elseif 2*L <= n
            T = C;
            coeff = gf256_div(d, b, EXP, LOG);
            for i = 1:N+1-m
                C(i+m) = bitxor(C(i+m), gf256_mult(coeff, B(i), EXP, LOG));
            end
            L = n + 1 - L;
            B = T;
            b = d;
            m = 1;
        else 
            coeff = gf256_div(d, b, EXP, LOG);
            for i = 1:N-m+1
                C(i+m) = bitxor(C(i+m), gf256_mult(coeff, B(i), EXP, LOG));
            end
            m = m +1;
        end
    end
    sigma = C(1:L+1);
    nerr = L;
end 
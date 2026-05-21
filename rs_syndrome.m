function syndrome = rs_syndrome(r, n, k, EXP, LOG)
t = (n-k)/2;
syndrome = zeros(1, 2*t);
    for i = 0:(2*t-1)
        alpha_i = EXP(mod(i, 255)+1);
        result = 0;
        for j = 1:n
            result = bitxor(gf256_mult(result, alpha_i, EXP, LOG), r(j));
        end
        syndrome(i+1) = result;
    end
end
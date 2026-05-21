function result = gf256_polymul(p, q, EXP, LOG)
    result = zeros(1, numel(p) + numel(q) - 1, 'uint8');
    for i = 1:numel(p)
        for j = 1:numel(q)
            result(i+j-1) = bitxor(result(i+j-1), gf256_mult(p(i), q(j), EXP, LOG));
        end
    end
end
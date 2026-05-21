function [q, r] = gf256_polydiv(f, g, EXP, LOG)
    q = uint8(f);
    for i = 1:numel(f) - numel(g)+1
        c=q(i);
        if c
            for j=2:numel(g)
                q(i+j-1) = bitxor(q(i+j-1), gf256_mult(g(j), c, EXP, LOG));
            end
        end
    end
    sp = numel(f)-numel(g)+1;
    r = q(sp+1:end);
    q = q(1:sp-1);
end

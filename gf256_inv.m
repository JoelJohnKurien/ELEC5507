function c = gf256_inv(a, EXP, LOG)
    c = EXP(mod(255 - LOG(a+1), 255)+1);
end
function pow = gf256_pow(a, n, EXP, LOG)
if a == 0
    pow = 0;
    return;
end
pow = EXP(mod(LOG(a+1) + n, 255)+1);
end
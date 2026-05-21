function gen = rs_gen(t, EXP, LOG)
    gen = uint8(1);
    for i = 0:2*t-1
        gen=gf256_polymul(gen, uint8([1, EXP(i+1)]), EXP, LOG);
    end
end
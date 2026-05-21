function multiply = gf256_mult(a, b, EXP, LOG)
    if a == 0 || b == 0
        multiply = uint8(0);
        return;
    end
    la = double(LOG(double(a)+1));
    lb = double(LOG(double(b)+1));
    s = la + lb;
    if s >= 255
        s = s - 255;
    end
    multiply = uint8(EXP(s + 1));
end
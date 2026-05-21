function div = gf256_div(a, b, EXP, LOG)
    if b == 0
        error("Division by zero");
    end
    if a == 0
        div = uint8(0);
        return;
    end

    la = double(LOG(double(a)+1));
    lb = double(LOG(double(b)+1));
    div = EXP(mod(la - lb + 255, 255) + 1);
end
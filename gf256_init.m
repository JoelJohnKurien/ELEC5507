function [EXP, LOG] = gf256_init()
 disp('NEW gf256_init called');
    EXP = zeros(1, 512, 'uint16');
    LOG = zeros(1, 256, 'uint16');
    x = uint32(1);
    for i = 0:254
        EXP(i+1) = uint16(x);
        LOG(x+1)  = uint16(i);
        x = bitshift(x, 1);
        if x >= 256
            x = bitxor(x, uint32(285));
        end
    end
    EXP(256) = uint16(1);
    for i = 256:511
        EXP(i+1) = EXP(mod(i, 255) + 1);
    end
end
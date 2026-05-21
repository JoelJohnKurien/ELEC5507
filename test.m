function test_rs_system()
    %% 1. Initialize Galois Field & Parameters
    [EXP, LOG] = gf256_init();
    
    n = 15;   % Codeword length
    k = 11;   % Message length
    t = 2;    % Error capability (t = (n-k)/2)
    np = n - k; % Parity length (4)
    
    % Let's create a random 11-byte message to transmit
    msg = uint8([12, 34, 56, 78, 90, 111, 222, 5, 9, 14, 88]);
    fprintf('Original Message:   '); fprintf('%d ', msg); fprintf('\n');
    
    %% 2. Generate RS Generator Polynomial g(x)
    % g(x) = (x - alpha^0)(x - alpha^1)(x - alpha^2)...(x - alpha^(np-1))
    gen = uint8([1, 1]); % starts with (x - alpha^0) where alpha^0 = 1
    for idx = 1:(np-1)
        root = uint8(EXP(idx + 1));
        gen = gf256_polymul(gen, [1, root], EXP, LOG);
    end
    
    %% 3. Encode the message
    codeword = rs_encoder(msg, gen, n, EXP, LOG);
    fprintf('Encoded Codeword:   '); fprintf('%d ', codeword); fprintf('\n\n');
    
    %% ====================================================================
    %% TEST SCENARIO 1: INJECTING 1 ERROR
    %% ====================================================================
    fprintf('====================================================\n');
    fprintf('TEST 1: Injecting 1 Error\n');
    fprintf('====================================================\n');
    
    r1 = codeword;
    err_pos1 = 4;   % Index in MATLAB (1-based index)
    err_val1 = 99;  % Random error magnitude
    r1(err_pos1) = bitxor(r1(err_pos1), err_val1);
    
    [decoded1, ok1] = rs_decoder(r1, n, k, t, EXP, LOG);
    
    fprintf('\n[Result 1] Decoded Message: '); fprintf('%d ', decoded1); fprintf('\n');
    if ok1 && all(decoded1 == msg)
        fprintf('>>> TEST 1 PASSED: Single error successfully fixed!\n\n');
    else
        fprintf('>>> TEST 1 FAILED!\n\n');
    end

    %% ====================================================================
    %% TEST SCENARIO 2: INJECTING 2 ERRORS
    %% ====================================================================
    fprintf('====================================================\n');
    fprintf('TEST 2: Injecting 2 Errors\n');
    fprintf('====================================================\n');
    
    r2 = codeword;
    err_pos2_a = 2;   err_val2_a = 45;
    err_pos2_b = 10;  err_val2_b = 130;
    
    r2(err_pos2_a) = bitxor(r2(err_pos2_a), err_val2_a);
    r2(err_pos2_b) = bitxor(r2(err_pos2_b), err_val2_b);
    
    [decoded2, ok2] = rs_decoder(r2, n, k, t, EXP, LOG);
    
    fprintf('\n[Result 2] Decoded Message: '); fprintf('%d ', decoded2); fprintf('\n');
    if ok2 && all(decoded2 == msg)
        fprintf('>>> TEST 2 PASSED: Double errors successfully fixed!\n\n');
    else
        fprintf('>>> TEST 2 FAILED!\n\n');
    end
end

function [EXP, LOG] = generate_gf256_tables()
EXP = zeros(1, 256, 'uint16'); LOG = zeros(1, 256, 'uint16');
val = 1;
for i = 0:254
    EXP(i+1) = val; LOG(val+1) = i;
    val = bitshift(val, 1);
    if val >= 256, val = bitxor(val, 285); end
end
EXP(256) = EXP(1);
end
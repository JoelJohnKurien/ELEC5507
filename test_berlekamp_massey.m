function test_berlekamp_massey()
    %% 1. Setup GF(256) Tables (Standard RS primitive polynomial: x^8 + x^4 + x^3 + x^2 + 1)
    [EXP, LOG] = generate_gf256_tables();

    %% 2. Define RS Code Parameters
    % Let's assume a code with t = 4 (can correct up to 4 errors).
    % Number of syndrome coefficients np = 2*t = 8.
    t = 2;
    np = 2*t; 
    
    %% 3. Generate a Test Case (Simulate 2 Errors)
    % Let's inject errors at index 3 and index 10 (0-based or 1-based depending on your convention)
    % For standard RS, Syndrome S_k = sum( Error_j * alpha^(j * k) )
    % Let's put an error of magnitude 5 at position 3, and magnitude 12 at position 10.
    pos1 = 2;  val1 = 5;
    pos2 = 10; val2 = 12;
    
    syn = zeros(1, np, 'uint8');
    for ni = 1:np
        % ni corresponds to the syndrome index (usually 1 to 2t)
        term1 = gf256_mult(val1, EXP(mod(pos1 * ni, 255) + 1), EXP, LOG);
        term2 = gf256_mult(val2, EXP(mod(pos2 * ni, 255) + 1), EXP, LOG);
        syn(ni) = bitxor(term1, term2);
        syn(ni) = term1;
    end
    
    fprintf('Generated Syndromes: '); fprintf('%d ', syn); fprintf('\n\n');

    %% 4. Run YOUR Berlekamp-Massey Implementation
    C = zeros(1, np + 2, 'uint8'); C(1) = 1;
    B = zeros(1, np + 2, 'uint8'); B(1) = 1;
    LL = 0; m = 1; b = uint8(1);
    
    for ni = 1:np
        d = syn(ni);
        for i = 1:LL
            if i+1<=numel(C) && ni-i >= 1
                d = bitxor(d, gf256_mult(C(i+1), syn(ni-i), EXP, LOG));
            end
        end
        
        if d == 0
            m = m+1;
        elseif 2*LL < ni
            T = C;
            sc = gf256_div(d, b, EXP, LOG);
            for i = 0:LL
                idx_c = i+m+1;
                if idx_c > numel(C)
                    C(idx_c) = 0; 
                end
                C(idx_c) = bitxor(C(idx_c), gf256_mult(sc, B(i+1), EXP, LOG));
            end
            %     if i-m+2<=numel(B) && i+1<=numel(C)
            %         C(i+1) = bitxor(C(i+1), gf256_mult(sc, B(i-m+2), EXP, LOG));
            %     end
            % end
            LL = ni-LL;
            B = T;
            b = d;
            m = 1;
        else
            sc = gf256_div(d, b, EXP, LOG);
            for i = 0:LL
                idx_C = i + m + 1;
                if idx_C > numel(C)
                    C(idx_C) = 0;
                end
                C(idx_C) = bitxor(C(idx_C), gf256_mult(sc, B(i+1), EXP, LOG));
            end
            % for i = m:t
            %     if i-m+2<=numel(B) && i+1<=numel(C)
            %         C(i+1) = bitxor(C(i+1), gf256_mult(sc, B(i-m+2), EXP, LOG));
            %     end
            % end
            m = m+1;
        end
    end

    if numel(C) > t+1
        C = C(1:t+1);
    end
    
    %% 5. Verification Block
    fprintf('\n----------------------------------------\n');
    fprintf('Final Degree of C(x), LL = %d\n', LL);
    fprintf('Final Error Locator Polynomial C(x): '); fprintf('%d ', C); fprintf('\n');
    
    % Test 1: Degree Check
    % We injected 2 errors, so the degree LL must be exactly 2.
    if LL == 2
        fprintf('=> PASS: Correct polynomial degree (LL = 2).\n');
    else
        fprintf('=> FAIL: Expected degree 2, got %d.\n', LL);
    end
    
    % Test 2: Chien Search / Root Check
    % C(x) = C(1) + C(2)*x + C(3)*x^2 + ...
    % The roots of C(x) must be alpha^(-pos1) and alpha^(-pos2)
    % This means if we evaluate C(x) at x = alpha^(-pos), it must equal 0.
    % Note: alpha^(-pos) is equivalent to alpha^(255 - pos)
    
    root1_valid = evaluate_poly(C, 255 - pos1, EXP, LOG) == 0;
    root2_valid = evaluate_poly(C, 255 - pos2, EXP, LOG) == 0;
    
    if root1_valid
        fprintf('=> PASS: C(x) successfully targets error positions %d\n', pos1);
    else
        fprintf('=> FAIL: C(x) does not zero out at the error locations.\n');
    end

    root1_val = evaluate_poly(C, 255 - pos1, EXP, LOG);
    root2_val = evaluate_poly(C, 255 - pos2, EXP, LOG);

    root1_valid = (root1_val == 0);
    root2_valid = (root2_val == 0);

    if root1_valid
        fprintf('=> PASS: C(x) successfully targets error positions %d and %d!\n', pos1, pos2);
    else
        fprintf('=> FAIL: C(x) evaluated to [%d, %d] instead of [0, 0].\n', root1_val, root2_val);
    end
end

%% --- Helper Functions for the Test Environment ---

function val = evaluate_poly(C, exp_power, EXP, LOG)
    % Evaluates polynomial C at x = alpha^(exp_power) using Horner's method
    val = uint8(0);
    
    % Safely find the value of alpha^exp_power
    target_power = mod(exp_power, 255);
    x_val = uint8(EXP(target_power + 1));
    
    % Horner's method: work backwards from highest degree coefficient to lowest
    for i = numel(C):-1:1
        val = bitxor(gf256_mult(val, x_val, EXP, LOG), C(i));
    end
end

function [EXP, LOG] = generate_gf256_tables()
    % Generates EXP and LOG tables for Galois Field 2^8
    % Primitive polynomial: x^8 + x^4 + x^3 + x^2 + 1 (0x11D)
    EXP = zeros(1, 256, 'uint16');
    LOG = zeros(1, 256, 'uint16');
    val = 1;
    for i = 0:254
        EXP(i+1) = val;
        LOG(val+1) = i;
        val = bitshift(val, 1);
        if val >= 256
            val = bitxor(val, 285); % 285 = 0x11D
        end
    end
    EXP(256) = EXP(1); % Wrap around for easy indexing
end

% function z = gf256_mult(x, y, EXP, LOG)
%     if x == 0 || y == 0
%         z = uint8(0);
%     else
%         idx = mod(LOG(double(x)+1) + LOG(double(y)+1), 255);
%         z = uint8(EXP(idx+1));
%     end
% end
% 
% function z = gf256_div(x, y, EXP, LOG)
%     if x == 0
%         z = uint8(0);
%     elseif y == 0
%         error('Division by zero in GF');
%     else
%         diff = int16(LOG(double(x)+1)) - int16(LOG(double(y)+1));
%         idx = mod(diff, 255);
%         if idx < 0, idx = idx + 255; end
%         z = uint8(EXP(idx+1));
%     end
% end
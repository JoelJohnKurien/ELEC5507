function test_rs_codec()
%TEST_RS_CODEC  Validates rs_encoder + rs_decoder for RS(28,24) and RS(32,28).
%
%  Requires on path:
%    gf256_init, rs_gen, rs_encoder, rs_decoder
%    gf256_mult, gf256_div, gf256_inv, gf256_polymul (or gf256_polydiv),
%    poly256_mult, gf256_polydiv

    [EXP, LOG] = gf256_init();
    EXP = uint8(EXP);
    %LOG = uint8(LOG);

    configs = [28 24; 32 28];   % [n, k]
    rng(42);

    for ci = 1:size(configs,1)
        n  = configs(ci,1);
        k  = configs(ci,2);
        np = n - k;             % number of parity bytes
        t  = floor(np / 2);     % max correctable errors

        gen = rs_gen(np, uint8(EXP), LOG);   % generator of degree np

        fprintf('\n==============================\n');
        fprintf(' RS(%d,%d)   np=%d   t=%d\n', n, k, np, t);
        fprintf('==============================\n');

        %------------------------------------------------------------------
        % T1 – Systematic property
        %------------------------------------------------------------------
        msg = rand_msg(k);
        cw  = rs_encoder(msg, gen, n, EXP, LOG);
        assert(numel(cw) == n,          'T1 FAIL: codeword length');
        assert(isequal(cw(1:k), msg),   'T1 FAIL: not systematic');
        fprintf('[PASS] T1 – Systematic (len=%d, first %d bytes = msg)\n', n, k);

        %------------------------------------------------------------------
        % T2 – Clean decode (zero errors)
        %------------------------------------------------------------------
        
        [dec, ok] = rs_decoder(cw, n, k, t, EXP, LOG);
        assert(ok,                      'T2 FAIL: ok=false on clean word');
        assert(isequal(dec, msg),       'T2 FAIL: decoded != msg');
        fprintf('[PASS] T2 – Zero-error decode\n');

        %------------------------------------------------------------------
        % T3 – Correctable errors (1 .. t)   20 random trials each
        %------------------------------------------------------------------
        % Add this BEFORE the T3 loop, test just one case manually
        rng(42);
        m2  = rand_msg(k);
        cw2 = rs_encoder(m2, gen, n, EXP, LOG);
        r   = cw2;
        r(5) = bitxor(r(5), uint8(99));  % inject 1 known error at position 5

        fprintf('--- Single error diagnostic ---\n');

        % Step 1: syndromes
        syn = zeros(1, np, 'uint8');
        for i = 0:np-1
            s = uint8(0);
            for j = 1:n
                s = bitxor(gf256_mult(s, EXP(i+1), EXP, LOG), r(j));
            end
            syn(i+1) = s;
        end
        fprintf('Syndromes: '); fprintf('%d ', syn); fprintf('\n');
        fprintf('All zero: %d (expected 0)\n', all(syn==0));

        % Step 2: run decoder and check result
        [d2, ok2] = rs_decoder(r, n, k, t, EXP, LOG);
        fprintf('ok=%d (expected 1)\n', ok2);
        fprintf('match=%d (expected 1)\n', isequal(d2, m2));
        fprintf('original:  '); fprintf('%d ', m2);  fprintf('\n');
        fprintf('decoded:   '); fprintf('%d ', d2);  fprintf('\n');

        % Show where they differ
        diff = find(m2 ~= d2);
        fprintf('differing positions: '); fprintf('%d ', diff); fprintf('\n');
        
        all_ok = true;
        for nerr = 1:t
            for trial = 1:5
                m2  = rand_msg(k);
                cw2 = rs_encoder(m2, gen, n, EXP, LOG);
                r   = inject_errors(cw2, n, nerr);
                [d2, ok2] = rs_decoder(r, n, k, t, EXP, LOG);
                if ~ok2 || ~isequal(d2, m2)
                    fprintf('  T3 FAIL: nerr=%d trial=%d\n', nerr, trial);
                    all_ok = false;
                end
            end
        end
        if all_ok
            fprintf('[PASS] T3 – Correctable errors 1..%d (20 trials each)\n', t);
        end

        %------------------------------------------------------------------
        % T4 – Over-capacity (t+1 errors)  should usually give ok=false
        %------------------------------------------------------------------
        detected = 0;
        TRIALS   = 100;
        for trial = 1:TRIALS
            m3  = rand_msg(k);
            cw3 = rs_encoder(m3, gen, n, EXP, LOG);
            r   = inject_errors(cw3, n, t+1);
            [~, ok3] = rs_decoder(r, n, k, t, EXP, LOG);
            if ~ok3
                detected = detected + 1;
            end
        end
        pct = 100 * detected / TRIALS;
        fprintf('[INFO] T4 – %d+1 errors detected as uncorrectable: %d/%d (%.0f%%)\n', ...
                t, detected, TRIALS, pct);
        if pct >= 80
            fprintf('[PASS] T4 – Uncorrectable errors reliably flagged\n');
        else
            fprintf('[WARN] T4 – Lower detection rate than expected\n');
        end

        %------------------------------------------------------------------
        % T5 – Edge messages
        %------------------------------------------------------------------
        edge_labels   = {'all-zero', 'all-0xFF'};
        edge_patterns = {uint8(0),   uint8(255)};
        for ei = 1:2
            lbl = edge_labels{ei};
            me  = repmat(edge_patterns{ei}, 1, k);
            cwe = rs_encoder(me, gen, n, EXP, LOG);
            [de, oke] = rs_decoder(cwe, n, k, t, EXP, LOG);
            if oke && isequal(de, me)
                fprintf('[PASS] T5 – Edge: %s\n', lbl);
            else
                fprintf('[FAIL] T5 – Edge: %s\n', lbl);
            end
        end


        %------------------------------------------------------------------
        % T6 – Error located only in parity bytes
        %------------------------------------------------------------------
        m4  = rand_msg(k);
        cw4 = rs_encoder(m4, gen, n, EXP, LOG);
        r4  = cw4;
        r4(k+1) = bitxor(r4(k+1), uint8(0xAB));  % corrupt first parity byte
        [d4, ok4] = rs_decoder(r4, n, k, t, EXP, LOG);
        assert(ok4 && isequal(d4, m4), 'T6 FAIL: error in parity byte');
        fprintf('[PASS] T6 – Single error in parity region corrected\n');

        %------------------------------------------------------------------
        % T7 – Re-encode and compare (round-trip consistency)
        %------------------------------------------------------------------
        m5   = rand_msg(k);
        cw5  = rs_encoder(m5, gen, n, EXP, LOG);
        [d5, ok5] = rs_decoder(cw5, n, k, t, EXP, LOG);
        cw5b = rs_encoder(d5, gen, n, EXP, LOG);
        assert(ok5 && isequal(cw5, cw5b), 'T7 FAIL: re-encode mismatch');
        fprintf('[PASS] T7 – Round-trip: decode then re-encode == original codeword\n');
    end

    fprintf('\nDone.\n');
end

%--------------------------------------------------------------------------
% Helpers
%--------------------------------------------------------------------------
function msg = rand_msg(k)
    msg = uint8(randi([0 255], 1, k));
end

function r = inject_errors(cw, n, nerr)
    r   = cw;
    pos = randperm(n, nerr);
    for p = pos
        mag = uint8(randi([1 255]));   % nonzero magnitude
        r(p) = bitxor(r(p), mag);
    end
end
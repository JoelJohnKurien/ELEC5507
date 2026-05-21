% =========================================================
% Concatenated RS System: RS(28,24) -> 28x28 Interleaver -> RS(32,28)
% BSC simulation + analytical comparison
% =========================================================

n1 = 28; k1 = 24; t1 = (n1-k1)/2;   % Outer RS(28,24), t1=2
n2 = 32; k2 = 28; t2 = (n2-k2)/2;   % Inner RS(32,28), t2=2

% Extended p range so BER sweeps from ~10^-1 down to ~10^-5
p = [0.001, 0.003, 0.005, 0.008, 0.01, 0.015, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07];

block_size = 500;   % number of blocks per p value

[EXP, LOG] = gf256_init();
gen1 = rs_gen(t1, EXP, LOG);
gen2 = rs_gen(t2, EXP, LOG);

simulate_FER = zeros(size(p));
simulate_BER = zeros(size(p));
analyze_FER  = zeros(size(p));
analyze_BER  = zeros(size(p));

fprintf('=====================================================================\n');
fprintf('   RS CONCATENATED SYSTEM: RS(28,24)->Interleaver->RS(32,28) on BSC  \n');
fprintf('=====================================================================\n');
fprintf('%-6s | %-11s | %-11s | %-11s | %-11s\n', ...
        'p', 'Sim FER', 'Ana FER', 'Sim BER', 'Ana BER');
fprintf('---------------------------------------------------------------------\n');

for idx = 1:numel(p)
    p_val = p(idx);

    total_frames   = 0;
    failed_frames  = 0;
    total_msg_bits = 0;
    wrong_msg_bits = 0;

    for blk = 1:block_size

        % --- OUTER ENCODING ---
        % 28 independent outer codewords, each with k1=24 message symbols
        msg_blocks = randi([0,255], 28, k1, 'uint8');   % 28 x 24
        outer_cw   = zeros(28, n1, 'uint8');             % 28 x 28

        for i = 1:28
            outer_cw(i,:) = rs_encoder(msg_blocks(i,:), gen1, n1, EXP, LOG);
        end

        % --- 28x28 BLOCK INTERLEAVER (write row, read column) ---
        % outer_cw is 28 rows x 28 cols  -> transpose to read columns as rows
        interleaved = outer_cw';   % 28 x 28  (each row is one inner-encoder input)

        % --- INNER ENCODING ---
        % 28 inner codewords, each with k2=28 message symbols (one column of interleaver)
        inner_cw = zeros(28, n2, 'uint8');   % 28 x 32

        for i = 1:28
            inner_cw(i,:) = rs_encoder(interleaved(i,:), gen2, n2, EXP, LOG);
        end

        % --- BSC CHANNEL ---
        byte_bits  = bytes_to_bits(inner_cw);              % bit-level representation
        error_mask = rand(size(byte_bits)) < p_val;
        rx_bits    = bitxor(byte_bits, error_mask);
        received_inner = bits_to_bytes(rx_bits, 28, n2);   % 28 x 32

        % --- INNER DECODING ---
        decoded_inner = zeros(28, k2, 'uint8');   % 28 x 28

        for i = 1:28
            [dec_col, ~] = rs_decoder(received_inner(i,:), n2, k2, t2, EXP, LOG);
            docoded_inner(i, :) = dec_col.';
        end

        % --- DE-INTERLEAVER (column write, row read  =  transpose back) ---
        deinterleaved = decoded_inner';   % 28 x 28  (each row is one outer-decoder input)

        % --- OUTER DECODING ---
        for i = 1:28
            total_frames = total_frames + 1;

            [result, ok] = rs_decoder(deinterleaved(i,:), n1, k1, t1, EXP, LOG);

            % BER: count bit errors in the k1 MESSAGE symbols only
            true_bits = bytes_to_bits(msg_blocks(i,:));
            est_bits  = bytes_to_bits(result);
            bit_errors = sum(true_bits ~= est_bits);

            total_msg_bits = total_msg_bits + numel(true_bits);
            wrong_msg_bits = wrong_msg_bits + bit_errors;

            % FER: frame failed if decoder signals failure
            if ~ok || any(bit_errors > 0)
                failed_frames = failed_frames + 1;
            end
        end
    end

    simulate_FER(idx) = failed_frames / total_frames;
    simulate_BER(idx) = wrong_msg_bits / total_msg_bits;

    % --- ANALYTICAL CALCULATION ---
    % 1) Bit error prob -> byte (GF256 symbol) error prob on BSC
    p_byte = 1 - (1 - p_val)^8;

    % 2) Prob that inner RS(32,28) t2=2 FAILS to decode one symbol (symbol error after inner decode)
    %    = prob of more than t2 symbol errors in n2=32 received symbols
    p_inner_fail = 0;
    for i = (t2+1):n2
        p_inner_fail = p_inner_fail + nchoosek(n2,i) * (p_byte^i) * ((1-p_byte)^(n2-i));
    end

    % 3) After de-interleaving the 28x28 block, each outer codeword symbol came
    %    from a different inner codeword -> symbol errors are independent
    %    Prob that outer RS(28,24) t1=2 FAILS = prob of more than t1 symbol errors in n1=28
    p_frame = 0;
    for j = (t1+1):n1
        p_frame = p_frame + nchoosek(n1,j) * (p_inner_fail^j) * ((1-p_inner_fail)^(n1-j));
    end
    analyze_FER(idx) = min(p_frame, 1);

    % 4) Analytical BER: expected number of symbol errors that slip through outer decoder
    %    divided by total message symbols, scaled to bits (each GF256 symbol ~ 8 bits,
    %    assuming uniform: expected wrong bits per erroneous symbol = 128/255 * 8 / 8 = 128/255)
    avg_sym_errors = 0;
    for j = (t1+1):n1
        avg_sym_errors = avg_sym_errors + j * nchoosek(n1,j) * (p_inner_fail^j) * ((1-p_inner_fail)^(n1-j));
    end
    % Normalise by message symbols k1, then scale for bit errors per symbol
    analyze_BER(idx) = min((avg_sym_errors / k1) * (128/255), 0.5);

    fprintf('%0.3f  | %-11.2e | %-11.2e | %-11.2e | %-11.2e\n', ...
        p_val, simulate_FER(idx), analyze_FER(idx), simulate_BER(idx), analyze_BER(idx));
end

% =========================================================
% PLOT
% =========================================================
figure('Color', [1 1 1]);

loglog(p, analyze_FER, 'b-',  'LineWidth', 2);            hold on;
loglog(p, simulate_FER, 'bs', 'MarkerSize', 6, 'MarkerFaceColor', 'b');
loglog(p, analyze_BER,  'r--','LineWidth', 2);
loglog(p, simulate_BER, 'rx', 'MarkerSize', 8, 'LineWidth', 2);

grid on; box on;
set(gca, 'GridLineStyle', ':', 'MinorGridLineStyle', ':');

xlabel('Channel Bit Transition Probability (p)');
ylabel('Error Probability');
title({'Concatenated Code: RS(28,24) \rightarrow 28\times28 Interleaver \rightarrow RS(32,28)', ...
       'BSC Simulation vs Analytical'});

ylim([1e-6, 1]);
xlim([p(1)*0.9, p(end)*1.1]);

legend('Analytical FER', 'Simulated FER', 'Analytical BER', 'Simulated BER', ...
       'Location', 'SouthEast');
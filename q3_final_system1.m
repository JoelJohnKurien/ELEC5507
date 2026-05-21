function q3_final_system1()
    rng(42);
    %% 1. System Parameters
    n1 = 28; k1 = 24; t1 = (n1-k1)/2;   % Outer RS(28,24), t1=2
    n2 = 32; k2 = 28; t2 = (n2-k2)/2;   % Inner RS(32,28), t2=2

    % Evaluation range for the BSC bit error rate
    p = [0.001, 0.003, 0.005, 0.008, 0.01, 0.015, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07];
    block_size = 500;   

    [EXP, LOG] = gf256_init();
    gen1 = rs_gen(t1, EXP, LOG);
    gen2 = rs_gen(t2, EXP, LOG);

    simulate_FER = zeros(size(p)); simulate_BER = zeros(size(p));
    analyze_FER  = zeros(size(p)); analyze_BER  = zeros(size(p));

    % Verify code structure before running the simulation loop
    run_architecture_sanity_check(gen1, gen2, n1, n2, k1, EXP, LOG);

    fprintf('=====================================================================\n');
    fprintf('   RS CONCATENATED SYSTEM: RS(28,24)->Interleaver->RS(32,28) on BSC  \n');
    fprintf('=====================================================================\n');
    fprintf('%-6s | %-11s | %-11s | %-11s | %-11s\n', 'p', 'Sim FER', 'Ana FER', 'Sim BER', 'Ana BER');
    fprintf('---------------------------------------------------------------------\n');

    %% 2. Simulation Loop
    for idx = 1:numel(p)
        p_val = p(idx);
        total_frames   = 0; failed_frames  = 0;
        total_msg_bits = 0; wrong_msg_bits = 0;
        
        for blk = 1:block_size
            % --- OUTER ENCODING ---
            msg_blocks = randi([0,255], 28, k1, 'uint8');   
            outer_cw   = zeros(28, n1, 'uint8');             
            for i = 1:28
                outer_cw(i,:) = rs_encoder(msg_blocks(i,:), gen1, n1, EXP, LOG);
            end
            
            % --- BLOCK INTERLEAVER (Write Rows, Read Columns) ---
            interleaved = outer_cw';   
            
            % --- INNER ENCODING ---
            inner_cw = zeros(28, n2, 'uint8');   
            for i = 1:28
                inner_cw(i,:) = rs_encoder(interleaved(i,:), gen2, n2, EXP, LOG);
            end
            
            % --- BSC CHANNEL NOISE LAYER ---
            channel_bit_stream = bytes_to_bits(inner_cw);              
            error_mask = rand(size(channel_bit_stream)) < p_val;
            rx_bit_stream = bitxor(channel_bit_stream, double(error_mask));
            received_inner = bits_to_bytes(rx_bit_stream, 28, n2);
            
            % --- INNER DECODING ---
            decoded_inner = zeros(28, k2, 'uint8');   
            for i = 1:28
                [decoded_inner(i,:), ~] = rs_decoder(received_inner(i,:), n2, k2, t2, EXP, LOG);
            end
            
            % --- DE-INTERLEAVER (Write Columns, Read Rows) ---
            deinterleaved = decoded_inner';   
            
            % --- OUTER DECODING & STATISTICS ---
            for i = 1:28
                total_frames = total_frames + 1;
                [result, ~] = rs_decoder(deinterleaved(i,:), n1, k1, t1, EXP, LOG);
                
                true_bits = bytes_to_bits(msg_blocks(i,:));
                est_bits  = bytes_to_bits(result);
                
                bit_errors = sum(true_bits ~= est_bits);
                total_msg_bits = total_msg_bits + numel(true_bits);
                wrong_msg_bits = wrong_msg_bits + bit_errors;
                
                if bit_errors > 0
                    failed_frames = failed_frames + 1;
                end
            end
        end
        
        simulate_FER(idx) = failed_frames / total_frames;
        simulate_BER(idx) = wrong_msg_bits / total_msg_bits;
        
        %% 3. Corrected Analytical Reference Calculations
        p_byte = 1 - (1 - p_val)^8;
        
        % Probability of inner codeword failure
        p_inner_fail = 0;
        for i = (t2+1):n2
            p_inner_fail = p_inner_fail + nchoosek(n2,i) * (p_byte^i) * ((1-p_byte)^(n2-i));
        end
        
        % Probability of outer codeword frame error
        p_frame = 0;
        for j = (t1+1):n1
            p_frame = p_frame + nchoosek(n1,j) * (p_inner_fail^j) * ((1-p_inner_fail)^(n1-j));
        end
        analyze_FER(idx) = min(p_frame, 1);
        
        % Expected residual symbol errors after outer decoding
        avg_sym_errors = 0;
        for j = (t1+1):n1
            avg_sym_errors = avg_sym_errors + j * nchoosek(n1,j) * (p_inner_fail^j) * ((1-p_inner_fail)^(n1-j));
        end
        
        % Normalize by payload k1 and scale to bit error distribution
        analyze_BER(idx) = min((avg_sym_errors / k1) * (128/255), 0.5);
        
        fprintf('%0.3f  | %-11.2e | %-11.2e | %-11.2e | %-11.2e\n', ...
            p_val, simulate_FER(idx), analyze_FER(idx), simulate_BER(idx), analyze_BER(idx));
    end

    %% 4. Execution Plot
    figure('Color', [1 1 1]);
    loglog(p, analyze_FER, 'b-',  'LineWidth', 2);            hold on;
    loglog(p, simulate_FER, 'bs', 'MarkerSize', 6, 'MarkerFaceColor', 'b');
    loglog(p, analyze_BER,  'r--','LineWidth', 2);
    loglog(p, simulate_BER, 'rx', 'MarkerSize', 8, 'LineWidth', 2);
    grid on; box on;
    set(gca, 'GridLineStyle', ':', 'MinorGridLineStyle', ':');
    xlabel('Channel Bit Transition Probability (p)');
    ylabel('Error Probability');
    title({'Concatenated RS Performance over BSC', 'Simulation vs Analytical'});
    ylim([1e-6, 1]);
    xlim([p(1)*0.9, p(end)*1.1]);
    legend('Analytical FER', 'Simulated FER', 'Analytical BER', 'Simulated BER', 'Location', 'SouthEast');
end

%% =====================================================================
%% LOCAL HELPER FUNCTIONS (Row-Major Conversion Alignment)
%% =====================================================================

% function bits = bytes_to_bits(bytes)
%     % Transpose matrix first to pull elements row-by-row
%     bytes_t = bytes';
%     flat_bytes = double(bytes_t(:));
%     bits_matrix = rem(floor(flat_bytes * (2.^(7:-1:0))), 2);
%     bits_t = bits_matrix';
%     bits = bits_t(:); 
% end
% 
% function bytes = bits_to_bytes(bits, rows, cols)
%     bits_matrix = reshape(bits, 8, []).';
%     powers = 2.^(7:-1:0);
%     flat_bytes = uint8(bits_matrix * powers.');
%     % Reconstruct along column depth first, then transpose back to [rows x cols]
%     bytes = reshape(flat_bytes, cols, rows).';
% end

function run_architecture_sanity_check(gen1, gen2, n1, n2, k1, EXP, LOG)
    test_msg = randi([0,255], 28, k1, 'uint8');
    test_outer = zeros(28, n1, 'uint8');
    for i = 1:28
        test_outer(i,:) = rs_encoder(test_msg(i,:), gen1, n1, EXP, LOG);
    end
    test_interleave = test_outer';
    test_inner = zeros(28, n2, 'uint8');
    for i = 1:28
        test_inner(i,:) = rs_encoder(test_interleave(i,:), gen2, n2, EXP, LOG);
    end
    
    disp(test_inner);
    test_bits = bytes_to_bits(test_inner);
    disp(size(test_bits))
    test_recovered = bits_to_bytes(test_bits);
    disp(size(test_recovered))
    disp(test_recovered);
    if isequal(test_inner, test_recovered)
        fprintf('\n>>> [SUCCESS] Pipeline architecture confirmed clean and synchronized.\n\n');
    else
        fprintf('\n!!! CRITICAL ARCHITECTURE ERROR !!!\n');
        fprintf('Check row/col configurations in bytes_to_bits and bits_to_bytes.\n\n');
    end
end
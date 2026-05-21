function q4_burst_error_test()
    rng(42);
    n1 = 28; k1 = 24; t1 = (n1-k1)/2;   % Outer RS(28,24), t1=2
    n2 = 32; k2 = 28; t2 = (n2-k2)/2;   % Inner RS(32,28), t2=2
    
    [EXP, LOG] = gf256_init();
    gen1 = rs_gen(t1, EXP, LOG);
    gen2 = rs_gen(t2, EXP, LOG);
    
    % Test burst lengths from 1 bit up to 600 bits
    burst_lengths = 1:20:600; 
    block_size = 100; % Number of blocks to test per burst length
    
    fprintf('====================================================\n');
    fprintf('        BURST ERROR CAPABILITY PERFORMANCE TEST      \n');
    fprintf('====================================================\n');
    fprintf('%-18s | %-12s | %-12s\n', 'Burst Length (Bits)', 'Frame Error Rate', 'Status');
    fprintf('----------------------------------------------------\n');
    
    fer_results = zeros(size(burst_lengths));
    
    %% 2. Simulation Loop
    for idx = 1:numel(burst_lengths)
        B = burst_lengths(idx);
        failed_frames = 0;
        total_frames = 0;
        
        for blk = 1:block_size
            % --- OUTER ENCODING ---
            msg_blocks = randi([0,255], 28, k1, 'uint8');   
            outer_cw   = zeros(28, n1, 'uint8');             
            for i = 1:28
                outer_cw(i,:) = rs_encoder(msg_blocks(i,:), gen1, n1, EXP, LOG);
            end
            
            % --- BLOCK INTERLEAVER ---
            interleaved = outer_cw';   
            
            % --- INNER ENCODING ---
            inner_cw = zeros(28, n2, 'uint8');   
            for i = 1:28
                inner_cw(i,:) = rs_encoder(interleaved(i,:), gen2, n2, EXP, LOG);
            end
            
            % --- 3D BITSTREAM CONVERSION ---
            channel_bit_stream = bytes_to_bits(inner_cw); 
            rx_bit_stream = channel_bit_stream;
            
            % --- CONTIGUOUS BURST INJECTION ---
            % Flatten to easily inject a contiguous burst in the channel
            flat_bits = rx_bit_stream(:);
            total_bits = numel(flat_bits);
            
            % Choose a starting point (e.g., middle of the block)
            start_idx = round((total_bits - B) / 2);
            if start_idx < 1, start_idx = 1; end
            end_idx = start_idx + B - 1;
            
            % Inject pure burst errors (force bit-flips / inversion)
            flat_bits(start_idx:end_idx) = ~flat_bits(start_idx:end_idx);
            
            % Reshape back to the 3D matrix structure
            rx_bit_stream = reshape(flat_bits, size(channel_bit_stream));
            received_inner = bits_to_bytes(rx_bit_stream);
            
            % --- INNER DECODING ---
            decoded_inner = zeros(28, k2, 'uint8');   
            for i = 1:28
                [decoded_inner(i,:), ~] = rs_decoder(received_inner(i,:), n2, k2, t2, EXP, LOG);
            end
            
            % --- DE-INTERLEAVER ---
            deinterleaved = decoded_inner';   
            
            % --- OUTER DECODING & STATISTICS ---
            for i = 1:28
                total_frames = total_frames + 1;
                [result, ~] = rs_decoder(deinterleaved(i,:), n1, k1, t1, EXP, LOG);
                
                true_bits = bytes_to_bits(msg_blocks(i,:));
                est_bits  = bytes_to_bits(result);
                
                if any(true_bits ~= est_bits, 'all')
                    failed_frames = failed_frames + 1;
                end
            end
        end
        
        fer_results(idx) = failed_frames / total_frames;
        
        status = 'CLEAN';
        if fer_results(idx) > 0
            status = '💥 FAILED';
        end
        fprintf('%-18d | %-12.2e | %s\n', B, fer_results(idx), status);
    end
    
    %% 3. Plot Results
    figure('Color', [1 1 1]);
    plot(burst_lengths, fer_results, 'r-o', 'LineWidth', 2, 'MarkerFaceColor', 'r');
    grid on;
    xlabel('Burst Error Length (Bits)');
    ylabel('Frame Error Rate (FER)');
    title('System Resilience to Contiguous Burst Errors');
end
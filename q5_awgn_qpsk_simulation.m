function q5_awgn_qpsk_simulation()
    rng(42);
    %% 1. System Parameters
    n1 = 28; k1 = 24; t1 = (n1-k1)/2;   % Outer RS(28,24)
    n2 = 32; k2 = 28; t2 = (n2-k2)/2;   % Inner RS(32,28)
    
    % Total system code rate R = (24/28) * (28/32) = 24/32 = 0.75
    R_sys = k1 / n2; 
    bits_per_symbol = 2; % QPSK
    
    % Eb/N0 range in dB to cover the target BER span
    EbNo_dB = 1.0:0.5:6.0; 
    block_size = 300; % Number of blocks per SNR point
    
    [EXP, LOG] = gf256_init();
    gen1 = rs_gen(t1, EXP, LOG);
    gen2 = rs_gen(t2, EXP, LOG);
    
    simulate_BER = zeros(size(EbNo_dB));
    simulate_FER = zeros(size(EbNo_dB));
    
    fprintf('=====================================================\n');
    fprintf('       RS CONCATENATED SYSTEM: QPSK OVER AWGN        \n');
    fprintf('=====================================================\n');
    fprintf('%-10s | %-12s | %-12s\n', 'Eb/N0 (dB)', 'Simulated BER', 'Simulated FER');
    fprintf('-----------------------------------------------------\n');
    
    %% 2. Simulation Loop
    for idx = 1:numel(EbNo_dB)
        current_EbNo = EbNo_dB(idx);
        
        % Convert Eb/N0 to Symbol SNR for the channel
        % SNR_sym = Eb/N0 * bits_per_symbol * R_sys
        EbNo_linear = 10^(current_EbNo / 10);
        SNR_sym_linear = EbNo_linear * bits_per_symbol * R_sys;
        SNR_sym_dB = 10 * log10(SNR_sym_linear);
        
        total_frames   = 0; failed_frames  = 0;
        total_msg_bits = 0; wrong_msg_bits = 0;
        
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
            
            % --- BITSTREAM EXTRACTION ---
            tx_bits = bytes_to_bits(inner_cw); 
            
            % --- QPSK MODULATION ---
            % Reshape into pairs for QPSK mapping
            bit_pairs = reshape(tx_bits, 2, []).';
            % Map pairs to symbols: 00->1+j, 01->-1+j, 11->-1-j, 10->1-j (Gray coding)
            mod_symbols = (1 - 2*bit_pairs(:,1)) + 1i*(1 - 2*bit_pairs(:,2));
            % Normalize symbol energy to 1
            mod_symbols = mod_symbols / sqrt(2);
            
            % --- AWGN CHANNEL ---
            rx_symbols = awgn(mod_symbols, SNR_sym_dB, 'measured');
            
            % --- QPSK DEMODULATION (Hard Decision) ---
            rx_bits = zeros(size(bit_pairs));
            rx_bits(:,1) = real(rx_symbols) < 0;
            rx_bits(:,2) = imag(rx_symbols) < 0;
            
            % Reshape back to 3D matrix structure
            rx_bit_stream = reshape(rx_bits.', size(tx_bits));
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
                
                bit_errors = sum(true_bits ~= est_bits, 'all');
                total_msg_bits = total_msg_bits + numel(true_bits);
                wrong_msg_bits = wrong_msg_bits + bit_errors;
                
                if bit_errors > 0
                    failed_frames = failed_frames + 1;
                end
            end
        end
        
        simulate_BER(idx) = wrong_msg_bits / total_msg_bits;
        simulate_FER(idx) = failed_frames / total_frames;
        
        fprintf('%-10.1f | %-12.2e | %-12.2e\n', ...
            current_EbNo, simulate_BER(idx), simulate_FER(idx));
    end
    
    %% 3. Plot Results
    figure('Color', [1 1 1]);
    semilogy(EbNo_dB, simulate_BER, 'r-x', 'LineWidth', 2, 'MarkerSize', 8); hold on;
    semilogy(EbNo_dB, simulate_FER, 'b-s', 'LineWidth', 2, 'MarkerSize', 6);
    grid on; box on;
    xlabel('E_b/N_0 (dB)');
    ylabel('Bit / Frame Error Rate');
    title('Concatenated RS System Performance with QPSK over AWGN');
    legend('Simulated BER', 'Simulated FER', 'Location', 'SouthWest');
    ylim([1e-6, 1]);
end
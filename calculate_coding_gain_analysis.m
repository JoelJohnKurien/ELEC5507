function calculate_coding_gain_analysis()
% Eb/N0 values from your AWGN simulation table
EbNo_sim_dB = [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0]; 
% Corresponding simulated BER data from your command window
BER_sim     = [8.51e-2, 7.29e-2, 6.20e-2, 5.19e-2, 4.20e-2, ...
    3.38e-2, 2.55e-2, 1.76e-2, 9.88e-3, 3.73e-3, 7.71e-4];

target_BER = 1e-5;
fprintf('=================================================================\n');
fprintf('        CODING GAIN ANALYSIS AND CALCULATIONS (BER = 10^-5)      \n');
fprintf('=================================================================\n');

uncoded_EbNo_linear = (sqrt(2) * erfcinv(2 * target_BER))^2 / 2;
uncoded_EbNo_dB = 10 * log10(uncoded_EbNo_linear);

fprintf('1. Uncoded QPSK baseline at BER = 10^-5: %0.2f dB\n', uncoded_EbNo_dB);

x = EbNo_sim_dB(end-1:end);
y = log10(BER_sim(end-1:end));

% Fit a line: log10(BER) = m * EbNo + c
p_fit = polyfit(x, y, 1); 

% Solve for log10(10^-5) = -5
coded_EbNo_dB = (-5 - p_fit(2)) / p_fit(1);

fprintf('2. Estimated Coded System Eb/N0 at BER = 10^-5: %0.2f dB\n', coded_EbNo_dB);

%% 4. Calculate Simulated Coding Gain
simulated_coding_gain = uncoded_EbNo_dB - coded_EbNo_dB;
fprintf('3. Estimated Simulated Coding Gain: %0.2f dB\n\n', simulated_coding_gain);

n1 = 28; k1 = 24;  
n2 = 32; k2 = 28;  

d1 = n1 - k1 + 1;  % 5
d2 = n2 - k2 + 1;  % 5

d_min_sys = d1 * d2; % 25

t_effective = (d_min_sys - 1) / 2; % 12

R_sys = (k1 / n1) * (k2 / n2); 

asymptotic_coding_gain = 10 * log10(R_sys * t_effective);

fprintf('-----------------------------------------------------------------\n');
fprintf('4. Theoretical Asymptotic Coding Gain (Eb/N0 -> Inf): %0.2f dB\n', asymptotic_coding_gain);
fprintf('=================================================================\n');


figure('Color', [1 1 1]);
semilogy(EbNo_sim_dB, BER_sim, 'b-s', 'LineWidth', 2, 'DisplayName', 'Simulated Points'); hold on;

extrap_x = 5.0:0.1:7.0;
extrap_y = 10.^(polyval(p_fit, extrap_x));
semilogy(extrap_x, extrap_y, 'r--', 'LineWidth', 1.5, 'DisplayName', 'Waterfall Extrapolation');

plot(coded_EbNo_dB, target_BER, 'rx', 'MarkerSize', 12, 'LineWidth', 2, 'DisplayName', 'Target BER 10^{-5}');

grid on; box on;
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('Extrapolating Coded System Path to Target BER');
legend('Location', 'SouthWest');
ylim([1e-6, 1]);
end
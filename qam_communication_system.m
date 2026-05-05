clc; clear; close all;

% ---------------- Step 1: Input 12-bit Binary Data ----------------
binData = '111111000000';   % Change as needed (12-bit)

if length(binData) ~= 12 || ~all(ismember(binData, ['0','1']))
    error('Input must be a 12-bit binary string (e.g. ''110101110011'')');
end

% ---------------- Step 2: Separate MSB & LSB ----------------
msb6 = binData(1:6);
lsb6 = binData(7:12);

msb_g1 = msb6(1:3); msb_g2 = msb6(4:6);
lsb_g1 = lsb6(1:3); lsb_g2 = lsb6(4:6);

% ---------------- Step 3: Map 3-bit groups to 8-level voltage ----------------
map3bit = containers.Map({'000','001','010','011','100','101','110','111'}, ...
                         [-7 -5 -3 -1 1 3 5 7]);
V_msb1 = map3bit(msb_g1); V_msb2 = map3bit(msb_g2);
V_lsb1 = map3bit(lsb_g1); V_lsb2 = map3bit(lsb_g2);

inv_map3bit = containers.Map([-7 -5 -3 -1 1 3 5 7], ...
                             {'000','001','010','011','100','101','110','111'});

fprintf('Original Binary      : %s\n', binData);
fprintf('MSB Groups: %s,%s → Voltages [%d,%d]\n', msb_g1, msb_g2, V_msb1, V_msb2);
fprintf('LSB Groups: %s,%s → Voltages [%d,%d]\n', lsb_g1, lsb_g2, V_lsb1, V_lsb2);

% ---------------- Step 4: Time vector ----------------
N = 2048; n = 0:(N-1); x = 2*pi*n / N;

% ---------------- Step 5: Modulate signals ----------------
msb_sig1 = V_msb1 * sin(3*x); msb_sig2 = V_msb2 * cos(3*x);
lsb_sig1 = V_lsb1 * sin(x);   lsb_sig2 = V_lsb2 * cos(x);

msb_combined = msb_sig1 + msb_sig2;
lsb_combined = lsb_sig1 + lsb_sig2;
final_combined = msb_combined + lsb_combined;

% ---------------- Step 6: Plot individual signals ----------------
figure('Name','Individual Signals','NumberTitle','off');
subplot(2,2,1); plot(x, msb_sig1,'LineWidth',1.2); grid on;
title(sprintf('MSB Group1: %s → %d·sin(3x)', msb_g1, V_msb1));
subplot(2,2,2); plot(x, msb_sig2,'LineWidth',1.2); grid on;
title(sprintf('MSB Group2: %s → %d·cos(3x)', msb_g2, V_msb2));
subplot(2,2,3); plot(x, lsb_sig1,'LineWidth',1.2); grid on;
title(sprintf('LSB Group1: %s → %d·sin(x)', lsb_g1, V_lsb1));
subplot(2,2,4); plot(x, lsb_sig2,'LineWidth',1.2); grid on;
title(sprintf('LSB Group2: %s → %d·cos(x)', lsb_g2, V_lsb2));

% ---------------- Step 7: Plot combined MSB/LSB & final ----------------
figure('Name','MSB and LSB Combined','NumberTitle','off');
subplot(2,1,1); plot(x, msb_combined,'k','LineWidth',1.3); grid on;
title('MSB Combined: V1·sin(3x)+V2·cos(3x)');
subplot(2,1,2); plot(x, lsb_combined,'m','LineWidth',1.3); grid on;
title('LSB Combined: V3·sin(x)+V4·cos(x)');

figure('Name','Final Combined Signal','NumberTitle','off');
plot(x, final_combined,'LineWidth',1.4); grid on;
title('Final Combined Signal (MSB + LSB)');

% ---------------- Step 8: FFT magnitude plot with highlighted low/high bins ----------------
Y = fft(final_combined);
fBins = 0:(N-1);
magY = abs(Y);

% Frequency separation masks
maskLow = zeros(1,N); maskHigh = zeros(1,N);
m_low = 1; m_high = 3; bw = 1;
idxsLow = unique([ (m_low+1-bw):(m_low+1+bw), (N-m_low+1-bw):(N-m_low+1+bw) ]);
idxsLow(idxsLow<1 | idxsLow>N) = [];
maskLow(idxsLow) = 1;
idxsHigh = unique([ (m_high+1-bw):(m_high+1+bw), (N-m_high+1-bw):(N-m_high+1+bw) ]);
idxsHigh(idxsHigh<1 | idxsHigh>N) = [];
maskHigh(idxsHigh) = 1;
maskHigh(maskLow & maskHigh) = 0;

figure('Name','FFT Magnitude with Low/High Bins Highlighted','NumberTitle','off','Position',[100 100 900 400]);
subplot(2,1,1);
plot(fBins, magY,'LineWidth',1.2); grid on; hold on;
plot(idxsLow, magY(idxsLow), 'bo','MarkerFaceColor','b');
plot(idxsHigh, magY(idxsHigh), 'ro','MarkerFaceColor','r');
title('FFT Magnitude of Final Combined Signal (Clean)');
xlabel('FFT Bin Index'); ylabel('|Y|');
legend('|Y|','Low-frequency bins','High-frequency bins');
hold off;

subplot(2,1,2);
stem(fBins, maskLow,'b','filled'); hold on;
stem(fBins, maskHigh,'r','filled');
title('Frequency-domain Masks (Blue=Low, Red=High)');
xlabel('FFT Bin Index'); ylabel('Mask Value'); xlim([0 40]); grid on; hold off;

% ---------------- Step 9: Frequency Separation using FFT ----------------
signal_low  = real(ifft(Y .* maskLow));
signal_high = real(ifft(Y .* maskHigh));

figure('Name','Separated Signals','NumberTitle','off');
subplot(2,1,1); plot(x, signal_low,'b','LineWidth',1.4); grid on; title('Low-Freq Component (sin x & cos x)');
subplot(2,1,2); plot(x, signal_high,'r','LineWidth',1.4); grid on; title('High-Freq Component (sin 3x & cos 3x)');

% ---------------- Step 10: QAM Demodulation (Clean) ----------------
carrier1_sin = sin(x); carrier1_cos = cos(x);
carrier2_sin = sin(3*x); carrier2_cos = cos(3*x);

I_low = sum(signal_low .* carrier1_sin)/sum(carrier1_sin.^2);
Q_low = sum(signal_low .* carrier1_cos)/sum(carrier1_cos.^2);
I_high = sum(signal_high .* carrier2_sin)/sum(carrier2_sin.^2);
Q_high = sum(signal_high .* carrier2_cos)/sum(carrier2_cos.^2);

levels = [-7 -5 -3 -1 1 3 5 7];
[~, idx1] = min(abs(levels - I_low));
[~, idx2] = min(abs(levels - Q_low));
[~, idx3] = min(abs(levels - I_high));
[~, idx4] = min(abs(levels - Q_high));

I_low_dec = levels(idx1); Q_low_dec = levels(idx2);
I_high_dec = levels(idx3); Q_high_dec = levels(idx4);

MSB_bits_demod = {inv_map3bit(I_high_dec), inv_map3bit(Q_high_dec)};
LSB_bits_demod = {inv_map3bit(I_low_dec),  inv_map3bit(Q_low_dec)};

recovered_clean = [MSB_bits_demod{1} MSB_bits_demod{2} LSB_bits_demod{1} LSB_bits_demod{2}];

fprintf('\n--- QAM Demodulation (CLEAN) ---\n');
fprintf('Demodulated Voltages (clean):\n  MSB (I,Q) = [ %g , %g ] → [ %d , %d ]\n', ...
        I_high, Q_high, I_high_dec, Q_high_dec);
fprintf('  LSB (I,Q) = [ %g , %g ] → [ %d , %d ]\n', ...
        I_low, Q_low, I_low_dec, Q_low_dec);

fprintf('\n--- Demodulated Binary Data (clean) ---\n');
fprintf('Recovered MSB bits : %s %s\n', MSB_bits_demod{1}, MSB_bits_demod{2});
fprintf('Recovered LSB bits : %s %s\n', LSB_bits_demod{1}, LSB_bits_demod{2});
fprintf('Recovered Binary (clean) : %s\n', recovered_clean);
Recovered_Data = [MSB_bits_demod, LSB_bits_demod];
disp('Recovered Binary Output (concatenated pairs):'); disp(Recovered_Data);

% ---------------- Step 11: Signal Quality Metrics + Noisy ----------------
signal_power = mean(abs(final_combined).^2);
SNR_dB_target = 20;
noise_power_target = signal_power / (10^(SNR_dB_target/10));
noise_std = sqrt(noise_power_target);
rng('shuffle'); noise = noise_std*randn(size(final_combined));
noisy_signal = final_combined + noise;

noise_actual = noisy_signal - final_combined;
noise_power_measured = mean(abs(noise_actual).^2);
SNR_measured_dB = 10*log10(signal_power / noise_power_measured);

peak_power = max(abs(final_combined).^2);
PAPR_dB = 10*log10(peak_power / signal_power);
peak_power_noisy = max(abs(noisy_signal).^2);
PAPR_noisy_dB = 10*log10(peak_power_noisy / mean(abs(noisy_signal).^2));

fprintf('\n--- Signal Quality Metrics ---\n');
fprintf('Signal Power (clean)         : %.6f\n', signal_power);
fprintf('Noise Power (measured)       : %.6f\n', noise_power_measured);
fprintf('Target SNR (dB)              : %.2f dB\n', SNR_dB_target);
fprintf('Measured SNR (dB)            : %.3f dB\n', SNR_measured_dB);
fprintf('Peak Power (clean)           : %.6f\n', peak_power);
fprintf('PAPR (clean)                 : %.3f dB\n', PAPR_dB);
fprintf('PAPR (noisy)                 : %.3f dB\n', PAPR_noisy_dB);

% ---------------- Step 12: Demodulate noisy signal ----------------
Yn = fft(noisy_signal);
signal_low_n  = real(ifft(Yn .* maskLow));
signal_high_n = real(ifft(Yn .* maskHigh));

I_low_n = sum(signal_low_n .* carrier1_sin)/sum(carrier1_sin.^2);
Q_low_n = sum(signal_low_n .* carrier1_cos)/sum(carrier1_cos.^2);
I_high_n = sum(signal_high_n .* carrier2_sin)/sum(carrier2_sin.^2);
Q_high_n = sum(signal_high_n .* carrier2_cos)/sum(carrier2_cos.^2);

[~, idx1n] = min(abs(levels - I_low_n));
[~, idx2n] = min(abs(levels - Q_low_n));
[~, idx3n] = min(abs(levels - I_high_n));
[~, idx4n] = min(abs(levels - Q_high_n));

I_low_dec_n = levels(idx1n); Q_low_dec_n = levels(idx2n);
I_high_dec_n = levels(idx3n); Q_high_dec_n = levels(idx4n);

fprintf('\n--- Demodulated Voltages (NOISY) ---\n');
fprintf('MSB (I,Q) = [ %g , %g ] → [ %d , %d ]\n', I_high_n, Q_high_n, I_high_dec_n, Q_high_dec_n);
fprintf('LSB (I,Q) = [ %g , %g ] → [ %d , %d ]\n', I_low_n, Q_low_n, I_low_dec_n, Q_low_dec_n);

MSB_bits_demod_n = {inv_map3bit(I_high_dec_n), inv_map3bit(Q_high_dec_n)};
LSB_bits_demod_n = {inv_map3bit(I_low_dec_n),  inv_map3bit(Q_low_dec_n)};

recovered_noisy = [MSB_bits_demod_n{1} MSB_bits_demod_n{2} LSB_bits_demod_n{1} LSB_bits_demod_n{2}];
fprintf('\nRecovered Binary (noisy) : %s\n', recovered_noisy);

if length(recovered_noisy) == length(binData)
    bit_errors = sum(recovered_noisy ~= binData);
    BER = bit_errors / length(binData);
    fprintf('Bit errors: %d / %d → BER = %.4f\n', bit_errors, length(binData), BER);
else
    fprintf('Recovered length mismatch - cannot compute BER reliably.\n');
end

% ---------------- Step 13: Plot final clean vs noisy ----------------
figure('Name','Final Clean vs Noisy Signal','NumberTitle','off');
subplot(2,1,1); plot(x, final_combined,'b','LineWidth',1.4); grid on;
title('Final Combined Signal (Clean)'); xlabel('x'); ylabel('Amplitude');
subplot(2,1,2); plot(x, noisy_signal,'r','LineWidth',1.4); grid on;
title(sprintf('Final Combined Signal (Noisy) - Measured SNR ≈ %.2f dB', SNR_measured_dB)); xlabel('x'); ylabel('Amplitude');

% ---------------- Step 14: Constellation Plots ----------------
figure('Name','Constellation Points (Clean)','NumberTitle','off');
plot(I_high, Q_high,'bo','MarkerFaceColor','b','MarkerSize',10); hold on;
plot(I_low, Q_low,'ro','MarkerFaceColor','r','MarkerSize',10);
xlabel('I'); ylabel('Q'); title('Constellation Points (Clean)'); grid on; axis square;
legend('MSB','LSB');

figure('Name','Constellation Points (Noisy)','NumberTitle','off');
plot(I_high_n, Q_high_n,'bo','MarkerFaceColor','b','MarkerSize',10); hold on;
plot(I_low_n, Q_low_n,'ro','MarkerFaceColor','r','MarkerSize',10);
xlabel('I'); ylabel('Q'); title('Constellation Points (Noisy)'); grid on; axis square;
legend('MSB','LSB');

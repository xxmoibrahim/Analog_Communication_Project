function exp2_ssb(xf, Fs, B, Fc, Fs2)
    disp('=== Experiment 2 (SSB) ===');

%% 1. Resample the filtered message signal
[p, q] = rat(Fs2/Fs);
x = resample(xf, p, q);

N = length(x);
t = (0:N-1)'/Fs2;

x = x - mean(x);

fprintf('New sampling frequency = %.0f Hz\n', Fs2);

%% 2. Generate DSB-SC signal
dsb_sc = x .* cos(2*pi*Fc*t);

Nfft = 2^nextpow2(N);
f = (-Nfft/2:Nfft/2-1)'*(Fs2/Nfft);

DSB = fftshift(fft(dsb_sc,Nfft))/N;

figure('Name','DSB-SC Signal');

subplot(2,1,1);
plot(t*1000,dsb_sc);
grid on;
title('DSB-SC Signal - Time Domain');
xlabel('Time (ms)');
ylabel('Amplitude');

subplot(2,1,2);
plot(f/1000,abs(DSB));
grid on;
title('DSB-SC Spectrum');
xlabel('Frequency (kHz)');
ylabel('Magnitude');
xlim([-120 120]);

%% 3. Extract LSB using Ideal Filter
H_ideal = ((f >= Fc-B) & (f <= Fc)) | ...
          ((f >= -Fc) & (f <= -Fc+B));

DSB_F = fftshift(fft(dsb_sc,Nfft));
SSB_F = DSB_F .* H_ideal;

ssb_sc = real(ifft(ifftshift(SSB_F)));
ssb_sc = ssb_sc(1:N);

figure('Name','Ideal LSB Filtering');

subplot(2,1,1);
plot(f/1000,abs(DSB));
grid on;
title('DSB-SC Spectrum Before Filtering');
xlabel('Frequency (kHz)');
ylabel('Magnitude');
xlim([-120 120]);

subplot(2,1,2);
plot(f/1000,abs(SSB_F)/N);
grid on;
title('SSB-SC Spectrum - LSB Only');
xlabel('Frequency (kHz)');
ylabel('Magnitude');
xlim([-120 120]);

%% 4. Coherent Detection - Ideal Filter - Without Noise
mixed = 4 * ssb_sc .* cos(2*pi*Fc*t);

MIX_F = fftshift(fft(mixed,Nfft));

H_LPF = abs(f) <= B;

received_F = MIX_F .* H_LPF;

received = real(ifft(ifftshift(received_F)));
received = received(1:N);

received_audio = resample(received,q,p);
received_audio = received_audio / (max(abs(received_audio)) + eps);

figure('Name','Ideal SSB Coherent Detection');

subplot(2,1,1);
plot(t*1000,received);
grid on;
xlabel('Time (ms)');
ylabel('Amplitude');
title('Received Message - Ideal Filter');

subplot(2,1,2);
plot(f/1000,abs(received_F)/N);
grid on;
xlabel('Frequency (kHz)');
ylabel('Magnitude');
title('Received Message Spectrum');
xlim([-10 10]);

disp('Playing received audio - Ideal Filter');
sound(received_audio,Fs);
pause(length(received_audio)/Fs+1);

%% 5. Practical 4th Order Butterworth Filter
Wn = [(Fc-B)/(Fs2/2), Fc/(Fs2/2)];

[b,a] = butter(4,Wn,'bandpass');

ssb_practical = filter(b,a,dsb_sc);

mixed_practical = 4 * ssb_practical .* cos(2*pi*Fc*t);

MIX_P_F = fftshift(fft(mixed_practical,Nfft));

received_practical_F = MIX_P_F .* H_LPF;

received_practical = real(ifft(ifftshift(received_practical_F)));
received_practical = received_practical(1:N);

received_practical_audio = resample(received_practical,q,p);
received_practical_audio = received_practical_audio / ...
    (max(abs(received_practical_audio)) + eps);

figure('Name','Practical Butterworth Filter');

subplot(2,1,1);
plot(t*1000,ssb_practical);
grid on;
xlabel('Time (ms)');
ylabel('Amplitude');
title('SSB-SC - Butterworth Filter');

subplot(2,1,2);
plot(f/1000,abs(fftshift(fft(ssb_practical,Nfft)))/N);
grid on;
xlabel('Frequency (kHz)');
ylabel('Magnitude');
title('Practical SSB Spectrum');
xlim([-120 120]);

figure('Name','Butterworth Received Signal');

subplot(2,1,1);
plot(t*1000,received_practical);
grid on;
xlabel('Time (ms)');
ylabel('Amplitude');
title('Received Signal - Butterworth Filter');

subplot(2,1,2);
plot(f/1000,abs(received_practical_F)/N);
grid on;
xlabel('Frequency (kHz)');
ylabel('Magnitude');
title('Butterworth Received Spectrum');
xlim([-10 10]);

disp('Playing received audio - Butterworth Filter');
sound(received_practical_audio,Fs);
pause(length(received_practical_audio)/Fs+1);

%% 6. SSB-SC with Noise: SNR = 0, 10, 30 dB
SNR_values = [0 10 30];

noisy_received_all = zeros(N,length(SNR_values));

for k = 1:length(SNR_values)

    snr = SNR_values(k);

    if exist('awgn','file') == 2
        noisy_ssb = awgn(ssb_sc,snr,'measured');
    else
        signal_power = mean(ssb_sc.^2);
        noise_power = signal_power / (10^(snr/10));

        noise = sqrt(noise_power)*randn(size(ssb_sc));
        noisy_ssb = ssb_sc + noise;
    end

    noisy_mixed = 4 * noisy_ssb .* cos(2*pi*Fc*t);

    noisy_F = fftshift(fft(noisy_mixed,Nfft));

    noisy_received_F = noisy_F .* H_LPF;

    noisy_received = real(ifft(ifftshift(noisy_received_F)));
    noisy_received = noisy_received(1:N);

    noisy_received_all(:,k) = noisy_received;

    noisy_audio = resample(noisy_received,q,p);
    noisy_audio = noisy_audio / (max(abs(noisy_audio)) + eps);

    figure('Name',['SSB Reception - SNR ',num2str(snr),' dB']);

    subplot(2,1,1);
    plot(t*1000,noisy_received);
    grid on;
    xlabel('Time (ms)');
    ylabel('Amplitude');
    title(['Received Signal - SNR = ',num2str(snr),' dB']);

    subplot(2,1,2);
    plot(f/1000,abs(noisy_received_F)/N);
    grid on;
    xlabel('Frequency (kHz)');
    ylabel('Magnitude');
    title(['Received Spectrum - SNR = ',num2str(snr),' dB']);
    xlim([-10 10]);

    fprintf('Playing SSB received signal at SNR = %d dB\n',snr);

    sound(noisy_audio,Fs);
    pause(length(noisy_audio)/Fs+1);

end

%% 7. Generate SSB-TC using Ideal Filter
A = 2*max(abs(x));

ssb_tc = ssb_sc + A*cos(2*pi*Fc*t);

figure('Name','SSB-TC Signal');

subplot(2,1,1);
plot(t*1000,ssb_tc);
grid on;
xlabel('Time (ms)');
ylabel('Amplitude');
title('SSB-TC Signal - Time Domain');

subplot(2,1,2);
plot(f/1000,abs(fftshift(fft(ssb_tc,Nfft)))/N);
grid on;
xlabel('Frequency (kHz)');
ylabel('Magnitude');
title('SSB-TC Spectrum');
xlim([-120 120]);

%% 8. Envelope Detection - Without Noise
envelope = abs(hilbert(ssb_tc));

received_tc = envelope - A;

received_tc_audio = resample(received_tc,q,p);
received_tc_audio = received_tc_audio / ...
    (max(abs(received_tc_audio)) + eps);

figure('Name','SSB-TC Envelope Detection');

subplot(2,1,1);
plot(t*1000,envelope);
grid on;
xlabel('Time (ms)');
ylabel('Amplitude');
title('SSB-TC Envelope');

subplot(2,1,2);
plot(t*1000,received_tc);
grid on;
xlabel('Time (ms)');
ylabel('Amplitude');
title('Received Message - Envelope Detector');

disp('Playing SSB-TC received audio');
sound(received_tc_audio,Fs);
pause(length(received_tc_audio)/Fs+1);

%% 9. Display and Save Results
fprintf('\n========== SSB Final Results ==========\n');

fprintf('Maximum message amplitude = %.6f\n',max(abs(x)));
fprintf('DC Bias A = %.6f\n',A);
fprintf('DSB-SC maximum amplitude = %.6f\n',max(abs(dsb_sc)));
fprintf('SSB-SC maximum amplitude = %.6f\n',max(abs(ssb_sc)));
fprintf('SSB-TC maximum amplitude = %.6f\n',max(abs(ssb_tc)));

end
function exp3_fm(xf, Fs, B, Fc, Fs2)
    disp('=== Experiment 3 (FM) ===');

    %% ------------NBFM/WBFM signal generation--------------------

    [p, q] = rat(Fs2/Fs);                % 500000/48000 = 125/12
    m  = resample(xf, p, q);             % Message at 500 kHz -> Fs2
    Nm = length(m);                      % Length of m
    t  = (0:Nm-1)' / Fs2;                % Time vector after resample
    int_m  = cumsum(m) / Fs2;            %%integartion to m(t) but it is summation as it is discrete 

    m_max   = max(abs(m));
    kf_wb_min = B / m_max;         
  

  fprintf('\nWBFM kf range:\n');
  fprintf('%.2f < kf Hz/V\n', kf_wb_min);

   kf_nb = str2double(input('Enter kf for NBFM: ', 's'));

   while isnan(kf_nb) || kf_nb <= 0
    disp('Invalid input');
    kf_nb = str2double(input('Enter kf for NBFM: ', 's'));
   end

  kf_wb = str2double(input('Enter kf for WBFM: ', 's'));

  while isnan(kf_wb) || kf_wb <= kf_wb_min 

    disp('Invalid kf. Enter a value within the displayed range.');

    kf_wb = str2double(input('Enter kf for WBFM: ', 's'));

  end


    Ac = str2double(input('Enter Carrier Amplitude: ', 's')); %%get Carrier Amplitude from user
    while isnan(Ac) || Ac <= 0
        disp('Invalid input');
        Ac = str2double(input('Enter Carrier Amplitude: ', 's'));
    end

    
    phi_nb = 2 * pi * kf_nb * int_m;     %%phi for Narrow band 
    phi_wb = 2 * pi * kf_wb * int_m;     %%phi for wide band

    U_NBFM = Ac * cos(2*pi* Fc * t +phi_nb);    %% signal generation of narrow band 
    U_WBFM = Ac * cos(2*pi* Fc * t +phi_wb);    %% signal generation of wide band 

   
    %%NBFM plotting
    figure('Name','Exp-3 FM Spectrum');
    subplot(2,2,1); plot(t, U_NBFM); grid on  
    title('NBFM (Time)'); xlabel('t (s)');  %%plot time domain
    xlim([2 2.0002]);
    subplot(2,2,2);
    plot_spec(U_NBFM, Fs2);     %%plot spectrum 
    xlim([-120 120]);
    title('NBFM Spectrum');

    %%WBFM plotting
    subplot(2,2,3); plot(t, U_WBFM); grid on
    title('WBFM (Time)'); xlabel('t (s)');
    xlim([2 2.0002]);
    subplot(2,2,4);
    plot_spec(U_WBFM, Fs2);
    xlim([-120 120]);
    title('WBFM Spectrum');

    %%Zoomed Spectrum 
    figure('Name','Exp-3 FM Spectrum (Zoomed)');

    subplot(2,1,1);
    plot_spec(U_NBFM, Fs2);
    xlim([80 120]);
    title('NBFM Spectrum (Zoomed)');

    subplot(2,1,2);
    plot_spec(U_WBFM, Fs2);
    xlim([80 120]);
    title('WBFM Spectrum (Zoomed)');


    %% NBFM AND WBFM WITH VARIED SNR
   snrs = [0 10 30];
   U_NBFM_noisy = zeros(Nm, numel(snrs));
   U_WBFM_noisy = zeros(Nm, numel(snrs));

figure('Name', 'Exp-3 FM Noisy Spectrum (dB)');
for k = 1:numel(snrs)
  % Add AWGN after FM modulation (channel noise)
    U_NBFM_noisy(:, k) = awgn(U_NBFM, snrs(k), 'measured');
    U_WBFM_noisy(:, k) = awgn(U_WBFM, snrs(k), 'measured');

    % NBFM spectrum in dB
    subplot(numel(snrs), 2, 2*k - 1);
    plot_spec_db(U_NBFM_noisy(:, k), Fs2);
    xlim([-160 160]);
    title(sprintf('NBFM Spectrum (SNR = %d dB)', snrs(k)));

    % WBFM spectrum in dB
    subplot(numel(snrs), 2, 2*k);
    plot_spec_db(U_WBFM_noisy(:, k), Fs2);
    xlim([-160 160]);
    title(sprintf('WBFM Spectrum (SNR = %d dB)', snrs(k)));
end

%% Demodulation
d_NBFM = diff(U_NBFM);
env_NBFM = abs(hilbert(d_NBFM));
msg_NBFM = env_NBFM - mean(env_NBFM);

d_WBFM = diff(U_WBFM);
env_WBFM = abs(hilbert(d_WBFM));
msg_WBFM = env_WBFM - mean(env_WBFM);

[p2, q2] = rat(Fs/Fs2);
full_NBFM = resample(msg_NBFM, p2, q2);
full_WBFM = resample(msg_WBFM, p2, q2);

t_full = (0:length(full_NBFM)-1)' / Fs;

trim2 = round(0.5*Fs);
audio_NBFM = full_NBFM(trim2:end-trim2);
audio_WBFM = full_WBFM(trim2:end-trim2);
t_audio = t_full(trim2:end-trim2);
t_audio = t_audio - t_audio(1);

audio_NBFM = audio_NBFM / max(abs(audio_NBFM));
audio_WBFM = audio_WBFM / max(abs(audio_WBFM));

figure('Name','Exp-3 FM Demodulation');

subplot(2,2,1);
plot(t_audio, audio_NBFM); grid on;
title('NBFM demodulated (time)');
xlabel('t (s)'); ylabel('Amplitude');
xlim([0 10]);

subplot(2,2,2);
plot_spec(audio_NBFM, Fs);
title('NBFM demodulated spectrum');
xlim([-20 20]);

subplot(2,2,3);
plot(t_audio, audio_WBFM); grid on;
title('WBFM demodulated (time)');
xlabel('t (s)'); ylabel('Amplitude');
xlim([0 10]);

subplot(2,2,4);
plot_spec(audio_WBFM, Fs);
title('WBFM demodulated spectrum');
xlim([-20 20]);

disp('Playing Demodulated NBFM audio...');
sound(audio_NBFM, Fs);
pause(length(audio_NBFM)/Fs + 1);

disp('Playing Demodulated WBFM audio...');
sound(audio_WBFM, Fs);
pause(length(audio_WBFM)/Fs + 1);
end
%% ---------- Helper function ----------
function plot_spec(sig, Fs)
    N = length(sig);
    f = ((0:N-1)' - floor(N/2)) * Fs/N;
    plot(f/1000, abs(fftshift(fft(sig)))/N); grid on
    xlabel('f (kHz)'); ylabel('|S(f)|');
end
function plot_spec_db(sig, Fs)
    N = length(sig);
    f = ((0:N-1)' - floor(N/2)) * Fs/N;
    plot(f/1000, 20*log10(abs(fftshift(fft(sig)))/N + eps)); grid on
    xlabel('f (kHz)'); ylabel('|S(f)| (dB)');
    ylim([-120 0]);
end
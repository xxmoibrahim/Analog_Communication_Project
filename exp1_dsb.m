function exp1_dsb(xf, Fs, B, Fc, Fs2)
% EXP1_DSB Experiment 1: Double Sideband Modulation (DSB-TC & DSB-SC)

    disp('=== Running Experiment 1: DSB Modulation ===');
    N = length(xf);

    %% 5) Modulation (DSB-SC and DSB-TC)
    [p, q] = rat(Fs2/Fs);                % 500000/48000 = 125/12
    m  = resample(xf, p, q);             % Message at 500 kHz -> Fs2
    Nm = length(m);                      % Length of m
    t  = (0:Nm-1)' / Fs2;                % Time vector after resample
    c  = cos(2*pi*Fc*t);                 % Carrier

    A    = 2 * max(abs(m));              % DC bias = 2*max -> mu = 0.5 -> (used in DSB-TC)
    mu   = max(abs(m)) / A;              % mu = 0.5 -> Modulation Index Case (Under-Modulation)
    s_sc = m .* c;                       % DSB-SC   Equation
    s_tc = (A + m) .* c;                 % DSB-TC   Equation
    fprintf('Modulation index mu = %.2f\n', mu);

    figure('Name', 'Exp 1 - Step 5: Modulated signals');
    subplot(2,2,1); plot(t, s_sc); grid on
    title('DSB-SC (Time)'); xlabel('t (s)');
    subplot(2,2,2); plot_spec(s_sc, Fs2);
    title('DSB-SC (Spectrum)');
    subplot(2,2,3); plot(t, s_tc); grid on
    title('DSB-TC (Time)'); xlabel('t (s)');
    subplot(2,2,4); plot_spec(s_tc, Fs2);
    title('DSB-TC (Spectrum)');

    %% 6) Envelope detector (noise free)
    env_sc = abs(hilbert(s_sc));         % = |m(t)| Distorted
    env_tc = abs(hilbert(s_tc));         % = A + m(t)

    %% 7) Back to audio rate, plot, play
    rx_sc = resample(env_sc, q, p);      % Back to 48 kHz
    rx_tc = resample(env_tc, q, p);      % Back to 48 kHz
    rx_tc = rx_tc - mean(rx_tc);         % Remove DC bias A

    tt = (0:length(rx_tc)-1)' / Fs;
    figure('Name', 'Exp 1 - Step 7: Envelope detector output');
    subplot(3,1,1); plot((0:N-1)/Fs, xf); grid on; title('Original filtered message');
    subplot(3,1,2); plot(tt, rx_tc); grid on; title('Envelope detector, DSB-TC (message recovered)');
    subplot(3,1,3); plot(tt, rx_sc); grid on; title('Envelope detector, DSB-SC (|m(t)|, distorted)');
    xlabel('t (s)');

    disp('Playing envelope-detected DSB-TC...');
    sound(rx_tc / max(abs(rx_tc)), Fs); pause(length(rx_tc)/Fs + 1);

    rx_sc_audio = rx_sc - mean(rx_sc);   % Remove DC offset
    disp('Playing envelope-detected DSB-SC...');
    sound(rx_sc_audio / max(abs(rx_sc_audio)), Fs); pause(length(rx_sc_audio)/Fs + 1);

    %% 8) Coherent detection of DSB-SC with SNR = 0, 10, 30 dB
    snrs = [0 10 30];
    for k = 1:numel(snrs)
        r = awgn(s_sc, snrs(k), 'measured');         % Noisy received signal
        d = coherent_detect(r, t, Fc, 0, Fs2, B);    % Multiply by carrier + LPF
        y = resample(d, q, p);                       % Back to 48 kHz

        figure('Name', sprintf('Exp 1 - Step 8: Coherent detection, SNR = %d dB', snrs(k)));
        subplot(2,1,1); plot((0:length(y)-1)/Fs, y); grid on
        title(sprintf('Received message (time), SNR = %d dB', snrs(k))); xlabel('t (s)');
        subplot(2,1,2); plot_spec(y, Fs); title('Received message spectrum');

        fprintf('Playing coherent detection, SNR = %d dB\n', snrs(k));
        sound(y / max(abs(y)), Fs); pause(length(y)/Fs + 1);
    end

    %% 9) Frequency error: local oscillator at 100.1 kHz (Beating effect)
    Fc_err = 100.1e3; 
    d      = coherent_detect(s_sc, t, Fc_err, 0, Fs2, B);     % m(t) * cos(2 * pi * Delta_f * t)
    y_f    = resample(d, q, p);
    L      = min(length(y_f), length(xf));                    % Match signal lengths after resampling
    err_f  = xf(1:L) - y_f(1:L);
    fprintf('Frequency error: normalized MSE = %.3f\n', mean(err_f.^2) / mean(xf(1:L).^2));

    figure('Name', 'Exp 1 - Step 9: Frequency error');
    subplot(3,1,1); plot((0:L-1)/Fs, xf(1:L)); grid on; title('Original message');
    subplot(3,1,2); plot((0:L-1)/Fs, y_f(1:L)); grid on; title('Coherent output with \Deltaf = 100 Hz');
    subplot(3,1,3); plot((0:L-1)/Fs, err_f); grid on; title('Error'); xlabel('t (s)');
    disp('Playing output with frequency error...');
    sound(y_f / max(abs(y_f)), Fs); pause(length(y_f)/Fs + 1);

    %% 10) Phase error: 20 degrees
    phi       = 20 * pi/180;                                       % Convert 20 degrees to radians
    d         = coherent_detect(s_sc, t, Fc, phi, Fs2, B);
    y_p       = resample(d, q, p);
    L         = min(length(y_p), length(xf));                      % Exact Length after resample
    rms_ratio = sqrt(mean(y_p(1:L).^2)) / sqrt(mean(xf(1:L).^2));  % Measured amplitude attenuation (theoretically = cos(phi))
    fprintf('Phase error: RMS amplitude ratio = %.3f (cos(phi) = %.3f)\n', rms_ratio, cos(phi));

    figure('Name', 'Exp 1 - Step 10: Phase error');
    subplot(2,1,1); plot((0:L-1)/Fs, xf(1:L)); grid on;
    title('Original message');
    subplot(2,1,2); plot((0:L-1)/Fs, y_p(1:L)); grid on;
    title('Coherent output with 20^\circ phase error (scaled by cos\phi)'); xlabel('t (s)');
    disp('Playing output with phase error...');
    sound(y_p, Fs);
end

%% ---------- Helper functions ----------
function plot_spec(sig, Fs)
    N = length(sig);
    f = ((0:N-1)' - floor(N/2)) * Fs/N;
    plot(f/1000, abs(fftshift(fft(sig)))/N); grid on
    xlabel('f (kHz)'); ylabel('|S(f)|');
end

function y = ideal_lpf(x, Fs, Bw)
    N = length(x);
    f = ((0:N-1)' - floor(N/2)) * Fs/N;
    X = fftshift(fft(x));
    y = real(ifft(ifftshift(X .* (abs(f) <= Bw))));
end

function m = coherent_detect(r, t, Fc_local, phase, Fs_hi, Bw)
    v = 2 * r .* cos(2*pi*Fc_local*t + phase);  % Factor of 2 compensates for the 1/2 from cos^2(wc*t)
    m = ideal_lpf(v, Fs_hi, Bw);
end
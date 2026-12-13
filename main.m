clear; clc; close all;

%% Choose Experiment (1: DSB, 2: SSB, 3: FM)

exp_choice = input('Choose experiment (1: DSB, 2: SSB, 3: FM): ');

if ~ismember(exp_choice, [1, 2, 3])
    error('Invalid Choice Please choose 1 (DSB), 2 (SSB), or 3 (FM).');
end

%% Audio File Specs
audioFile = 'eric.wav';                % Attached audio file
B         = 4000;                      % Message bandwidth (4 kHz)
Fc        = 100000;                    % Carrier frequency (100 kHz)
Fs2       = 5 * Fc;                    % Simulation sampling frequency (500 kHz)

%% Steps 1-4: Read audio, ideal LPF (BW = 4 kHz), plot & play (Shared)
[x, Fs] = audioread(audioFile);        % Fs = 48 kHz
x = x(:, 1);                           % Make it mono
N = length(x);
f = ((0:N-1)' - floor(N/2)) * Fs/N;    % Frequency axis (Hz) -> Shift to match fftshift
T = (0:N-1)' / Fs;                     % Time axis (s)
X = fftshift(fft(x));

figure('Name', 'Steps 1-3: Original and Filtered Signal');
subplot(2,2,1); plot(T, x); grid on
title('Original signal (time)'); xlabel('t (s)'); ylabel('Amplitude');
subplot(2,2,2); plot(f/1000, abs(X)/N); grid on
title('Original spectrum'); xlabel('f (kHz)'); ylabel('|X(f)|');

% Ideal low-pass filter: remove everything above 4 kHz
H  = abs(f) <= B;                      % Return ones when <= 4kHz , Return zero OW
Xf = X .* H;                           % Obtain Filtered Signal in Freq Domain

xf_complex = ifft(ifftshift(Xf));
xf = real(xf_complex);                 % Obtain Filtered Signal in Time Domain

subplot(2,2,3); plot(T, xf); grid on
title('Filtered signal (time), BW = 4 kHz'); xlabel('t (s)'); ylabel('Amplitude');
subplot(2,2,4); plot(f/1000, abs(Xf)/N); grid on
title('Filtered spectrum'); xlabel('f (kHz)'); ylabel('|X_f(f)|');

% Play filtered audio
disp('Playing filtered audio...');
sound(xf, Fs);
pause(length(xf)/Fs + 1);

%% Run Selected Experiment
switch exp_choice
    case 1
        exp1_dsb(xf, Fs, B, Fc, Fs2);
    case 2
        exp2_ssb(xf, Fs, B, Fc, Fs2);
    case 3
        exp3_fm(xf, Fs, B, Fc, Fs2);
end
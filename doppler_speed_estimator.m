
clc;
clear;
close all;
rng(1);

% ---------- SETTINGS ----------
use_real = false;      % false = simulated signal, true = your recording+-*
play_audio = true;     % true = play the audio when the results appear
fs = 16000;            % sampling frequency (Hz)
f0 = 3000;             % tone played by the source (Hz)
c  = 343;              % speed of sound (m/s)
t_rest = 3;            % seconds the source stands still at the start
Tf  = 0.25;            % FFT frame length (s)
pad = 16;              % zero-padding factor (Exp 5)
hw  = 150;             % look for the peak in f0 +/- hw (Hz)

% ---------- 1. THE SIGNAL ----------
if use_real
    [y, fs] = audioread('vehicle_motorcycle.wav');   % your recording
    y_play = y;  fs_play = fs;         % keep the original audio so we can play it at the end
    y = mean(y, 2)';                   % stereo -> mono row
    y = y - mean(y);                   % remove DC offset
    y = decimate(y, 4);                % lowpass + downsample (avoids aliasing, Exp 1)
    fs = fs/4;
    c = 331.3 + 0.606*28;              % speed of sound at 28 degrees C


else
    % Source starts 15 m from the mic, stands still for 3 s, speeds up to 1.5 m/s,
    % then walks past the mic, 1 m to its side.
    t = 0:1/fs:24-(1/fs);
    speed = 1.5*min(max(t-3, 0), 1);             % still -> 1 s ramp -> 1.5 m/s
    x = -15 + cumsum(speed)/fs;                  % position (m), mic at x = 0
    r = sqrt(x.^2 + 1);                          % distance to the mic
    vr_true = -(x./r).*speed;                    % true speed toward the mic (ground truth)
    f_true = f0*c./(c - vr_true);                % Doppler formula
    y = sin(2*pi*cumsum(f_true)/fs)./r;          % tone whose frequency follows f_true (Exp 1)
    y = y + 0.1*sqrt(mean(y.^2))*randn(size(y)); % white noise, 20 dB SNR
    y_play = y(:);  fs_play = fs;                % the simulated tone can be played too
end


% ---------- 2. BANDPASS FILTERS AROUND THE TONE ----------
kp = 1;                            % passband ripple (dB)
ks = 40;                           % stopband attenuation (dB)
wp = 2*(f0 + [-300 300])/fs;       % passband edges, normalised (Exp 9)
ws = 2*(f0 + [-800 800])/fs;       % stopband edges

% Butterworth IIR 
[N, wc] = buttord(wp, ws, kp, ks);
[b_iir, a_iir] = butter(N, wc);

% Hamming-window FIR
Nfir = 107;
alpha = (Nfir-1)/2;
n = 0:Nfir-1;
eps = 0.001;
wc1 = 2*pi*(f0-550)/fs;
wc2 = 2*pi*(f0+550)/fs;
hd = (sin(wc2*(n-alpha+eps)) - sin(wc1*(n-alpha+eps)))./(pi*(n-alpha+eps));
b_fir = (hd(:).*hamming(Nfir))';

figure; freqz(b_iir, a_iir, 1024, fs); title('Butterworth bandpass')
figure; freqz(b_fir, 1, 1024, fs);     title('Hamming FIR bandpass')

% ---------- 3. FILTER, FIND THE PEAK, CONVERT TO SPEED ----------
names = ["no filter", "Butterworth", "FIR"];
signals = {y, filter(b_iir, a_iir, y), filter(b_fir, 1, y)};     % Exp 10
for k = 1:3
    [tc, f] = track_frequency(signals{k}, fs, Tf, pad, f0, hw);
    f_rest = mean(f(tc < t_rest - 0.5));      % tone frequency measured while the source is still
    V(k,:) = c*(1 - f_rest./f);               % Doppler formula
end

% ---------- 4. RESULTS ----------
figure
plot(tc, V')
hold on
grid on
xlabel('Time (s)'); ylabel('Speed toward the mic (m/s)'); title('Estimated speed')

if use_real
    legend(names)
    seg = [6 10 NaN; 14 18 NaN];
    for s = 1:size(seg, 1)
        in = tc >= seg(s,1) & tc <= seg(s,2);
        est = mean(abs(V(:,in)), 2);
        v_video = seg(s,3)/(seg(s,2) - seg(s,1));
        if isnan(v_video)
            fprintf('segment %d (%g-%g s): estimates %.2f / %.2f / %.2f m/s\n', ...
                    s, seg(s,1), seg(s,2), est);
        else
            fprintf('segment %d: video %.2f m/s, estimates %.2f / %.2f / %.2f m/s\n', ...
                    s, v_video, est);
        end
    end

else
    plot(t, vr_true, 'k', 'LineWidth', 2)
    legend([names "truth"])
    ix = round(tc*fs) + 1;                        % frame centre -> sample number
    ok = tc > t_rest + 1.5 & abs(x(ix)) > 4;      % moving, and more than 4 m from the mic
    for k = 1:3
        err = sqrt(mean((V(k,ok) - vr_true(ix(ok))).^2));
        fprintf('%-12s RMS error = %.4f m/s\n', names(k), err);
    end
end

% ---------- 5. PLAY THE AUDIO ----------
fprintf('\nFormula used: v = c*(1 - f0/f_obs)   (moving source, fixed microphone)\n');
if play_audio
    drawnow;                                         % show the plots first
    sound(y_play/max(abs(y_play(:))), fs_play);      % play the file that was just analysed
end

%% ============================== FUNCTION ================================
function [tc, f] = track_frequency(y, fs, Tf, pad, f0, hw)
% Cut the signal into frames, take a zero-padded FFT of each frame (Exp 4, 5)
% and return the frequency of the strongest peak near f0.
L = round(Tf*fs);                      % samples per frame
hop = round(L/2);                      % frames overlap by 50%
w = hanning(L)';                       % window
Nfft = 2^nextpow2(L*pad);              % zero-padded FFT length
fa = (0:Nfft-1)*fs/Nfft;               % frequency axis in Hz (as in Exp 4)
band = abs(fa - f0) <= hw;             % only look near the tone
starts = 1:hop:length(y)-L+1;
f = zeros(size(starts));
for i = 1:length(starts)
    frame = y(starts(i):starts(i)+L-1).*w;
    X = abs(fft(frame, Nfft));
    [~, k] = max(X.*band);             % strongest bin inside the band
    f(i) = fa(k);
end
tc = (starts - 1 + L/2)/fs;            % centre time of each frame
end

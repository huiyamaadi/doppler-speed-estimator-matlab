# doppler-speed-estimator-matlab
MATLAB estimator for the speed of a moving sound source from the Doppler shift of a 3 kHz tone, using bandpass filtering and FFT peak tracking.
# Doppler Speed Estimator (MATLAB)

Estimates the speed of a moving sound source from the Doppler shift of a single tone, using one fixed microphone. The whole chain is in MATLAB: raw audio in, speed-versus-time curve out.

Developed as a DSP system-level design project (23ECE283) at Amrita School of Engineering, Bengaluru, October 2026.

## How it works

A source plays a 3 kHz tone. Its frequency is measured while it stands still, then the moving signal is processed in four steps:

1. **Signal input**: a simulated tone that follows the true Doppler shift of a source walking past the microphone (with white noise), or a recorded audio file (converted to mono, DC offset removed, decimated by 4).
2. **Bandpass filtering**: three options are compared: no filter, a Butterworth IIR filter, and a 107-tap Hamming-window FIR filter. Both filters pass 3000 ± 300 Hz.
3. **Frequency tracking**: the signal is cut into 0.25 s frames with 50% overlap. Each frame gets a Hann window and a 16x zero-padded FFT, and the strongest peak within ±150 Hz of the tone gives the observed frequency.
4. **Speed conversion**: for a moving source and fixed microphone,

   `v = c (1 - f0 / f_obs)`

   where `c` is the speed of sound, `f0` is the tone frequency measured at rest, and `f_obs` is the tracked frequency.

Zero-padding reduces the FFT bin spacing from 4 Hz to 0.244 Hz, which gives a speed resolution of about 0.03 m/s.

## Design parameters

| Parameter | Value |
|---|---|
| Sampling frequency (simulation) | 16 kHz |
| Source tone | 3000 Hz |
| Speed of sound | 343 m/s (331.3 + 0.606 T at 28 °C for the recording) |
| Frame length | 0.25 s (4000 samples) |
| Zero-padding factor | 16 (FFT length 65536) |
| Peak search width | ±150 Hz |
| Passband / stopband | 3000 ± 300 Hz / 3000 ± 800 Hz |

## Results

**Simulated source** (true speed known, 20 dB SNR): RMS speed error of **0.084 m/s** for all three options (no filter, Butterworth, FIR). At this SNR the error is set mainly by the frequency step, so filtering matters more at lower SNR or with a wider search band.

**Real recording**: estimated speed compared with the speed timed from video.

| Segment | Time (s) | Video (m/s) | Estimate (m/s) |
|---|---|---|---|
| 1 | 6 - 10 | 1.50 | 1.49 |
| 2 | 14 - 18 | 1.50 | 1.39 |

All three processing options gave the same estimates in both segments.

![Estimated speed compared with true speed](docs/images/speed_estimate.png)

## Requirements

- MATLAB with the Signal Processing Toolbox (the script uses `buttord` and `butter`)

## Usage

1. Open `doppler_speed_estimator.m` in MATLAB.
2. In the settings section at the top, choose simulated or recorded input. For a recording, set the path to your audio file and the time of the stationary part.
3. Run the script. It plots the filter responses and the estimated speed for each option, prints the RMS error (simulation) or the comparison with video (recording), and can play back the processed audio.

## Repository structure

```
doppler-speed-estimator-matlab/
├── doppler_speed_estimator.m    main script (includes the track_frequency function)
├── docs/
│   ├── Doppler_Speed_Estimator_Report.pdf
│   └── images/
│       └── speed_estimate.png
└── README.md
```

## Limitations

- The source must emit a single steady tone.
- Only the speed component along the line to the microphone is measured.
- The speed of sound is assumed constant during a test.
- The tone frequency must be measured while the source is stationary at the start of each recording.

# Report

The full report, with the derivation, filter design, code and results, is in [Doppler_Speed_Estimator_Project_Report.pdf](https://github.com/user-attachments/files/36313353/Doppler_Speed_Estimator_Project_Report.pdf)





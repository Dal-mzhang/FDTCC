# Fast double-difference cross-correlation (FDTCC)

Original implementation: Min Liu and Miao Zhang.

MiniSEED-only revision: Miao Zhang, with assistance from Codex.

FDTCC measures phase differential travel times between selected earthquake pairs. The output can be used by hypoDD, GrowClust and other compatible relocation programs. This revision uses MiniSEED 2 waveforms exclusively; it does not read, convert or write SAC waveforms.

## Detailed changes from the original version

The comparison below uses the original GitHub version at [commit 86b4992](https://github.com/Dal-mzhang/FDTCC/tree/86b49929fadf82f9fd6a1c7b9b584d4a9da7697a). The waveform-input row describes the current MiniSEED-only revision; the original SAC reader is no longer included.

| Area | Change and effect |
|---|---|
| SNR | The original code divides signal power by noise power without checking for a zero denominator. The revised kernel skips the affected phase measurement if either event has zero noise power, nonfinite signal or noise power, or an empty SNR window on a selected component. Individual zero-valued samples are allowed when the noise window still has positive total power. |
| SNR threshold for S | Each event must exceed the configured threshold. With E+N, the code uses the mean of the two component SNRs for each event. With one component, it uses that component's SNR. A failure on a selected component rejects that S measurement, including when Z is also present; Z is not substituted to bypass a failed SNR check. |
| Correlation | P and S use double-precision waveform products, reject zero-energy normalization windows, and search both endpoints of the permitted lag interval. These changes affect very small or large amplitudes and shifts at the positive search limit. The original point-count expression could omit that positive endpoint; the revision uses `Npoint = 2 * ref_shift`. |
| Catalogs and picks | Event pairs and phase picks are matched by catalog ID. Sparse IDs are supported, duplicate catalog IDs and unknown IDs in pair headers produce errors, and pick storage grows with the number of observed phases. |
| Travel times | The code checks the table dimensions and spacing against the supplied grid parameters, indexes the actual grid, and reports out-of-range lookups. It also handles REAL tables whose first distance node is one grid step from zero. |
| MiniSEED input and filtering | Waveform reads check sample intervals and require complete analysis-window coverage, including filter padding. Gaps and missing edge samples make the affected component unavailable. No SAC waveforms or intermediate waveform copies are created. The taper handles short traces for which its rounded taper length is zero. |
| Daily timing | Absolute daily pick times and window bounds use double precision. Sample offsets are computed relative to MiniSEED UTC timestamps, correcting observed late-day sample-alignment errors at higher sampling rates. |
| Command line and build | The revision checks input records, option arguments and dimensions. The Makefile supports configurable compiler, SAC DSP and OpenMP settings, including Apple Clang with Homebrew libomp, and creates the library output directory during the build. SAC libraries are retained for filtering mathematics, not waveform file I/O. |

### Separate filters for SNR and cross-correlation

With bandpass filtering enabled, FDTCC preprocesses each P or S window once and applies two Butterworth filters with the corners specified by `-B`. A two-pole, one-pass filter supplies the samples for the signal-to-noise power ratio. This avoids backward filter ringing from the arrival entering the pre-pick noise window. A four-pole, two-pass filter supplies the samples for cross-correlation. With filtering disabled, both calculations use the original waveform samples.

For event pair 1–7, the demo's 2–8 Hz settings now retain **B918 P at a differential time of 0.0932 s and a reported correlation of 0.94**. The four previously accepted rows keep their differential times and correlations. The bundled `Demo/dt.cc` includes the additional measurement.

## Parameters

```text
-F: 0 = daily recordings; 1 = event-cut recordings
-B: low/high bandpass corners in Hz; -1/-1 disables filtering
-C: three 0/1 switches for explicit event.sel, dt.ct and phase.dat paths
-W: P-before/P-after/P-max-shift/S-before/S-after/S-max-shift (seconds)
-D: sample interval/minimum correlation/minimum SNR/maximum absolute differential time
-G: horizontal range (degrees)/depth range (km)/distance step (degrees)/depth step (km)
```

All numeric inputs must be finite. Filter corners must lie strictly between zero and Nyquist and be ordered. The sample interval must match the waveform data. Event pairs are matched by catalog ID, including sparse IDs. A duplicate catalog ID, unknown pair ID, ambiguous station, conflicting phase pick or invalid travel-time grid is an error.

## Component selection

P uses the shared Z component. S uses both E and N if shared by the two events; otherwise it uses the one shared horizontal; otherwise it uses shared Z at the S pick. With no shared component, the S measurement is omitted. Missing coverage, gaps and incompatible records make the affected component unavailable.

For E+N, compute each component's normalized signed correlation, average the two correlations at each lag, and select the largest absolute average. Single-component S and P select the largest absolute normalized correlation. The reported coefficient is nonnegative, so opposite waveform polarity can still produce a strong measurement. Both endpoints of the permitted lag search are included. The S-P separation may shorten the P-after or S-before window to limit phase contamination.

The component-selection priority is based on availability, before SNR rejection. A selected horizontal with undefined or insufficient SNR rejects the S measurement; Z is not substituted merely to bypass that failed SNR check.

## SNR and filtering

Each selected component must have positive finite noise power and finite signal power. With E+N, each event must pass the threshold on the mean of its two component SNRs. A single component uses its own SNR. Empty noise/signal windows and zero noise power reject the affected measurement. Individual zero-valued samples are allowed.

With filtering enabled, each padded window is demeaned, detrended and tapered. A two-pole, one-pass Butterworth filter supplies SNR samples, avoiding backward ringing into the pre-arrival noise. A four-pole, two-pass Butterworth filter supplies correlation samples. The existing SAC DSP library implements these filters, but no SAC waveform I/O code is present in the reader or compiled kernel sources.

## Timing and data integrity

MiniSEED UTC timestamps and catalog origins define the sample alignment. Absolute daily pick times and window bounds use double precision. The reader computes sample offsets relative to each record's start using the original sample rate. This corrects the higher-rate, late-day rounding problem in the former single-precision daily cutting path. No resampling, response removal or rotation is performed inside FDTCC.

Source segments must share one sample grid and sample rate for each channel. Identical overlaps are accepted; conflicting overlaps are errors. Gaps remain gaps, and every padded window requires complete coverage. Waveform values are represented as float32 for the existing C/DSP correlation calculations; nonfinite or overflowing values are rejected. Files are decoded once for each physical input folder within a run and retained in memory.

## Reproducible comparisons

Hold catalogs, observed picks, candidate pairs, travel-time tables and parameters fixed when comparing input readers or versions. Changes to an upstream locator or arrival ordering can change downstream relocation membership independently of waveform format. The bundled reference `Demo/dt.cc` is reproduced byte for byte by the direct MiniSEED demo.

Run the Python demo and tests with the active ObsPy interpreter:

```sh
make -C src
python3 Demo/runFDTCC.py
python3 tests/test_release.py
python3 tests/s_components.py
```

## Citation

If using FDTCC in research, cite:

- Multistage Nucleation of the 2021 Yangbi MS 6.4 Earthquake and Its Foreshocks. Journal of Geophysical Research: Solid Earth (2022). https://doi.org/10.1029/2022JB024091
- Investigation of the 2013 Eryuan, Yunnan, China MS 5.5 Earthquake Sequence: Aftershock Migration, Seismogenic Structure and Hazard Implication. Tectonophysics (2022). https://doi.org/10.1016/j.tecto.2022.229445

For the LOC-FLOW workflow: LOC-FLOW: An End-to-End Machine-Learning-Based High-Precision Earthquake Location Workflow. Seismological Research Letters (2022). https://doi.org/10.1785/0220220019

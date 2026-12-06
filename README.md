# FDTCC: direct MiniSEED input

FDTCC computes waveform cross-correlation differential times for earthquake relocation. This edition reads **MiniSEED 2 only** through ObsPy and passes analysis windows to the C correlation kernel in memory. It creates no SAC waveforms or intermediate waveform copies. Daily and event-cut recordings use the same command-line interface.

## Versions and authorship

The original FDTCC implementation was developed by **Min Liu and Miao Zhang**. It processes SAC waveforms and is available in the [original repository](https://github.com/MinLiu19/FDTCC). The pre-update version of this repository is preserved at [commit 86b4992](https://github.com/Dal-mzhang/FDTCC/tree/86b49929fadf82f9fd6a1c7b9b584d4a9da7697a).

This **MiniSEED-only revision was developed by Miao Zhang, with assistance from Codex** in implementation, testing and documentation. It adds direct in-memory MiniSEED input and a Python demo, while retaining the original FDTCC method and research citations. The original license and copyright notice are preserved.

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

## Build and run

Use Python with ObsPy and NumPy, a C compiler with OpenMP, and the SAC DSP libraries used by the existing Butterworth filters. Those libraries supply filtering functions; SAC waveform I/O is not used. Set `SAC_PREFIX` or `OMP_PREFIX` if your libraries are outside the default locations.

```sh
python3 -m pip install -r requirements.txt
make -C src
python3 Demo/runFDTCC.py
```

The Python demo works from any working directory. It preserves the former Bash demo's scientific parameters. The three multichannel MiniSEED files in `Demo/waveforms/20190704` contain the bundled reference recordings. Event directories `1` and `7` are directory links to that same data, so both modes share one physical waveform copy.

```sh
python3 Demo/runFDTCC.py --mode 0 --threads 4 --output-dir /tmp/fdtcc-demo
python3 Demo/runFDTCC.py --help
```

The build creates `bin/libfdtcc.dylib` on macOS or `bin/libfdtcc.so` on Linux. `bin/FDTCC` is the Python entry point. Use the interpreter that has ObsPy installed:

```sh
python3 bin/FDTCC -F1 -B2/8 -C1/1/1 -W0.2/1.0/0.3/0.5/1.5/0.5 \
  -D0.01/0.7/1/2 -G3/20/0.02/2 Demo/station.dat Demo/tt_db/ttdb.txt \
  Demo/waveforms Demo/event.sel Demo/dt.ct Demo/hypoDD.pha
```

This writes `dt.cc` and `dt.cc.json` in the working directory. `dt.cc.json` records the input format, files, settings, accepted measurements and unavailable windows. Existing output is replaced only after successful processing and output checks. Temporary directories hold text controls and calculation outputs, and are removed when the run finishes; waveform samples stay in RAM.

## Input organization

| Mode | Folder | Time reference |
|---|---|---|
| `-F0` daily | `waveforms/YYYYMMDD/*.mseed` | Midnight UTC on that date |
| `-F1` event-cut | `waveforms/eventID/*.mseed` | UTC event origin in `event.sel` |

Filenames are unrestricted: MiniSEED record headers identify network, station, location and channel. Components may occupy separate files or multichannel files. The demo files keep their absolute UTC sample timestamps even when shared by the two input modes. `event.sel` uses the hypoDD date/time format `YYYYMMDD HHMMSScc` (centiseconds), followed by latitude, longitude, depth, magnitude, horizontal error, vertical error, RMS and event ID.

- The station file uses `longitude latitude network station channel elevation_km`. The channel's first two letters select the E, N and Z component family. Station codes must be unique because phase picks identify stations without a network code.
- Select one location code for each station/channel. Conflicting locations, sample rates, off-grid segments, and overlapping samples produce errors. Identical overlaps and contiguous split records are supported.
- Gaps are kept as separate segments. A component is unavailable if its analysis window, including the one-second filter padding, intersects a gap or extends outside the recorded coverage. Missing samples are not filled with zeros or interpolated. Other valid windows remain eligible.
- Daily windows crossing midnight need actual adjacent-day samples in that date folder. Directory links can share a waveform file between folders without duplicating it.
- The requested `-D` sample interval must match the selected waveforms. FDTCC does not resample, remove instrument responses or rotate sensor axes. Prepare consistent recordings and E/N/Z orientations before correlation.
- `dt.ct` headers select the event pairs. Observed travel times in the phase file replace theoretical times; the travel-time table supplies missing picks. Additional phase-file events absent from `event.sel` are ignored. Conflicting duplicate picks are rejected.
- `-C` has three 0/1 switches for explicit catalog, pair and phase-file paths. A zero uses `event.sel`, `dt.ct` or `phase.dat` in the working directory. Supply explicit paths only for switches set to one, in that order.

See [FDTCC-method.md](FDTCC-method.md) for component selection, filtering and parameter definitions.

## Tests and compatibility

```sh
python3 tests/test_release.py --report test-results.json
python3 tests/s_components.py
```

The release suite checks both modes, known P/S lags, midnight timing at 50–1000 Hz, STEIM1/2, INT32 and FLOAT32/64 encodings, polarity, component availability, gaps and overlaps, invalid inputs, output preservation, parallel runs and the bundled reference output. The component suite checks 158 combinations and quality-control cases using MiniSEED only.

The local validation environment is macOS arm64, Python 3.11.7, ObsPy 1.4.2 and NumPy 1.26.2. Linux build rules are provided, but this revision still needs a Linux build/test run before Linux release qualification. Windows builds and MiniSEED 3 are not supported by this package.

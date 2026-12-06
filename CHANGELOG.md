# Changelog

## Unreleased — MiniSEED-only revision

Developed by **Miao Zhang, with assistance from Codex**. The original FDTCC implementation was developed by **Min Liu and Miao Zhang**; its license and citations are retained.

### Changed

- Accept MiniSEED 2 input exclusively, decoded by ObsPy and passed to the C kernel in memory. SAC input and temporary SAC conversion are removed.
- Replace the Bash demo with `Demo/runFDTCC.py`. Daily and event examples share three physical multichannel MiniSEED files.
- Use double-precision daily pick times and window bounds to correct late-day rounding at higher sample rates.
- Validate flags, metadata, travel-time tables, location codes, overlaps, sample grids and sample intervals before publishing output.
- Require complete padded window coverage; gaps and missing edge samples make that component unavailable.
- Preserve prior `dt.cc` on rejected runs, and write processing details to `dt.cc.json` on successful runs.
- Extend S correlation to shared E+N, one shared horizontal, or shared Z, with pair-specific component selection.
- Reject measurements with undefined SNR, zero-energy correlation windows or empty SNR windows; each event must independently pass the configured SNR threshold.
- Use double-precision waveform products and restore the positive lag-search endpoint.
- Match events and picks by catalog ID, use dynamically growing pick storage, and validate travel-time grid spacing, dimensions and lookup bounds.
- Use a two-pole, one-pass Butterworth filter for SNR and a four-pole, two-pass Butterworth filter for correlation, with the same `-B` corners.
- Guard the taper against a rounded zero-length taper on short traces.
- Retain B918 P for demo pair 1–7 at 0.0932 s and correlation 0.94; the four original reference measurements are unchanged.

The [detailed comparison in the README](README.md#detailed-changes-from-the-original-version) describes the changes and their effects.

### Validation

- 81 portable release checks and 158 MiniSEED component-selection cases passed on macOS arm64.
- 540 synthetic native C-kernel cases passed under AddressSanitizer and UndefinedBehaviorSanitizer; leak detection was not enabled.
- Both demo modes reproduce the bundled reference `dt.cc` byte for byte.
- A full-day smoke test read 24 unmodified FDSN MiniSEED files without SAC I/O.
- Linux build rules are included; Linux qualification remains outstanding. MiniSEED 3 and Windows builds are not supported by this package.

### Dependencies

Python with ObsPy and NumPy, OpenMP, and the existing SAC DSP libraries for Butterworth filtering. Those libraries are used for filter mathematics, not SAC waveform input.

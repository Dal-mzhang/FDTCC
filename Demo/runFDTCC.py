#!/usr/bin/env python3
"""Run the bundled FDTCC demo with the active ObsPy Python interpreter."""
import argparse
import os
from pathlib import Path
import shlex
import subprocess
import sys

HERE = Path(__file__).resolve().parent

# Same scientific settings as the original Bash demo. Window entries are
# P-before/P-after/P-shift/S-before/S-after/S-shift, in seconds.
WINDOWS = "0.2/1.0/0.3/0.5/1.5/0.5"
# Sample interval, minimum correlation, minimum SNR, maximum absolute
# differential travel time, respectively.
SAMPLING_AND_THRESHOLDS = "0.01/0.7/1/2"
# Distance range (degrees), depth range (km), and their grid spacings.
TRAVEL_TIME_GRID = "3/20/0.02/2"
# Bandpass corners in Hz; use -1/-1 to disable filtering.
BANDPASS = "2/8"


def positive_integer(value):
    result = int(value)
    if result < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", type=int, choices=(0, 1), default=1,
                        help="0: daily waveforms; 1: event-cut waveforms (default)")
    parser.add_argument("--waveforms", type=Path, default=HERE / "waveforms",
                        help="waveform directory (default: bundled Demo/waveforms)")
    parser.add_argument("--output-dir", type=Path, default=HERE,
                        help="directory for dt.cc (default: this Demo directory)")
    parser.add_argument("--threads", type=positive_integer,
                        help="OpenMP threads; otherwise preserve OMP_NUM_THREADS")
    parser.add_argument("--dry-run", action="store_true", help="print the command without running it")
    args = parser.parse_args(argv)
    executable = HERE.parent / "bin/FDTCC"
    inputs = [HERE / "station.dat", HERE / "tt_db/ttdb.txt", args.waveforms.resolve(),
              HERE / "event.sel", HERE / "dt.ct", HERE / "hypoDD.pha"]
    for path in [executable, *inputs]:
        if not path.exists():
            parser.error(f"input not found: {path}")
    command = [sys.executable, str(executable), f"-F{args.mode}", f"-B{BANDPASS}",
               "-C1/1/1", f"-W{WINDOWS}", f"-D{SAMPLING_AND_THRESHOLDS}",
               f"-G{TRAVEL_TIME_GRID}", *map(str, inputs)]
    print(shlex.join(command), flush=True)
    if args.dry_run:
        return 0
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    if args.threads is not None:
        env["OMP_NUM_THREADS"] = str(args.threads)
    result = subprocess.run(command, cwd=output, env=env)
    return result.returncode if result.returncode >= 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())

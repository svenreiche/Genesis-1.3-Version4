#!/usr/bin/env python3
"""
Compares the pointing of the field in the output of a run with the angle the
field was injected at. Exits with 0 if they agree, with 1 if they do not and
with 77 if the output has no pointing, which is the case without FFTW.
"""
import sys

import h5py
import numpy as np

# The angles given in the input decks.
ANGLE = {"x": 1e-6, "y": -5e-7}

# One far-field mode on these grids is 2.5e-7 rad, so an offset of half a mode
# is 100 times this tolerance.
ATOL = 1.25e-9


def main():
    failed = False
    for run in sys.argv[1:]:
        with h5py.File(run + ".out.h5", "r") as f:
            for axis, angle in ANGLE.items():
                for group in ("Field", "Field/Global"):
                    name = f"{group}/{axis}pointing"
                    if name not in f:
                        print(f"no {name} in {run}.out.h5, built without FFTW?")
                        return 77
                    error = float(np.max(np.abs(f[name][()] - angle)))
                    ok = error <= ATOL
                    failed = failed or not ok
                    print(f"{'ok  ' if ok else 'FAIL'} {run:<5} {name:<23} "
                          f"off by {error:.2e} rad from {angle:+.1e}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())

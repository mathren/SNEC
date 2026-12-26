"""Generate a grid pattern for the gridding of SNEC models.

The pattern file holds imax cumulative mass fractions from 0 to 1, one per
line. SNEC reads it with gridding = "from_file_by_mass" and sets
mass(i) = mass(i-1) + (pattern(i) - pattern(i-1)) * (mass(imax) - mass(1)).

Two patterns:

  geometric (default, the original pattern)
    Two geometric progressions joined at the point itran, with finer cells in
    the inner (explosion) region and at the surface.
    ratio1: size of the first cell over the size of cell itran.
    ratio2: size of the last cell over the size of cell itran.

  uniform
    Equal mass per cell, dm = (mass(imax) - mass(1)) / (imax - 1).
    Use --dm-msun with --mass-range-msun instead of --imax to ask for a cell
    mass; imax is then computed and printed.
    The geometric pattern spends most of its cells on the surface and leaves
    the CO core edge coarse (farmer23, imax 2442: dm = 2.1e-2 Msun at
    4.97 Msun, against 4.0e-3 Msun for a uniform grid of the same imax).
    The time step is set by the smallest cell in radius, which lies at the
    inner edge in both patterns, so a uniform grid of the same imax is not
    more expensive per step.

Usage:
  python grid_setup.py IMAX OUTFILE                      # geometric (original)
  python grid_setup.py --mode uniform --imax 2679 OUT
  python grid_setup.py --mode uniform --dm-msun 4.0e-3 --mass-range-msun 10.715 OUT
  python grid_setup.py --mode geometric --imax 2442 --itran 100 OUT

Written by the SNEC authors. imax made an input by Mathieu Renzo 20250321.
Uniform mode added 20261223.
"""

import argparse
import sys


def geometric_pattern(imax: int, itran: int = 100, ratio1: float = 0.1,
                      ratio2: float = 0.001) -> list[float]:
    """Two geometric progressions joined at cell itran (the original pattern)."""
    if not 2 < itran < imax:
        raise ValueError(f"need 2 < itran < imax, got itran={itran}, imax={imax}")
    delta = []
    f1 = ratio1 ** (1 / (itran - 2))
    f2 = ratio2 ** (1 / (imax - itran - 1))

    delta_tran = (
        (1 - f2)
        * (1 - f1)
        / ((1 - f2) * (1 - f1 ** (itran - 1)) + (1 - f1) * (1 - f2 ** (imax - itran)))
    )

    for l in range(0, itran - 1):
        delta.append(delta_tran * f1 ** (itran - 2 - l))

    for l in range(0, imax - itran):
        delta.append(delta_tran * f2 ** (l))

    grid_pattern = [0.0]
    for l in range(0, imax - 1):
        grid_pattern.append(grid_pattern[l] + delta[l])
    return grid_pattern


def uniform_pattern(imax: int) -> list[float]:
    """Equal mass per cell."""
    if imax < 2:
        raise ValueError(f"need imax >= 2, got {imax}")
    return [l / (imax - 1) for l in range(imax)]


def write_pattern(grid_pattern: list[float], output_file: str) -> None:
    n = len(grid_pattern)
    d = [grid_pattern[l + 1] - grid_pattern[l] for l in range(n - 1)]
    print(f"grid pattern consists of {n} points")
    print(f"cell mass fraction: min {min(d):.6e}, max {max(d):.6e}, "
          f"ratio {max(d) / min(d):.3e}")
    with open(output_file, "w") as outfile:
        for l in range(0, n):
            outfile.write(str(grid_pattern[l]) + "\n")
    print(f"written to {output_file}")


def make_SNEC_grid(output_file: str, imax: int, mode: str = "geometric",
                   itran: int = 100, ratio1: float = 0.1, ratio2: float = 0.001) -> None:
    if mode == "uniform":
        g = uniform_pattern(imax)
    elif mode == "geometric":
        g = geometric_pattern(imax, itran, ratio1, ratio2)
    else:
        raise ValueError(f"unknown mode {mode}")
    write_pattern(g, output_file)
    print("done!")


def main(argv: list[str]) -> None:
    # original call: grid_setup.py IMAX OUTFILE
    if len(argv) == 2 and not argv[0].startswith("-"):
        make_SNEC_grid(argv[1], int(argv[0]))
        return
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("output_file")
    p.add_argument("--mode", choices=["geometric", "uniform"], default="geometric")
    p.add_argument("--imax", type=int, help="number of grid points (= lines of the file)")
    p.add_argument("--dm-msun", type=float,
                   help="uniform mode: cell mass [Msun]; sets imax with --mass-range-msun")
    p.add_argument("--mass-range-msun", type=float,
                   help="mass(imax) - mass(1) [Msun], e.g. 12.115 - 1.4 = 10.715 for farmer23")
    p.add_argument("--itran", type=int, default=100, help="geometric mode: joining cell")
    p.add_argument("--ratio1", type=float, default=0.1, help="geometric mode: first/itran cell")
    p.add_argument("--ratio2", type=float, default=0.001, help="geometric mode: last/itran cell")
    a = p.parse_args(argv)
    imax = a.imax
    if imax is None:
        if a.mode != "uniform" or a.dm_msun is None or a.mass_range_msun is None:
            p.error("give --imax, or (uniform mode) --dm-msun and --mass-range-msun")
        imax = int(round(a.mass_range_msun / a.dm_msun)) + 1
        print(f"dm = {a.dm_msun:.4e} Msun over {a.mass_range_msun:g} Msun -> imax = {imax} "
              f"(dm = {a.mass_range_msun / (imax - 1):.4e} Msun)")
    make_SNEC_grid(a.output_file, imax, a.mode, a.itran, a.ratio1, a.ratio2)


if __name__ == "__main__":
    main(sys.argv[1:])

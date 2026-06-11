#!/usr/bin/env python3
"""
Generate constant/reactingCloud1Positions for OpenFOAM.

Particles are placed on the plane defined by the four corner points:
    (0, 0, -6.618), (0, 0, -9.842), (0, 1.246, -9.842), (0, 1.246, -6.618)

Distribution:
 - y: evenly spaced between y_min and y_max
 - z: spaced so that successive z^2 values are evenly spaced (constant Δ(z^2))
"""
from __future__ import annotations
import argparse
import os
import math
from typing import List, Tuple

# Rectangle corners (can be adjusted if needed)
P00 = (0.0, 0.0, -6.618)   # (x, y, z) one corner
P01 = (0.0, 0.0, -9.842)
P11 = (0.0, 1.246, -9.842)
P10 = (0.0, 1.246, -6.618)


def generate_positions(ny: int, nz: int) -> List[Tuple[float, float, float]]:
    # Plane parameterization: x is constant (0), y varies from y_min..y_max, z between z_lo..z_hi
    x0 = P00[0]
    y_min = min(P00[1], P10[1])
    y_max = max(P00[1], P10[1])
    # ensure z_lo is the more negative (smaller) value, z_hi the less negative (larger)
    z_vals = [P00[2], P01[2], P10[2], P11[2]]
    z_lo = min(z_vals)
    z_hi = max(z_vals)

    positions: List[Tuple[float, float, float]] = []

    # Uniform spacing in s = z^2
    s_lo = z_lo * z_lo
    s_hi = z_hi * z_hi

    # mid-point sampling in s to avoid endpoints
    if nz == 1:
        s_samples = [(s_lo + s_hi) / 2.0]
    else:
        s_samples = [s_lo + (i + 0.5) * (s_hi - s_lo) / nz for i in range(nz)]

    # Map back to z preserving original sign (here z are negative => use -sqrt)
    # If z range crosses zero, sign handling must be adapted (not needed for your bounds).
    z_samples = []
    for s in s_samples:
        z_sample = -math.sqrt(s) if z_lo < 0 and z_hi < 0 else math.copysign(math.sqrt(s), z_hi)
        z_samples.append(z_sample)

    # Generate ny samples in y evenly
    if ny == 1:
        y_samples = [(y_min + y_max) / 2.0]
    else:
        y_samples = [y_min + i * (y_max - y_min) / (ny - 1) for i in range(ny)]

    # Cartesian product (y first, z varying faster)
    for yi in y_samples:
        for zi in z_samples:
            positions.append((x0, yi, zi))

    return positions


def write_openfoam_vectorlist(path: str, positions: List[Tuple[float, float, float]]) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="\n") as f:
        f.write("/*--------------------------------*- C++ -*----------------------------------*\\\n")
        f.write("| =========                 |                                                 |\n")
        f.write("| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n")
        f.write("|  \\\\    /   O peration     |                                                 |\n")
        f.write("|   \\\\  /    A nd           |                                                 |\n")
        f.write("|    \\\\/     M anipulation  |                                                 |\n")
        f.write("\\*---------------------------------------------------------------------------*/\n")
        f.write("FoamFile\n")
        f.write("{\n")
        f.write("    version     2.0;\n")
        f.write("    format      ascii;\n")
        f.write("    class       vectorField;\n")
        f.write("    object      reactingCloud1Positions;\n")
        f.write("}\n\n")
        f.write("(\n")
        for (x, y, z) in positions:
            f.write("({: .6f} {: .6f} {: .6f})\n".format(x, y, z))
        f.write(")\n\n")
        f.write("// ************************************************************************* //\n")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate reactingCloud1Positions with y-even and z such that z^2 is evenly spaced"
    )
    parser.add_argument("--ny", type=int, default=20, help="Number of points in y (rows)")
    parser.add_argument("--nz", type=int, default=40, help="Number of points in z (columns)")
    parser.add_argument("--out", type=str, default="constant/reactingCloud1Positions", help="Output file")
    args = parser.parse_args()

    positions = generate_positions(args.ny, args.nz)
    write_openfoam_vectorlist(args.out, positions)

    print(f"Wrote {len(positions)} positions to {args.out} (ny={args.ny}, nz={args.nz})")


if __name__ == "__main__":
    main()
#!/usr/bin/env python3
"""Measure the shell's approach to the deepest convective-envelope base.

Usage: shell.py track.csv profiles.csv > shell.csv
Use a wind-free post_ms_validation run with profiles=profiles.csv from the
main sequence. The running minimum is a Lagrangian marker, not a detection
of a chemical jump. Diffusion can put the jump below the formal boundary.
"""
import csv
from itertools import groupby
import sys


def measure(track, profiles):
    base = None
    for step, group in groupby(profiles, key=lambda row: row["step"]):
        star = track[step]
        if star["phase"] not in ("ShellHydrogen", "RedGiant", "CoreHelium"):
            continue
        mass = float(star["M"])
        q = float(star["q_env_base"])
        if 0 < q < 1:
            base = min(base or mass, mass * q)
        if base is None:
            continue
        rows = list(group)
        m = [float(r["m_sun"]) for r in rows]
        x = [float(r["X"]) for r in rows]
        k = max(range(len(rows)), key=lambda i: float(rows[i]["eps_H"]))
        if float(rows[k]["eps_H"]) <= 0:
            continue
        # Integrate the H deficit relative to the surface outside the peak.
        deficit = sum((m[i+1]-m[i]) * (x[-1] - (x[i]+x[i+1])/2)
                      for i in range(k, len(m)-1))
        # Chemical proxy that also sees mixing below the formal edge.
        # Once the discontinuity is erased this follows the shell itself.
        flat = next(j for j in range(k, len(m)) if x[j] >= x[-1] - 1e-3)
        yield (step, star["Y_c"], star["Teff"], f"{base:.5f}", f"{m[k]:.5f}",
               f"{base-m[k]:.5f}", f"{deficit:.6f}", f"{m[flat]:.5f}", rows[-1]["convective"])


def main():
    with open(sys.argv[1]) as f:
        track = {row["step"]: row for row in csv.DictReader(f)}
    with open(sys.argv[2]) as f:
        out = csv.writer(sys.stdout, lineterminator="\n")
        out.writerow(["step", "Y_c", "Teff", "M_base_min", "M_shell", "gap", "H_deficit", "M_flat", "surface_conv"])
        out.writerows(measure(track, csv.DictReader(f)))


if __name__ == "__main__":
    main()

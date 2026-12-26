#!/usr/bin/env python3
"""Reference points for the post-main-sequence validation from MIST v1.2 tracks.

Usage: extract.py <directory with the unpacked EEP tarballs> [--discrepancies]

--discrepancies prints individual tracks around the ignition transition
and the 6–8 solar-mass loops. Include m0.25 in the download loop below.

Reads the non-rotating EEP tracks at [Fe/H] = 0.00 (Z = 0.0142857) and +0.25
(Z = 0.0254) (Choi et al. 2016, ApJ 823, 102; Dotter 2016, ApJS 222, 8;
https://mist.science/model_grids.html) and prints the quantities of the
acceptance table of plan stage 9 for both, and interpolated linearly in log Z
to Z = 0.02. Standard library only. Core helium burning is MIST phase 3 below
10 M_sun and L_He > 10 L_sun with Y_c > 1e-3 above.

    for f in p0.00 p0.25; do
      curl -O https://mist.science/data/tarballs_v1.2/MIST_v1.2_feh_${f}_afe_p0.0_vvcrit0.0_EEPS.txz
    done                                    # 190 MB; unpack both into one directory
"""
import glob
import math
import sys

MASSES = [1.0, 1.5, 2.0, 2.5, 3.0, 5.0, 6.0, 7.0, 8.0, 15.0]
DIRS = ["feh_p0.00", "feh_p0.25"]


def read(path):
    head, rows, cols = [], [], None
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                head.append(line[1:].split())
            elif line.strip():
                rows.append([float(v) for v in line.split()])
    cols = head[-1]
    z = next(float(h[1]) for i, h in enumerate(head) if i > 0 and head[i - 1][:1] == ["Yinit"])
    return z, [dict(zip(cols, r)) for r in rows]


def interp(rows, key, value, out):
    """`out` where `key` first crosses `value` (linear)."""
    for a, b in zip(rows, rows[1:]):
        if (a[key] - value) * (b[key] - value) <= 0 and a[key] != b[key]:
            w = (value - a[key]) / (b[key] - a[key])
            return a[out] + w * (b[out] - a[out])
    return float("nan")


def helium_points(post, mass):
    """Use the same threshold, phase window and loop cut for both outputs."""
    i = next(i for i, s in enumerate(post) if s["log_LHe"] >= 1.0)
    tip = max(s["log_L"] for s in post[: i + 1])
    if mass < 10:
        he = [s for s in post if s["phase"] == 3]
    else:
        he = [s for s in post if s["log_LHe"] > 1 and s["center_he4"] > 1e-3]
    peak = max((s for s in he if s["center_he4"] < 0.9), key=lambda s: s["log_Teff"])
    duration = (he[-1]["star_age"] - he[0]["star_age"]) / 1e6
    return post[i], tip, min(s["log_L"] for s in he), duration, peak


def points(rows, mass):
    r = {}
    ms_end = next(i for i, s in enumerate(rows) if s["star_age"] > 1e5 and s["center_h1"] < 1e-3)
    zams = next(s for s in rows if s["phase"] >= 0)
    r["t_MS [Myr]"] = (rows[ms_end]["star_age"] - zams["star_age"]) / 1e6
    post = rows[ms_end:]
    if mass < 2.5:
        for logl in (1.5, 2.0, 2.5):
            # Giant branch: the first crossing after its base (lowest L before ignition).
            base = min(range(len(post)), key=lambda i: post[i]["log_L"] if post[i]["center_he4"] > 0.9 else 99)
            r[f"T_eff(RGB, log L = {logl}) [K]"] = 10 ** interp(post[base:], "log_L", logl, "log_Teff")
    ign, tip, minimum, duration, peak = helium_points(post, mass)
    r["log L at L_He = 10 L_sun"] = ign["log_L"]
    r["log L_tip"] = tip
    r["M_c,He at L_He = 10 L_sun [M_sun]"] = ign["he_core_mass"]
    r["log L_He-burning, minimum"] = minimum
    r["t_He [Myr]"] = duration
    r["max log T_eff in core He burning"] = peak["log_Teff"]
    end = next(s for s in post if s["center_he4"] < 1e-3)
    r["X_C at Y_c = 1e-3"] = end["center_c12"]
    r["X_O at Y_c = 1e-3"] = end["center_o16"]
    r["M_c,He at Y_c = 1e-3 [M_sun]"] = end["he_core_mass"]
    tp = [s for s in post if s["phase"] == 5]
    if tp and mass < 8:
        r["M_c,He at TP-AGB start [M_sun]"] = tp[0]["he_core_mass"]
    c0, n0 = zams["surface_c12"], zams["surface_n14"]
    r["surface C/N, initial"] = c0 / n0
    r["surface C/N at ignition"] = ign["surface_c12"] / ign["surface_n14"]
    if mass > 10:
        r["log L at the end of the track"] = rows[-1]["log_L"]
        r["M_c,He at the end [M_sun]"] = rows[-1]["he_core_mass"]
        r["M at the end [M_sun]"] = rows[-1]["star_mass"]
    return r


def discrepancies(root):
    """Keep distinct ignition branches separate, even at the same mass."""
    print("Z,M,Mc_ign,logL_ign,logL_tip,eta_ign,logL_min,t_He_Myr,logTeff_max,Y_at_max")
    for d in ["feh_m0.25", *DIRS]:
        masses = [600, 700, 800] if d == "feh_m0.25" else range(190, 216, 2)
        for hundredths in masses:
            path, = glob.glob(f"{root}/**/*{d}*/{hundredths:05d}M.track.eep", recursive=True)
            z, rows = read(path)
            post = [s for s in rows if s["center_h1"] < 1e-3]
            ign, tip, minimum, duration, peak = helium_points(post, hundredths / 100)
            print(f"{z},{hundredths/100:.2f},{ign['he_core_mass']:.5f},{ign['log_L']:.4f},"
                  f"{tip:.4f},{ign['center_degeneracy']:.3f},"
                  f"{minimum:.4f},{duration:.3f},"
                  f"{peak['log_Teff']:.4f},{peak['center_he4']:.4f}")


def main():
    root = sys.argv[1]
    if "--discrepancies" in sys.argv:
        return discrepancies(root)
    print("| M | quantity | Z = 0.0143 | Z = 0.0254 | Z = 0.02 (log Z) |\n|---|---|---|---|---|")
    for m in MASSES:
        data = []
        # The 15 M_sun track at Z = 0.0254 ends before core helium burning.
        for d in DIRS if m < 10 else DIRS[:1]:
            path = glob.glob(f"{root}/**/*{d}*/{round(m * 100):05d}M.track.eep", recursive=True)[0]
            z, rows = read(path)
            data.append((z, points(rows, m)))
        if len(data) == 1:
            for k, v in data[0][1].items():
                print(f"| {m:g} | {k} | {v:.4f} | – | – |")
            continue
        (z0, a), (z1, b) = data
        w = math.log(0.02 / z0) / math.log(z1 / z0)
        for k in a:
            if k in b:
                print(f"| {m:g} | {k} | {a[k]:.4f} | {b[k]:.4f} | **{a[k] + w * (b[k] - a[k]):.4f}** |")


if __name__ == "__main__":
    main()

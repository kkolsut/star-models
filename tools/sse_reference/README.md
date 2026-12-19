# Reference values from the SSE fitting formulae (plan P.13)

`driver.f` prints, at Z = 0.02, the main-sequence time, the times of the base of the giant
branch and of helium ignition, the core-helium-burning lifetime, the luminosities at the base of
the giant branch, at helium ignition (tip of the red-giant branch), at the start of core helium
burning (ZAHB for low-mass stars) and at the base of the AGB, and the core masses at helium
ignition and at the base of the AGB, from the fits of Hurley, Pols & Tout (2000, MNRAS 315, 543)
to the Pols et al. (1998) tracks (Eggleton code, X = 0.70, Z = 0.02, overshooting δ_ov = 0.12).

The fitting routines are the authors' own SSE code, not included here. To reproduce:

```sh
mkdir sse && cd sse
for f in const_bse.h zcnsts.f zdata.h zfuncs.f star.f; do
  curl -sLO https://raw.githubusercontent.com/amusecode/amuse/main/src/amuse_sse/src/$f
done
gfortran -O1 -std=legacy -o ref ../driver.f zcnsts.f zfuncs.f star.f && ./ref
```

Output (2026-12-12, AMUSE `main`; the 1 M☉ main-sequence time, 11.00 Gyr, is the value used in
`docs/physics/11` for plan 7.9): see `docs/measurements/post-ms-validation.md`.

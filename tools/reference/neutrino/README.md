# Reference values for the thermal-neutrino fits (plan 9.6)

`crates/stellar-core/src/physics/neutrino_reference.in` holds the pair, photo, plasma and
bremsstrahlung losses [erg g⁻¹ s⁻¹] of MESA's `neu` module (Timmes' implementation of Itoh et al.
1996), on the grid of `grid.txt` (ρ, T, Ā, Z̄). The Rust port is tested against it
(`physics::neutrino::tests::matches_the_reference_implementation`).

To regenerate (needs gfortran; MESA's file is LGPL and is not copied here):

```sh
curl -sSLO https://raw.githubusercontent.com/MESAHub/mesa/main/neu/private/mod_neu.f90
gfortran -O0 stubs.f90 mod_neu.f90 main.f90 -o neu
./neu < grid.txt > ref.txt   # columns: pair, photo, plasma, brems, total
```

Fortran prints exponents below −99 without the `E` (`9.9-104`); read them as `9.9e-104`.

`stubs.f90` replaces the MESA modules that `mod_neu.f90` uses (`const_def`, `neu_def`, `math_lib`,
`utils_lib`) with the constants it needs (sin²θ_W = 0.2229, three families, T_min = 10⁷ K). The
run calls `neutrinos` with `log10_Tlim = 7.5` and recombination off, as the Rust code does.

**One correction to MESA's file before compiling.** In `brem_neu`, MESA computes the Fermi
temperature as `tfermi = A * (sqrt(U) - D)`; Timmes' original `sneut5` has
`5.9302d9*(sqrt(1.0d0+1.018d0*(den6*ye)**twoth)-1.0d0)`, which is what the unused constants `B = 1`,
`C = 1.018` of MESA's routine are for. Restore it before generating the values:

```sh
sed -i 's|tfermi = A \* (sqrt(U) - D)|tfermi = A * (sqrt(B + C*U) - D)|' mod_neu.f90
```

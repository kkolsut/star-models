Provisional solar calibration (EOS: Fermi–Dirac electrons, H/He ionisation + Pols pressure ionisation + H₂; opacity: OPAL GN93 + Ferguson et al. 2005 tables, Potekhin conduction; nuclear: Solar Fusion III pp (with pp II branching) + CNO, analytic 3α (weak screening); atmosphere: integrated, Krishna Swamy (1966), solar T(τ), fit at τ = 3.1, with convection, 400 points, time-step targets dlog = 0.05, dX = 0.05, no diffusion):

| Y₀ | X₀ | Z₀ | α_MLT | L [L☉] | R [R☉] | T_eff [K] | envelope base [r/R] | T_c [K] | X_c | ZAMS L [L☉] |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.2834 | 0.6994 | 0.01714 | 2.020 | 0.9999 | 0.9999 | 5772 | 0.7330 | 1.5474e7 | 0.3452 | 0.7271 |
  (16 steps, 4202 s)
Y = 0.27000, α = 1.9000: ln L = -0.13208, ln R = -0.01606
  (17 steps, 2749 s)
  ∂/∂Y: +9.4886 +2.0109
  (16 steps, 2040 s)
  ∂/∂α: +0.0260 -0.0987
  (17 steps, 1553 s)
it 0: Y = 0.28361, α = 2.0144: ln L = +1.35e-3, ln R = +8.57e-4
  (17 steps, 1477 s)
it 1: Y = 0.28344, α = 2.0202: ln L = -1.29e-4, ln R = -7.65e-5
EXIT 0

## Final calibration with settling (plan 8.6, 2026-12-03)

`cargo run --release -p stellar-core --example solar_calibration_settling 400 0.05 0.05` (log; one evaluation 45–145 min on the sandbox):

```
physics: EOS: Fermi–Dirac electrons, H/He ionisation + Pols pressure ionisation + H₂; opacity: OPAL GN93 + Ferguson et al. 2005 tables, Potekhin conduction; nuclear: Solar Fusion III pp (with pp II branching) + CNO, analytic 3α, CF88 ¹²C(α,γ) (Chugunov–DeWitt screening); atmosphere: integrated, Krishna Swamy (1966), solar T(τ), fit at τ = 3.1, with convection
  Y₀ = 0.28340, (Z/X)₀ = 0.02695, α = 2.0200: L = 0.94834, R = 1.00526, (Z/X)_s = 0.02308, Y_s = 0.2516 (18 steps, 6663 s)
  Y₀ = 0.28340, (Z/X)₀ = 0.02833, α = 2.0200: L = 0.91368, R = 0.99818, (Z/X)_s = 0.02440, Y_s = 0.2529 (18 steps, 5250 s)
  ∂/∂ln(Z/X)₀: -0.7447 -0.1415 +1.1180
  Y₀ = 0.29274, (Z/X)₀ = 0.02843, α = 2.1866: L = 1.00241, R = 1.00393, (Z/X)_s = 0.02429, Y_s = 0.2600 (18 steps, 8601 s)
it 0: ln L = +2.41e-3, ln R = +3.93e-3, ln (Z/X)_s = -8.79e-3
  Y₀ = 0.29308, (Z/X)₀ = 0.02871, α = 2.2290: L = 0.99941, R = 0.99956, (Z/X)_s = 0.02459, Y_s = 0.2608 (18 steps, 6897 s)
it 1: ln L = -5.87e-4, ln R = -4.40e-4, ln (Z/X)_s = +3.62e-3
  Y₀ = 0.29291, (Z/X)₀ = 0.02862, α = 2.2249: L = 0.99996, R = 0.99997, (Z/X)_s = 0.02451, Y_s = 0.2606 (18 steps, 3382 s)
it 2: ln L = -4.31e-5, ln R = -2.70e-5, ln (Z/X)_s = +2.19e-4
(converged; the run then stopped in the final table on an index bug, since fixed — hence the check run below)
```

Check run at the converged point (`… eval 0.29291 0.02862 2.2249`):

| Y₀ | X₀ | Z₀ | (Z/X)₀ | α_MLT | L [L☉] | R [R☉] | T_eff [K] | (Z/X)_s | Y_s | ΔY_s | ΔZ_s/Z₀ | envelope base [r/R] | T_c [K] | X_c |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.2929 | 0.6874 | 0.01967 | 0.02862 | 2.225 | 1.0001 | 1.0000 | 5772 | 0.02450 | 0.2606 | -0.0323 | -0.101 | 0.7170 | 1.5776e7 | 0.3147 |


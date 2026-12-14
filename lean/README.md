# Lean 4 development

A Lean 4 development of the exact algebra behind Theorems A and B of the paper. Lean v4.36.0 (see `lean-toolchain`), core library only, no Mathlib. No `sorry`, no `native_decide`, no new `axiom`. All quantities are rational numbers or integers.

## Build and check

```
lake build MadelungS4 MadelungS4.Axioms
lake env leanchecker MadelungS4 MadelungS4.Axioms MadelungS4.Conformal MadelungS4.Counting MadelungS4.Hopf MadelungS4.Kelvin MadelungS4.Obstruction MadelungS4.Spectrum
```

`lake build` compiles everything in seconds on a build host; building `MadelungS4.Axioms` prints the axioms of every headline theorem: only `propext`, `Classical.choice` and `Quot.sound`. `leanchecker` replays the compiled proofs in an independent kernel.

## Files

- `MadelungS4/Hopf.lean`: the Kustaanheimo-Stiefel (Hopf) map as exact polynomial identities; invariance under the circle (`hopf_x1_invariant`, `hopf_x2_invariant`, `hopf_x3_invariant`, `dpi_kills_orbit`).
- `MadelungS4/Conformal.lean`: the Tietz weight of the lift (`lift_weight`), the eigenvalues and couplings (`eigL_factor`, `Z_from_eigL`), stereographic coordinates (`stereo_on_sphere`, `stereo_conformal`, `omega_chart`) and the Kelvin inversion as the pole swap (`kelvin_horizontal`, `kelvin_height`).
- `MadelungS4/Counting.lean`: group sizes of Theorem A: `labels_length` (group N has ((N + 1)/2)^2 labels, integer division), `labels_nodup`, `mult_values`, `harmonic_dim`, `tInv_closed`, `tInv_eq_mult`.
- `MadelungS4/Spectrum.lean`: the mu-deformed spectrum of Theorem B: `index_identity`, `Nmu_half`, `Zmu_half`, `ladder_algebra`, the terminating Gegenbauer recursion (`gseq_terminates`, `gpoly_even_parity`, `gpoly_odd_parity`) and the limit point condition (`kappa_ge_one_iff`, `all_limit_point_iff`).
- `MadelungS4/Obstruction.lean`: the smoothness obstruction of Theorem B: `scal_bounded_iff`, `spindle_smooth_iff`, `cone_smooth_iff`, `coulomb_exponent_iff`.
- `MadelungS4/Kelvin.lean`: the Kelvin profile, the sign of group N and the parity (`kelvin_profile`, `kelvinSign_eq`, `kelvin_gegenbauer_parity`).
- `MadelungS4/Axioms.lean`: `#print axioms` for every headline theorem.

## Map from the paper

The section Machine-checked Lean 4 verification of the paper lists what is checked in plain words. Each item is proved by:

- conformal weight of the lift: `lift_weight`;
- eigenvalues of the conformal Laplacian and the couplings Z_N = N(N+1)/(2R): `eigL_factor`, `Z_from_eigL`;
- stereographic projection and its conformal factor: `stereo_on_sphere`, `stereo_conformal`, `omega_chart`;
- Kelvin transform as the pole swap: `kelvin_horizontal`, `kelvin_height`, `kelvin_profile`, `kelvinSign_eq`, `kelvin_gegenbauer_parity`;
- circle invariance of the Kustaanheimo-Stiefel map: `hopf_x1_invariant`, `hopf_x2_invariant`, `hopf_x3_invariant`, `dpi_kills_orbit`;
- group sizes and their agreement with the invariant count: `labels_length`, `labels_nodup`, `mult_values`, `harmonic_dim`, `tInv_closed`, `tInv_eq_mult`;
- ladder index and couplings of the deformed family: `index_identity`, `Nmu_half`, `Zmu_half`, `ladder_algebra`;
- termination and parity of the Gegenbauer recursion: `gseq_terminates`, `gpoly_even_parity`, `gpoly_odd_parity`;
- limit point condition: `kappa_ge_one_iff`, `all_limit_point_iff`;
- bounded scalar curvature exactly when rho^2 = 1: `scal_bounded_iff`;
- smoothness criteria for the spindle and the cone: `spindle_smooth_iff`, `cone_smooth_iff`;
- Coulomb exponent: `coulomb_exponent_iff`.

## What is assumed

- The branching of the harmonics of SO(5) to SO(4), and the criterion that a summand carries a circle-invariant vector exactly when j = 2l (Step 5 (i) and (ii) of the paper), enter as the definition `tInv` of the invariant count; `tInv_eq_mult` shows that this count agrees with the formula for the group sizes derived in Step 5.
- The scalar curvature formula of a warped product and the two metric forms (rho^2 = 4 mu^2 for the spindle, mu^2 for the cone) enter as definitions (`scalRaw`, `scalSimp`, `ScalBounded` in `Obstruction.lean`).
- Smoothness is a proposition `Smooth` with two named hypotheses in `spindle_smooth_iff` and `cone_smooth_iff`: `h_bdd` (smoothness implies bounded scalar curvature) and `h_round` (the round case is smooth).
- The reduction of the radial problem to the Pöschl-Teller (Gegenbauer) form and the limit point and limit circle classification are not re-proved; the development checks the exact algebra that follows from them.
- mu is a rational number. Theorems C and D are not formalized.

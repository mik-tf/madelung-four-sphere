# The Demkov-Ostrovsky Madelung model as the circle-invariant conformal Laplacian of the round 4-sphere

Author: Michaël Perreault (Independent researcher, ORCID https://orcid.org/0009-0003-0017-7658)

Version 1.4, 2026-12-20.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24522163.svg)](https://doi.org/10.5281/zenodo.24522163)

The zero-energy Demkov-Ostrovsky problem for the Tietz field (the n + l Madelung grouping, mu = 1/2) is, through the Kustaanheimo-Stiefel map and stereographic projection, the circle-invariant conformal Laplacian of the round 4-sphere. This gives a geometric reading of the group sizes and the Kelvin inversion, shows that the Demkov-Ostrovsky family is a family of spindles that is smooth after the lift exactly at mu = 1/2, and gives the zero-energy Green's function in closed form.

- **A.** The lift to the 4-sphere is a bijection onto circle-invariant solutions; the eigenvalues are Z_N = N(N + 1)/(2R); group N has floor((N + 1)/2)^2 states; the Kelvin transform is the pole swap.
- **B.** The Demkov-Ostrovsky family is a spindle with cone parameter 2 mu; it is smooth iff mu = 1/2.
- **C.** For mu other than 1 there are no point realisations of the finite transformations beyond O(3) x Z_2.
- **D.** The zero-energy Green's function is G_Z(x, y) = (pi/R) Omega(u) Omega(v) times the Kustaanheimo-Stiefel fibre average of the S^4 resolvent kernel (checked numerically).

Paper: source in [paper.md](paper.md) (full text). Predictions: [predictions.md](predictions.md).

## Licences

- Text (`paper.md`) and archived outputs: CC BY 4.0, see [LICENSE-paper.md](LICENSE-paper.md).
- Code in `code/`: MIT, see [LICENSE](LICENSE).

## Re-run the checks

Python 3 with numpy, scipy, sympy and mpmath. From the repository root:

```
OMP_NUM_THREADS=1 nice -n 19 python3 code/run_all.py
```

It runs every script below and prints PASS or FAIL per prediction (about 3 minutes on one core). Each script also runs alone from the repository root.

| Check | Command | What it checks |
|---|---|---|
| Lemmas 1 to 6 and Theorem B | `python3 code/proofs_check.py` | symbolic checks of the lemmas |
| Circle-invariant harmonic count | `python3 code/circle_invariant_count.py` | independent count of circle-invariant harmonics on R^5 |
| Spindle spectrum | `python3 code/spindle_spectrum.py` | numerical spindle spectrum against Demkov-Ostrovsky Eq. 25 |
| Green's function | `python3 code/payoff_green_check.py` | Green's function and addition formula; expected output in code/payoff_green_check.log |
| Theorem D, 24 checks | `python3 code/theorem_d_check.py` | Green's function, Z = 0, complex s, Hopf identity, addition formula; expected output in code/theorem_d_check.log |
| Scalar curvature | `python3 code/scalar_curvature.py` | symbolic scalar curvature of g_mu |
| Figure layout | `python3 code/make_figures.py --check` | figure layout check (no overlaps, inside the canvas) |
| de Sitter remark | `python3 code/ds4_de_sitter_check.py` | exact check of the de Sitter remark for N = 1 to 8 |

## Machine-checked Lean 4 verification

The folder [lean/](lean/README.md) holds a Lean 4 development (library `MadelungS4`) that machine-checks the exact algebra behind Theorems A and B: Lean v4.36.0, core library only (no Mathlib), no `sorry`, no `native_decide`, no axiom of its own (only `propext`, `Classical.choice`, `Quot.sound`), and the kernel replay checker `leanchecker` accepts every module.

- Theorem A: `lift_weight`, `eigL_factor`, `Z_from_eigL`, `stereo_on_sphere`, `stereo_conformal`, `omega_chart`, `kelvin_horizontal`, `kelvin_height`, `kelvin_profile`, `hopf_x1_invariant` to `hopf_x3_invariant`, `labels_length` (group N has floor((N + 1)/2)^2 labels), `labels_nodup`, `harmonic_dim`, `tInv_eq_mult`.
- Theorem B: `index_identity`, `Zmu_half`, `ladder_algebra`, `gseq_terminates`, `kappa_ge_one_iff`, `all_limit_point_iff`, `scal_bounded_iff`, `spindle_smooth_iff` (smooth iff mu = 1/2), `cone_smooth_iff`, `coulomb_exponent_iff`.
- Assumed, as named hypotheses: smoothness implies bounded scalar curvature (`h_bdd`), and the round case is smooth (`h_round`). Not re-proved: the Poschl-Teller (Gegenbauer) reduction and the limit point classification. mu is rational. Theorems C and D are not formalized.

```
cd lean && lake build MadelungS4 MadelungS4.Axioms MadelungS4.Conformal MadelungS4.Counting MadelungS4.Hopf MadelungS4.Kelvin MadelungS4.Obstruction MadelungS4.Spectrum
```

## Cite as

Perreault, M. The Demkov-Ostrovsky Madelung model as the circle-invariant conformal Laplacian of the round 4-sphere, version 1.4. https://github.com/mik-tf/madelung-four-sphere (DOI: [10.5281/zenodo.24522163](https://doi.org/10.5281/zenodo.24522163) (all versions; v1.0 is [10.5281/zenodo.24522164](https://doi.org/10.5281/zenodo.24522164))). See [CITATION.cff](CITATION.cff).

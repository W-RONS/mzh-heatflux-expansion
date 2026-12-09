# Fit accuracy and provisional monitoring thresholds

The recorded errors measure experimental fit, macroscopic reduction against synthetic self-consistent (SC) paths, or implementation agreement. The provisional 0.05 monitors do not clip stress, displacement, or expansion. Error above either threshold remains unquantified.

| Model and reference | Recorded error | Scope |
|---|---|---|
| PIB neat film, one-term Ogden fit | NRMSE 2.983% | Midline of the 100-cycle average at about 0–30% engineering strain |
| PIB electrode energy surrogate | Maximum 2.775% training, 2.217% holdout, 2.837% refined | Stress-component error normalized by the peak of each sampled SC path |
| PIB wide-domain six-term candidate | Maximum 6.579%, NRMSE 2.779% | Synthetic paths in the wider domain; exceeded the chosen 3% target |
| TBBA joint fit to cyclic and monotonic tension | NRMSE 4.31% training, 3.85% holdout, 4.21% pooled | Cyclic errors normalized by 180 kPa, with load-loss, wrinkling, and observation bias modeled |
| TBBA early and late cycle subsets | NRMSE 7.55% and 3.01% | Saved early and late subsets, both normalized by 180 kPa |
| TBBA monotonic tension specimen C | Peak-normalized RMSE 5.30% | Pre-peak portion of the held-out specimen |

## The 0.05 monitors

**PIB.** The energy surrogate was fitted and checked on selected SC states with max|ln(λₑ)| ≤ 0.05. The mechanical volume-ratio condition is 0.94 ≤ Jel ≤ 1.16. The archived first cycle reaches about 0.0694, outside the range used for the reported 2%–3% errors.

**TBBA.** The export code compares hist98, a conservative upper bound on the binder-phase mechanical strain tensor, with 0.05. The archived first cycle reaches approximately 0.140. A quantitative error study has yet to establish this threshold or the error at the archived state. Hist98 differs from test engineering strain and from maximum principal strain. The implementation uses a small-mechanical-strain kernel with an objective extension.

The binder-phase metric for TBBA and the elastic principal stretch metric for PIB describe different quantities. The specified 30% free volume growth is a separate thermal driving target.

## Reading the first-cycle results

The archived first cycle passed solve and output-consistency checks. Maximum local steel-interface opening was approximately 103.20 µm for TBBA and 129.22 µm for PIB under the existing contact approximation. Mesh and time-step convergence for thermal driving remain untested. The local stress peaks alone cannot identify the relaxation mechanism.

The archived fields `outside_material_envelope` and `material_envelope_screen_pass`, and historical figures using “qualification,” report monitoring results. Material qualification requires independent evidence.

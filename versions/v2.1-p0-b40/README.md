# MZH-PC v2.1.0 · P0-B40

Five-layer axisymmetric composite electrode model with zero porosity and 40 vol% binder. TBBA and PIB each use material cards calibrated at experimental cycles 1, 2, 5, and 100. Each card is run in a separate 3600 s macroscopic case.

| Contents | Entry point |
|---|---|
| Composition and model settings | [Volume fractions](inputs/recipe.json), [geometry and boundary conditions](inputs/model_config.json), [case settings](inputs/batch.json) |
| Eight electrode cards and native C code | [Cards](inputs), [C sources and parameter headers](native) |
| Material-point checks and fit errors | [Material card summary](reference/material_card_summary.csv) |
| Single-cycle results and preload-referenced stresses | [Case summary](reference/cycle_summary.csv), [1800 s stress fields and cycle curves](reference/data) |
| English stress overview | [Vector PDF](figure/stress_overview.pdf), [plot script](figure/export.py) |
| Library build, figure export, and COMSOL setup | [Reproduction guide](docs/reproduction.md) |

Volume fractions are 50% Si, 8% solid electrolyte, 2% conductive carbon, and 40% binder. The reference bulk density is 1749 kg/m³. Model radius is 5 mm and the plot covers a radius of 4.8 mm. Each material uses its own cycle-1 500 kPa preload to establish the fixed fixture reference and background stress tensor. Heat-flux amplitude is 407.123850 W/m². All eight cases use the M0 mesh (4,608 elements). The figure shows the three cell layers at 1800 s. The shared color scale maps 2000 MPa to 1.

![Eight independent TBBA and PIB cycles](figure/stress_overview.png)

TBBA uses an incremental self-consistent response for four effective phases and an objective stress extension. PIB uses an energy approximation fitted to finite-deformation paths with a viscoelastic branch. Both cards have 101 states. Maximum PIB error on the independent holdout paths is 5.07%–5.11%. The material summary also includes compression-path diagnostics. The eight archived solves passed reaction force, state time, and model reload checks. Local stress peaks depend on material approximations, contact assumptions, and mesh resolution. The model has yet to undergo physical validation.

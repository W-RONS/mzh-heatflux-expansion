# MZH Equivalent Heat-Flux Expansion and Self-Consistent Electrode Model

**Latest model: [MZH-PC v2.1.0 · P0-B40](versions/v2.1-p0-b40/README.md).** The zero-porosity, 40 vol% binder model includes eight TBBA and PIB material cards, their independent single-cycle results, and the English stress overview with its plotting script. The new code is licensed under [MIT](LICENSE). See [Data rights](DATA_RIGHTS.md) for experimental data and reference assets.

## Ver1.0 baseline

Ver1.0 uses an equivalent heat flux to prescribe the free-expansion history and compare homogenized PIB and TBBA composite electrodes in a finite-stiffness fixture at 10 MPa preload. The package includes model construction, material cards, original experiments, parameter identification, and homogenization.

| Contents | Entry point |
|---|---|
| Environment, workflow, and validation | [Reproduction guide](docs/reproduction.md) |
| Material cards, composition, and implementation | [Material guide](materials/README.md), [material index](materials/INDEX.json) |
| Experimental data, units, training and holdout splits | [Data guide](data/README.md), [raw data manifest](data/raw_manifest.json) |
| Five-layer model, preload, cycle, and export | [MATLAB entry point](src/matlab/repro_entry.m) |
| TBBA 98-state incremental self-consistent material | [Native C implementation](src/native/tbba_sc_thermal.c) |
| PIB averaging, TBBA joint fitting, and model reduction | [Python sources](src/python) |
| Geometry, boundary conditions, heat flux, mesh, and solver | [Configuration](config/model.json) |
| First-cycle curves, fields, and figures | [Reference results](reference) |
| Material card error report | [HTML report and figures](reports/material-card-error-report-20261024) |
| Fit errors and limitations | [Fit errors](docs/fit_accuracy_and_checks.md), [scope and limits](docs/scope_and_limits.md), [run status](validation/reproduction_status.json) |

### Model definition

The 2D axisymmetric stack has a 10 mm diameter. From bottom to top it comprises a 2 mm steel cylinder, a 0.3 mm reference electrode, a 2 mm solid-state electrolyte (SSE), a 0.3 mm composite electrode, and a 2 mm steel cylinder. Steel uses E = 206 GPa and ν = 0.30. The reference electrode and SSE each use E = 20 GPa and ν = 0.30. The composite electrode uses the PIB or TBBA self-consistent material.

- Each material has its own relaxed 10 MPa preload and reference top displacement. Top pressure is the preload plus 1e12 Pa/m times the change in mean top displacement. The outer wall has unilateral radial stiffness of 2e11 Pa/m.
- Electrode–SSE interfaces are bonded. Steel–electrode interfaces use material-reference pairing with a frictionless, compression-only axial penalty of 1e15 Pa/m and can open. Finite-sliding contact remains unverified.
- Only the composite electrode conducts heat and expands actively. Its bottom flux is 353.7059447460942 W/m² × sin(2πt/3600 s). The other boundaries are insulated. Effective thermal parameters are α = 1e-4 K⁻¹, ρ = 1478.295839811 kg/m³, Cp = 1000 J/(kg K), and k = 1 W/(m K). The temperature is a virtual expansion driver.
- The 30% target free volume growth corresponds to 9.1393% isotropic linear extension. Archived free-growth peaks were approximately 30.895% and 31.026%. The model applies no hard clipping of displacement, stress, or temperature.
- The 4,608-element mesh has 64 radial divisions and 12/8/32/8/12 axial divisions. Results are saved every 30 s. The maximum BDF step is 10 s and relative tolerance is 1e-6.

Electrode thickness change is the difference between the projected-area-averaged surface displacements, relative to preload. Incremental von Mises stress is computed after componentwise subtraction of the preload Cauchy tensor. At 1800 s, the archived TBBA/PIB values are 36.7918/36.4716 µm thickness increase, 54.3580/65.0404 MPa clamping pressure increase, and 1506.7048/1896.2001 MPa sampled peak incremental von Mises stress in the cell layers.

![Ver1.0 reference peak stress](reference/TBBA_PIB_cycle1_peak_cutaway_reference_palette.png)

### Run Ver1.0

Set the Python interpreter variable `PY` and configure `config/local.json` using the [reproduction guide](docs/reproduction.md).

```sh
"$PY" tools/reproduce.py check
"$PY" tools/reproduce.py data --execute
"$PY" tools/reproduce.py fit-pib --execute
"$PY" tools/reproduce.py check-tbba-fit --execute
"$PY" tools/reproduce.py build-library --execute
"$PY" tools/reproduce.py native-check --execute
"$PY" tools/reproduce.py smoke --execute
"$PY" tools/reproduce.py preload --execute
```

To solve a full cycle, run `cycle --execute`, then `figures --execute`. To redraw the archived field CSVs without solving, use `figures --reference-figures --execute`. Full solves can create gigabyte-scale MPH files. Each stage runs explicitly and writes under `work/` or the selected output directory. A continuous 100-cycle run remains unverified.

The rebuilt PIB model passed preload and material replay checks. Loading TBBA in the new temporary server remained blocked by its external-library settings. The lean workflow did not rerun the full thermal cycle. The original environment was macOS arm64, MATLAB R2025b Update 7 (25.2.0.3360999), COMSOL 6.4.0.293, LiveLink for MATLAB, and the relevant structural and heat transfer interfaces.

# Ver1.0 reproduction guide

## Environment

See [exact software versions](../config/software_reference.json) and [Python dependencies](../requirements.txt). The reference platform is macOS arm64, MATLAB R2025b Update 7, and COMSOL 6.4.0.293 with LiveLink for MATLAB and the model's structural and thermal interfaces.

Copy `config/environment.example.json` to the ignored `config/local.json`. Set paths for MATLAB, COMSOL, the compiler, and your own COMSOL preferences. Keep credentials out of the file. Set `PY` to your Python interpreter and install dependencies with `"$PY" -m pip install -r requirements.txt`. The reference used Python 3.12.

Set `runtime_root` on your calculation storage. On macOS, use a path short enough to keep the session temporary directory under 75 bytes. Runtime directories isolate MATLAB/Java temporary files, COMSOL recovery, preferences and working data, and Python/Numba/plotting caches. The C build on Windows or Linux requires separate validation of the platform's COMSOL ABI.

## External material library access

The historical frozen TBBA deployment passed its native callback verification. A new temporary COMSOL service blocked the external library during the lean package's smoke test. See [recorded status](../validation/reproduction_status.json). The launcher creates project-specific preferences without changing the installation or global policy.

Optionally set `server_port` to connect to a service you already started and authorized to load the project library. The launcher only disconnects its own connection. This optional connection path is not validated by the archived checks. Run independent PIB stages with `--material PIB`.

COMSOL documentation covers [server security](https://doc.comsol.com/6.4/doc/com.comsol.help.comsol/comsol_ref_running.38.10.html), [external material libraries](https://doc.comsol.com/6.4/doc/com.comsol.help.comsol/comsol_ref_materials.25.67.html), and [MATLAB files](https://www.comsol.com/support/learning-center/article/supported-file-formats-76161).

## Checks and data preparation

```sh
"$PY" tools/reproduce.py check
"$PY" tools/verify_package.py
"$PY" tools/reproduce.py data --execute
"$PY" tools/reproduce.py fit-pib --execute
"$PY" tools/reproduce.py check-tbba-fit --execute
```

The first two commands inspect package content without starting COMSOL. Each stage writes under `work/reproduction` by default. Use `--run-dir` for a fresh output directory when changing assumptions. Generated cards stay under that run.

- `data` reads GB18030 exports, checks 0.01 s continuity across all 100 cycles, and converts monotonic tests using individual dimensions. It retains negative loads and original time.
- `fit-pib` fits the 100-cycle average loading/unloading midline and updates the local PIB phase parameters.
- `check-tbba-fit` replays the saved parameters throughout the full 100-cycle history.
- Optional `fit-tbba` repeats the frozen multi-start objective. Every fifth cycle and monotonic specimen C are held out. Changes in numerical libraries can produce nearby local optima.

## SC homogenization and native verification

- `sc-tbba` recomputes the spherical SC complex spectrum. `reduce-tbba` creates the unyielded Prony reference and incremental phase localization parameters.
- `sc-pib` generates small-strain SC properties and finite-F multiaxial paths, including additional holdouts.
- `fit-pib-electrode` reconstructs the restricted-domain minimax energy fit. It uses the frozen synthetic [SC paths](../reference/sc_paths/PIB) if no new paths exist. Full macroscopic runs use the adopted card until a new one is explicitly validated.

```sh
"$PY" tools/reproduce.py build-library --execute
"$PY" tools/reproduce.py native-check --execute
"$PY" tools/reproduce.py smoke --execute
```

The build writes a parameter header and compiles the C library. The native check runs the callback directly against archived COMSOL GlobalEquations axial paths and checks free thermal decomposition. The smoke test separately solves a small COMSOL cube with 30% free volume growth and checks stress, mechanical strain, and J ≈ 1.30. The archived lean run was blocked on library loading at that stage.

## Macroscopic workflow

```sh
"$PY" tools/reproduce.py build --execute
"$PY" tools/reproduce.py preload --execute
"$PY" tools/reproduce.py cycle --execute
"$PY" tools/reproduce.py figures --execute
```

- `build` creates the 4,608-element model and applies the corrected reference-area contact law.
- `preload` ramps 1/5/10 MPa, locks the fixture reference displacement, and saves each material's STATE0 and background tensor. TBBA is relaxed at internal time zero.
- `cycle` carries history continuously over 0–3600 s and saves the solved model, curves, and preload-referenced stress fields. A solved MPH may take more than 1 GB.
- `export` re-exports an existing solved model. `figures --reference-figures --execute` redraws the archived CSVs without solving.

A material change requires a new build and preload reference. The lean package did not rerun the full thermal cycle, full SC path suite, or a continuous 100-cycle macroscopic calculation. A genuine continuation needs all 98 states, absolute time, temperature, displacement, and the original fixed fixture reference.

## Numerical checks

PIB G relative difference < 1e-5 and Ogden exponent absolute difference < 1e-4. TBBA holdout NRMSE absolute difference < 1e-8. Native callback stress difference < 0.1 Pa and plasticity difference < 1e-9 against archived points. Free thermal decomposition stress < 1 Pa and mechanical strain < 1e-8.

Preload pressure error < 1 Pa, relative force error < 1e-6, relative contact-integral error < 1e-5, and positive J. Check first-cycle background mapping, initial increments, the fixture pressure relation, and reference curves. Suggested investigation thresholds are 2% for thickness/pressure and 5% for sampled local stress. Physical acceptance needs independent data.

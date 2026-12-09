# Reproduction guide

The archived results were produced on macOS arm64 with MATLAB R2025b Update 7, COMSOL 6.4, and LiveLink for MATLAB. The model needs structural mechanics and heat transfer interfaces, a native compiler, and a COMSOL server authorized to load external materials. Software, fonts, licenses, preferences, and solved MPH files are supplied by the user.

## Redraw the archived figure

Install the Python dependencies from the repository root's [requirements file](../../../requirements.txt). Select a locally installed Times New Roman Bold font file. The optional Poppler `pdftoppm` command renders a PDF preview. Run from the version directory.

```sh
"$PY" figure/export.py --output "$OUT/figure-v2.1" --font "$TNR_BOLD_FONT"
```

The script reads eight 1800 s tensor-increment CSVs, checks von Mises stress, interpolates each layer separately, and draws a 90° cutaway to a 4.8 mm radius with a single uniformly spaced 0–1 colorbar.

## Build the material libraries and reconstruct the model

Choose a fresh work directory on local calculation storage.

```sh
"$PY" prepare_run.py --run-dir "$OUT/mzh-p0-b40"
```

Start a COMSOL server authorized to load your external material libraries using your installation's procedures. Configure its working, temporary, recovery, and preferences directories. Add this version's `matlab/` directory to the MATLAB path.

```matlab
setenv('MZH_RELEASE_RUN','/path/to/work/mzh-p0-b40')
setenv('MZH_COMSOL_ROOT','/path/to/COMSOL/Multiphysics')
setenv('MZH_COMSOL_PORT','2036')  % Use your server's port.
run_radial_batch('preflight')  % TBBA cycle 1: preload, zero-flux hold, and short driven check.
```

To solve the cases and rebase them to each material's cycle-1 preload, run the following. A case can require more than 1 GB of storage. Each stage is explicit.

```matlab
run_radial_batch()
rebase_first_preload()
```

The entry point rebuilds geometry from parameters and uses the archived heat-flux calibration. Parameter re-identification from binder experiments and recalibration of heat flux are outside this workflow. The original project completed all eight single-cycle solves. The publication check covers native library builds and archived-data figure reproduction. The MATLAB/COMSOL reconstruction entry point has yet to be run end to end.

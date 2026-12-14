# Frozen run-47 partiality regression

These five integration frames from CXIDB 246 (mfxl1013621, run 47) are a
software repeatability fixture. They are development inputs, not untouched
validation data or a production-science acceptance set. The five original
integration pickles are preserved byte-for-byte in `integration_pickles.tar.gz`;
`manifest.json` records their individual SHA256 hashes and the archive hash.
The registered test verifies the archive without extracting or unpickling it.

The compact `r47_*.npz` fixtures contain selected observation data and frozen
expected arrays. They keep the test independent of DIALS, beamline storage,
raw images, downloads and pickle-class compatibility. Each file contains:

- Original row IDs and HKLs, observed I/sigma, and DIALS-lp-corrected I/sigma.
- Two-theta (radians), sin(theta)^2/lambda^2, predicted offsets (mm), and azimuth.
- Expected partiality, rs, rh, corrected I/sigma, row IDs, HKLs and keep mask.

All parameters, source revisions, fixture hashes and source .expt/.refl hashes
are in the manifest. The source .expt/.refl files are not needed to run this
test. The original pickle archive supports future input-reader tests; this
regression intentionally evaluates the compact fixtures and does not test the
pickle reader or reconstruct the DIALS corrections.

## Calculation and acceptance

The selection is 3 <= d <= 10 Angstrom with original I/sigma > 1.5. DIALS lp
was applied once using exactly matching rows of the saved reflection table and
experiment beam model. Both A and B received identical corrected I/sigma.
Geometry, orientation and selection were frozen before evaluation. Each r0 was
estimated once using unchanged PRIME's spot-radius estimator and then saved.

Each frame uses Lorentzian, re=0.003, nu=0.5, zero rotx/roty/ry/rz, no beam
divergence, G=1, B=0, and volume correction disabled. There is one partiality
evaluation, followed by `I_full = I_input / p` and `sigma_full = sigma_input / p`.
There is no scale fitting, Wilson fitting, iterative refinement or merging.
The frozen retention threshold is p>=0.1; all 5,710 selected reflections pass.

Require unchanged row IDs, HKLs and masks, finite arrays, 0<p<=1, and
rtol=atol=1e-12 agreement for p/rs/rh and retained corrected I/sigma. Print
per-frame and pooled intensity correlation, slope, norm-relative RMS error,
maximum absolute error and exact equality. The A/B check that established
this reference gave CC=1, slope=1 and zero error between unchanged PRIME and
the polarization worktree (same node, job 49796578, 2026-12-13).

Correlation alone is insufficient: multiplying every intensity by 1.001 leaves
CC essentially 1. An in-memory negative control injects that scale error and
requires rejection; another flips one mask bit and requires rejection. Original
files and expected arrays are never rewritten by the test.

## Running and maintaining

Use your configured build's full dispatcher path from an empty test directory:

```text
/absolute/path/to/build/bin/libtbx.python /absolute/path/to/cctbx_project/prime/run_tests.py
```

`prime.__file__` in the log identifies the imported implementation. On the SDF
campaign, execute through Slurm with the task wrapper selecting the candidate
cctbx_project root first in sys.path and PYTHONPATH after dispatcher startup.
The frozen dispatcher otherwise resets PYTHONPATH to its own source tree.
Test data paths are relative to this checkout. No SDF path or scheduler is
required by the test itself.

When changing the model, inspect differences before accepting a new reference;
never regenerate expected arrays solely to make a regression disappear. Record
new software/parameter provenance and review expected-value changes explicitly.
The fixture covers fixed-parameter Lorentzian correction, not other models,
nonzero rotations/divergence, changes to r0 estimation, optimization or merged
scientific quality. Cross-build rounding differences may require diagnosis.
